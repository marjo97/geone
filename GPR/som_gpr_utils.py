import numpy as np
import scipy
from scipy.stats import binned_statistic_2d
from sklearn.preprocessing import StandardScaler
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.metrics.pairwise import euclidean_distances
from sklearn.gaussian_process.kernels import Kernel, Hyperparameter
from scipy.special import gamma
from minisom import MiniSom
import warnings

warnings.filterwarnings("ignore", category=UserWarning)

# ======================================================
# Data Loading
# ======================================================
def load_mat_data(filepath):
    """
    Load the .mat file and return the 'DEDT_tot' array.
    """
    data = scipy.io.loadmat(filepath)
    if 'DEDT_tot' not in data:
        raise KeyError("The key 'DEDT_tot' was not found in the .mat file.")
    return data['DEDT_tot']

# ======================================================
# HCEKernel Definition
# ======================================================
class HCEKernelOptimizable(Kernel):
    def __init__(self, V=0.08, b=0.95, tc=3.02, xi=10.71, a=0.24, nugget=1e-4,
                 V_bounds=(1e-5, 10.0), b_bounds=(1e-5, 10.0), tc_bounds=(1e-2, 10.0),
                 xi_bounds=(1e-5, 20.0), a_bounds=(1e-3, 10.0), nugget_bounds=(1e-8, 1.0)):
        self.V, self.b, self.tc, self.xi, self.a, self.nugget = V, b, tc, xi, a, nugget
        self.V_bounds, self.b_bounds, self.tc_bounds = V_bounds, b_bounds, tc_bounds
        self.xi_bounds, self.a_bounds, self.nugget_bounds = xi_bounds, a_bounds, nugget_bounds

    def __call__(self, X, Y=None, eval_gradient=False):
        if Y is None: Y = X
        X_spatial, X_time = X[:, :2], X[:, 2:3]
        Y_spatial, Y_time = Y[:, :2], Y[:, 2:3]

        r = euclidean_distances(X_spatial, Y_spatial)
        t_diff = np.abs(X_time - Y_time.T)

        P1 = self.V * gamma(3/2) / (np.pi ** (3/2))
        AR1 = (self.b * self.tc + self.xi * t_diff) * np.exp(-self.a * t_diff / self.tc)
        DM1 = self.tc * (r**2 + (self.b + (self.xi * t_diff)/self.tc)**2) ** (3/2)
        C = P1 * AR1 / DM1

        if X.shape[0] == Y.shape[0] and np.allclose(X, Y):
            C += np.eye(X.shape[0]) * self.nugget

        if eval_gradient:
            return C, np.zeros((X.shape[0], Y.shape[0], 0))
        return C

    def diag(self, X): return np.full(X.shape[0], self.V + self.nugget)
    def is_stationary(self): return False

# ======================================================
# Binning and Augmentation
# ======================================================
def get_global_edges(DEDT_tot, slice_idxs, bins):
    xs, ys = [], []
    for k in slice_idxs:
        d = DEDT_tot[k, 0]
        xs.append(d[:, 0]); ys.append(d[:, 1])
    x_all = np.concatenate(xs); y_all = np.concatenate(ys)
    x_edges = np.linspace(x_all.min(), x_all.max(), bins + 1)
    y_edges = np.linspace(y_all.min(), y_all.max(), bins + 1)
    return x_edges, y_edges

def bin_slice(d, x_edges, y_edges):
    x, y, z = d[:, 0], d[:, 1], d[:, 2]
    stat, _, _, _ = binned_statistic_2d(x, y, z, statistic='mean', bins=[x_edges, y_edges])
    x_centers = (x_edges[:-1] + x_edges[1:]) / 2
    y_centers = (y_edges[:-1] + y_edges[1:]) / 2
    xv, yv = np.meshgrid(x_centers, y_centers, indexing="xy")
    return stat, xv, yv

def build_training_with_aug_stats(DEDT_tot, train_slice_idxs, time_step, bins):
    x_edges, y_edges = get_global_edges(DEDT_tot, train_slice_idxs, bins)
    z_grids = []
    xv_ref = yv_ref = None
    for i, k in enumerate(train_slice_idxs):
        z_grid, xv, yv = bin_slice(DEDT_tot[k, 0], x_edges, y_edges)
        z_grids.append(z_grid)
        if i == 0:
            xv_ref, yv_ref = xv, yv
    z_stack = np.stack(z_grids, axis=0)
    mean_z = np.mean(z_stack, axis=0)
    std_z = np.std(z_stack, axis=0)

    coords_xy = np.column_stack([xv_ref.ravel(), yv_ref.ravel()])
    mean_z_flat = mean_z.ravel()
    std_z_flat = std_z.ravel()

    X_train_aug, y_train = [], []
    for k in train_slice_idxs:
        t_val = (k + 1) * time_step
        t_col = np.full((coords_xy.shape[0], 1), t_val)
        feats = np.hstack([coords_xy, t_col, mean_z_flat.reshape(-1, 1), std_z_flat.reshape(-1, 1)])
        X_train_aug.append(feats)
        z_grid, _, _ = bin_slice(DEDT_tot[k, 0], x_edges, y_edges)
        y_train.append(z_grid.ravel())

    X_train_aug = np.vstack(X_train_aug)
    y_train = np.hstack(y_train)

    info = {
        "x_edges": x_edges, "y_edges": y_edges,
        "xv": xv_ref, "yv": yv_ref,
        "mean_z": mean_z, "std_z": std_z,
        "nx": xv_ref.shape[1], "ny": xv_ref.shape[0]
    }
    return X_train_aug, y_train, info

# ======================================================
# SOM + GPR Training
# ======================================================
def train_som_and_local_gprs(X_train_aug, y_train, som_x=32, som_y=32, min_samples_per_node=10):
    scaler_som = StandardScaler()
    Xs = scaler_som.fit_transform(X_train_aug)

    som = MiniSom(x=som_x, y=som_y, input_len=Xs.shape[1], sigma=1.0, learning_rate=0.5)
    som.random_weights_init(Xs)
    som.train(Xs, num_iteration=1000, verbose=False)

    buckets = {(i, j): {"X": [], "y": []} for i in range(som_x) for j in range(som_y)}
    for i in range(Xs.shape[0]):
        bmu = som.winner(Xs[i])
        buckets[bmu]["X"].append(X_train_aug[i, :3])
        buckets[bmu]["y"].append(y_train[i])

    som_gprs = {}
    for node, data in buckets.items():
        X_node = np.array(data["X"])
        if X_node.shape[0] < min_samples_per_node:
            continue
        y_node = np.array(data["y"])
        scaler_node = StandardScaler()
        X_node_scaled = scaler_node.fit_transform(X_node)
        gpr = GaussianProcessRegressor(kernel=HCEKernelOptimizable(), normalize_y=True, optimizer=None)
        gpr.fit(X_node_scaled, y_node)
        som_gprs[node] = {"model": gpr, "scaler": scaler_node}

    return scaler_som, som, som_gprs

def build_test_features(DEDT_tot, test_slice_idx, time_step, info):
    z_grid, xv, yv = bin_slice(DEDT_tot[test_slice_idx, 0], info["x_edges"], info["y_edges"])
    y_true = z_grid.ravel()
    t_val = (test_slice_idx + 1) * time_step
    t_col = np.full((info["nx"] * info["ny"], 1), t_val)
    coords_xy = np.column_stack([info["xv"].ravel(), info["yv"].ravel()])
    X_aug = np.hstack([
        coords_xy,
        t_col,
        info["mean_z"].ravel().reshape(-1, 1),
        info["std_z"].ravel().reshape(-1, 1)
    ])
    X_core = np.hstack([coords_xy, t_col])
    return X_aug, X_core, y_true

def predict_with_som_gpr(X_aug, X_core, scaler_som, som, som_gprs):
    X_aug_scaled = scaler_som.transform(X_aug)
    y_pred = np.full(X_core.shape[0], np.nan)
    sigma = np.full(X_core.shape[0], np.nan)
    for i in range(X_core.shape[0]):
        bmu = som.winner(X_aug_scaled[i])
        if bmu not in som_gprs:
            continue
        info = som_gprs[bmu]
        x_scaled = info["scaler"].transform(X_core[i].reshape(1, -1))
        yp, sg = info["model"].predict(x_scaled, return_std=True)
        y_pred[i] = yp[0]
        sigma[i] = sg[0]
    return y_pred, sigma