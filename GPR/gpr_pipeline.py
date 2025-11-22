# ======================================================
#   Spatiotemporal Gaussian Process Regression (GPR)
# ======================================================

import numpy as np
import scipy.io
import pandas as pd
import os
import pickle
import matplotlib.pyplot as plt
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.metrics import mean_squared_error, mean_absolute_error
from sklearn.preprocessing import StandardScaler
from sklearn.gaussian_process.kernels import Kernel
from scipy.special import gamma
from sklearn.metrics.pairwise import euclidean_distances
from scipy.stats import pearsonr, binned_statistic_2d
from sklearn.exceptions import ConvergenceWarning
import warnings

warnings.filterwarnings("ignore", category=ConvergenceWarning)


# ======================================================
# 1. Define HCE Kernel
# ======================================================
class HCEKernelOptimizable(Kernel):
    """Harmonic Covariance Estimator (HCE) kernel for spatiotemporal GPR."""

    def __init__(self, V=0.200, b=0.500, tc=3.000, xi=1.000, a=0.100, nugget=0.0001):
        self.V = V
        self.b = b
        self.tc = tc
        self.xi = xi
        self.a = a
        self.nugget = nugget

    def get_params(self, deep=True):
        return {
            "V": self.V, "b": self.b, "tc": self.tc, "xi": self.xi, "a": self.a, "nugget": self.nugget
        }

    def __call__(self, X, Y=None, eval_gradient=False):
        if eval_gradient:
            raise ValueError("HCEKernel does not support gradient evaluation.")
        if Y is None:
            Y = X

        X_spatial, X_time = X[:, :2], X[:, 2:3]
        Y_spatial, Y_time = Y[:, :2], Y[:, 2:3]
        r = euclidean_distances(X_spatial, Y_spatial)
        t_diff = np.abs(X_time - Y_time.T)

        P1 = self.V * gamma(3 / 2) / (np.pi ** (3 / 2))
        AR1 = (self.b * self.tc + self.xi * t_diff) * np.exp(-self.a * t_diff / self.tc)
        DM1 = self.tc * (r ** 2 + (self.b + (self.xi * t_diff) / self.tc) ** 2) ** (3 / 2)
        C = P1 * AR1 / DM1

        if X.shape[0] == Y.shape[0] and np.allclose(X, Y):
            C += np.eye(X.shape[0]) * self.nugget
        return C

    def diag(self, X): return np.full(X.shape[0], self.V + self.nugget)
    def is_stationary(self): return False


# ======================================================
# 2. Data Loading and Preprocessing
# ======================================================
def load_data(mat_path="DEDT_Tot.mat"):
    """Load MATLAB data and return total number of slices."""
    mat = scipy.io.loadmat(mat_path)
    DEDT_tot = mat["DEDT_tot"]
    return DEDT_tot, DEDT_tot.shape[0]


def bin_and_rotate_slice(data, bins):
    """Bin the (x,y,z) data and rotate it for alignment."""
    x, y, z = data[:, 0], data[:, 1], data[:, 2]
    stat, x_edge, y_edge, _ = binned_statistic_2d(x, y, z, statistic="mean", bins=bins)
    stat = np.nan_to_num(stat).T
    stat = np.rot90(stat)  # rotate for correct orientation
    return stat, x_edge, y_edge


# ======================================================
# 3. Training and Evaluation
# ======================================================
def run_gpr_leave_one_out(DEDT_tot, num_slices, grid_size, time_step, save_dir):
    """Run leave-one-out GPR across all slices and save results."""
    all_y_true = []
    all_y_pred = []
    saved_grids = {}
    metrics = {"Slice": [], "RMSE": [], "MAE": [], "ME": [], "Pearson": []}

    for slice_idx in range(1, num_slices + 1):
        print(f"\n🔹 Evaluating Slice #{slice_idx} (train on others)")

        X_train_all, y_train_all = [], []

        for k in range(num_slices):
            data_k = DEDT_tot[k, 0]
            t_val = (k + 1) * time_step
            stat, x_edge, y_edge = bin_and_rotate_slice(data_k, bins=grid_size)

            saved_grids[k + 1] = {
                "grid": stat,
                "t_val": t_val,
                "x_edges": x_edge,
                "y_edges": y_edge,
            }

            # build coordinate grid
            x_centers = (x_edge[:-1] + x_edge[1:]) / 2
            y_centers = (y_edge[:-1] + y_edge[1:]) / 2
            xv, yv = np.meshgrid(x_centers, y_centers)
            coords = np.column_stack([xv.ravel(), yv.ravel()])
            t_col = np.ones((coords.shape[0], 1)) * t_val
            full_coords = np.hstack([coords, t_col])
            values = stat.ravel()

            if (k + 1) != slice_idx:
                X_train_all.append(full_coords)
                y_train_all.append(values)
            else:
                X_pred, y_true = full_coords, values

        # combine training data
        X_train = np.vstack(X_train_all)
        y_train = np.hstack(y_train_all)

        # scale inputs
        scaler = StandardScaler()
        X_train_scaled = scaler.fit_transform(X_train)
        X_pred_scaled = scaler.transform(X_pred)

        # fit GPR model
        kernel = HCEKernelOptimizable()
        gpr = GaussianProcessRegressor(kernel=kernel, alpha=0.0, normalize_y=True, optimizer=None)
        gpr.fit(X_train_scaled, y_train)

        # predict and evaluate
        y_pred, sigma = gpr.predict(X_pred_scaled, return_std=True)
        all_y_true.append(y_true)
        all_y_pred.append(y_pred)

        rmse = np.sqrt(mean_squared_error(y_true, y_pred))
        mae = mean_absolute_error(y_true, y_pred)
        me = np.mean(y_true - y_pred)
        pr, _ = pearsonr(y_true, y_pred)

        metrics["Slice"].append(slice_idx)
        metrics["RMSE"].append(rmse)
        metrics["MAE"].append(mae)
        metrics["ME"].append(me)
        metrics["Pearson"].append(pr)

        print(f" → RMSE={rmse:.4f}, MAE={mae:.4f}, Pearson r={pr:.4f}")

    # save results
    metrics_df = pd.DataFrame(metrics)
    os.makedirs(save_dir, exist_ok=True)

    with open(os.path.join(save_dir, "rotated_slices.pkl"), "wb") as f:
        pickle.dump(saved_grids, f)

    with open(os.path.join(save_dir, "gpr_results.pkl"), "wb") as f:
        pickle.dump({
            "y_true_all": all_y_true,
            "y_pred_all": all_y_pred,
            "metrics_df": metrics_df
        }, f)

    print("\nProcessing complete. Files saved in:", save_dir)
    return metrics_df

# ======================================================
# 4. Plot results
# ======================================================
def plot_gpr_slice(slice_idx, rotated_slices, y_true_all, y_pred_all):
    """
    Plot original, predicted, and residuals for a given slice index.

    Parameters:
    - slice_idx: int, the 1-based index of the slice to plot.
    - rotated_slices: dict loaded from 'rotated_slices.pkl'
    - y_true_all: list of flattened true values (one per slice)
    - y_pred_all: list of flattened predicted values (one per slice)
    """
    grid_size = rotated_slices[slice_idx]["grid"].shape[0]
    true_values = y_true_all[slice_idx - 1].reshape((grid_size, grid_size))
    pred_values = y_pred_all[slice_idx - 1].reshape((grid_size, grid_size))
    error_grid = pred_values - true_values

    vmin = np.min([true_values, pred_values])
    vmax = np.max([true_values, pred_values])

    fig, axs = plt.subplots(1, 3, figsize=(16, 5))
    titles = ["Original Slice", "GPR Prediction", "Prediction Error (Residuals)"]
    images = [true_values, pred_values, error_grid]
    cmaps = ["viridis", "viridis", "bwr"]

    for ax, img, title, cmap in zip(axs, images, titles, cmaps):
        im = ax.imshow(img, cmap=cmap, vmin=vmin if cmap != "bwr" else None, vmax=vmax if cmap != "bwr" else None)
        ax.set_title(title)
        ax.axis("off")
        fig.colorbar(im, ax=ax, shrink=0.8)

    plt.suptitle(f"GPR Results for Slice #{slice_idx}", fontsize=16)
    plt.tight_layout()
    plt.show()

# ======================================================
# 5. Main Function
# ======================================================
def main():
    """Main GPR training and evaluation pipeline."""
    print("=== Spatiotemporal GPR (HCE) with Rotated Slices ===")

    # Configuration
    mat_file = "DEDT_Tot.mat"
    grid_size = 32
    time_step = 0.56
    output_dir = "GPR_processed_slices"

    # Load data
    DEDT_tot, num_slices = load_data(mat_file)
    print(f"Loaded {num_slices} slices from {mat_file}")

    # Run GPR leave-one-out
    metrics_df = run_gpr_leave_one_out(DEDT_tot, num_slices, grid_size, time_step, output_dir)

    print("\nFinal Metrics Summary:")
    print(metrics_df)


# ======================================================
# 6. Run
# ======================================================
if __name__ == "__main__":
    main()