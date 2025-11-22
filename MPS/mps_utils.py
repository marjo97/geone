import numpy as np
import scipy.io
import os
import pickle
import pandas as pd
from scipy.stats import binned_statistic_2d
import geone as gn
from sklearn.metrics import mean_squared_error, mean_absolute_error
from scipy.stats import pearsonr

# -----------------------------
# I/O and Preprocessing
# -----------------------------
def load_dedt_tot(mat_path):
    """Load DEDT_tot array from .mat file."""
    mat = scipy.io.loadmat(mat_path)
    return mat['DEDT_tot']

def build_grid_edges(DEDT_tot, grid_size):
    """Construct global bin edges based on full dataset."""
    x_all = np.concatenate([DEDT_tot[k, 0][:, 0] for k in range(DEDT_tot.shape[0])])
    y_all = np.concatenate([DEDT_tot[k, 0][:, 1] for k in range(DEDT_tot.shape[0])])
    x_edges = np.linspace(np.min(x_all), np.max(x_all), grid_size + 1)
    y_edges = np.linspace(np.min(y_all), np.max(y_all), grid_size + 1)
    return x_edges, y_edges

def bin_slice(points, x_edges, y_edges):
    x, y, z = points[:, 0], points[:, 1], points[:, 2]
    stat, _, _, _ = binned_statistic_2d(x, y, z, statistic="mean", bins=[x_edges, y_edges])
    grid = np.nan_to_num(stat).T
    grid = np.rot90(grid, k=-1)
    grid = np.fliplr(grid)
    return grid

# -----------------------------
# Masking
# -----------------------------
def fixed_percent_block_mask(z_grid, total_percent=5, block_size=(10, 10), rng=None):
    """Apply a fixed-percentage random block mask to a grid."""
    ny, nx = z_grid.shape
    total_cells = ny * nx
    target_missing = int(total_cells * total_percent / 100)
    bh, bw = block_size
    mask = np.zeros((ny, nx), dtype=bool)
    rng = rng or np.random.default_rng()

    missing = 0
    tries = 0
    while missing < target_missing and tries < 1000:
        by = rng.integers(0, ny - bh + 1)
        bx = rng.integers(0, nx - bw + 1)
        mask[by:by+bh, bx:bx+bw] = True
        missing = np.sum(mask)
        tries += 1

    z_masked = z_grid.copy()
    z_masked[mask] = np.nan
    return z_masked, mask

# -----------------------------
# Simulation and Patch
# -----------------------------
def simulate_with_mps(TI_stack, masked_slice, n_realizations=50, n_neighbors=64):
    ny, nx = masked_slice.shape
    TI_img = gn.img.Img(nx, ny, TI_stack.shape[0], 1.0, 1.0, 1.0, 0, 0, 0, nv=1, val=TI_stack)
    sim_img = gn.img.Img(nx, ny, 1, 1.0, 1.0, 1.0, 0, 0, 0, nv=1, val=masked_slice[np.newaxis])
    
    deesse_input = gn.deesseinterface.DeesseInput(
        nx=nx, ny=ny, nz=1,
        sx=1.0, sy=1.0, sz=1.0,
        ox=0.0, oy=0.0, oz=0.0,
        nv=1,
        varname=TI_img.varname,
        TI=TI_img,
        distanceType="continuous",
        nneighboringNode=n_neighbors,
        distanceThreshold=0.01,
        maxScanFraction=0.9,
        seed=1234,
        nrealization=n_realizations
    )
    deesse_input.sim = sim_img
    return gn.deesseinterface.deesseRun(deesse_input)

# -----------------------------
# Evaluation
# -----------------------------
def compute_metrics(y_true, y_pred):
    if y_true is None or y_pred is None or len(y_true) != len(y_pred):
        raise ValueError("y_true and y_pred must be non-empty and of equal length")

    # Remove NaNs (if any)
    mask = ~np.isnan(y_true) & ~np.isnan(y_pred)
    y_true_clean = y_true[mask]
    y_pred_clean = y_pred[mask]

    if y_true_clean.size < 2:
        return {"RMSE": np.nan, "ME": np.nan, "MAE": np.nan, "Pearson": np.nan}

    rmse = np.sqrt(mean_squared_error(y_true_clean, y_pred_clean))
    me = np.mean(y_pred_clean - y_true_clean)
    mae = mean_absolute_error(y_true_clean, y_pred_clean)
    pear = pearsonr(y_true_clean, y_pred_clean)[0]

    return {
        "RMSE": rmse,
        "ME": me,
        "MAE": mae,
        "Pearson": pear
    }

# -----------------------------
# Save
# -----------------------------
def save_result(res, output_dir, slice_idx):
    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir, f"slice_{slice_idx+1}_res.pkl"), "wb") as f:
        pickle.dump(res, f)

def save_metrics_csv(metrics_list, output_dir, filename="summary_metrics.csv"):
    df = pd.DataFrame(metrics_list)
    df.to_csv(os.path.join(output_dir, filename), index=False)
    return df