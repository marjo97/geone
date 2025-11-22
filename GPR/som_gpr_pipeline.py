import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import warnings
import os
from time import time
from scipy.special import gamma
from scipy.stats import pearsonr
from sklearn.gaussian_process.kernels import Kernel, Hyperparameter
from sklearn.metrics.pairwise import euclidean_distances
from sklearn.metrics import mean_squared_error, mean_absolute_error

# ======================================================
# 1) HCE Spatiotemporal Kernel
# ======================================================
class HCEKernelOptimizable(Kernel):
    def __init__(self, V=0.08, b=0.95, tc=3.02, xi=10.71, a=0.24, nugget=1e-4,
                 V_bounds=(1e-5, 10.0), b_bounds=(1e-5, 10.0), tc_bounds=(1e-2, 10.0),
                 xi_bounds=(1e-5, 20.0), a_bounds=(1e-3, 10.0), nugget_bounds=(1e-8, 1.0)):
        self.V, self.b, self.tc, self.xi, self.a, self.nugget = V, b, tc, xi, a, nugget
        self.V_bounds, self.b_bounds, self.tc_bounds = V_bounds, b_bounds, tc_bounds
        self.xi_bounds, self.a_bounds, self.nugget_bounds = xi_bounds, a_bounds, nugget_bounds

    @property
    def hyperparameter_V(self): return Hyperparameter("V", "numeric", self.V_bounds)
    @property
    def hyperparameter_b(self): return Hyperparameter("b", "numeric", self.b_bounds)
    @property
    def hyperparameter_tc(self): return Hyperparameter("tc", "numeric", self.tc_bounds)
    @property
    def hyperparameter_xi(self): return Hyperparameter("xi", "numeric", self.xi_bounds)
    @property
    def hyperparameter_a(self): return Hyperparameter("a", "numeric", self.a_bounds)
    @property
    def hyperparameter_nugget(self): return Hyperparameter("nugget", "numeric", self.nugget_bounds)

    def get_params(self, deep=True):
        return {
            "V": self.V, "b": self.b, "tc": self.tc, "xi": self.xi, "a": self.a, "nugget": self.nugget
        }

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
# 2) Main Entry Point
# ======================================================
def main():
    # Import helper functions from external module
    from som_gpr_utils import (
        load_mat_data,
        build_training_with_aug_stats,
        train_som_and_local_gprs,
        build_test_features,
        predict_with_som_gpr,
    )

    # Suppress warnings for clean output
    warnings.filterwarnings("ignore")

    # --- Configuration ---
    time_step = 0.56               # Temporal spacing between slices
    grid_size = 128                # Spatial resolution (e.g. 128x128)
    som_x, som_y = 32, 32          # SOM dimensions (total = 1024 nodes)
    min_samples = 10               # Minimum samples per SOM node to train a GPR
    mat_file = "DEDT_Tot.mat"      # Path to input .mat file
    output_dir = "SOM_GPR_results" # Directory to save final CSV

    # Create results directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)

    print("=== Running Full Leave-One-Out SOM + GPR Evaluation ===")

    # Load the MATLAB data
    DEDT_tot = load_mat_data(mat_file)
    num_slices = len(DEDT_tot)

    # Dictionary to store evaluation metrics per slice
    metrics = {
        "Slice": [],
        "RMSE": [],
        "MAE": [],
        "Pearson": []
    }

    start = time()

    # --- Leave-One-Out Cross-Validation ---
    for test_slice in range(num_slices):
        print(f"\n🔹 Evaluating Slice #{test_slice + 1}")
        
        # Use all slices except the current one for training
        train_slices = [i for i in range(num_slices) if i != test_slice]

        # Prepare training data with augmented features
        X_train_aug, y_train, info = build_training_with_aug_stats(
            DEDT_tot, train_slices, time_step, grid_size
        )

        # Train SOM and local GPR models
        scaler_som, som, som_gprs = train_som_and_local_gprs(
            X_train_aug, y_train, som_x, som_y, min_samples
        )

        # Prepare test features
        X_test_aug, X_test_core, y_true = build_test_features(
            DEDT_tot, test_slice, time_step, info
        )

        # Predict using SOM-assigned GPRs
        y_pred, sigma = predict_with_som_gpr(
            X_test_aug, X_test_core, scaler_som, som, som_gprs
        )

        # Filter out missing predictions (NaNs)
        mask = ~np.isnan(y_pred)
        yt, yp = y_true[mask], y_pred[mask]

        # Calculate performance metrics
        rmse = np.sqrt(mean_squared_error(yt, yp))
        mae  = mean_absolute_error(yt, yp)
        pr = pearsonr(yt, yp)[0]

        # Store metrics
        metrics["Slice"].append(test_slice + 1)
        metrics["RMSE"].append(rmse)
        metrics["MAE"].append(mae)
        metrics["Pearson"].append(pr)

        print(f" → RMSE={rmse:.4f}, MAE={mae:.4f}, Pearson r={pr:.4f}")

    # --- Final Output ---
    duration = (time() - start) / 60
    print(f"\nAll done in {duration:.1f} min")

    # Save metrics as CSV
    df = pd.DataFrame(metrics)
    print(df)
    output_path = os.path.join(output_dir, "SOM_GPR_all_slice_metrics.csv")
    df.to_csv(output_path, index=False)
    print(f"\nResults saved to: {output_path}")

if __name__ == "__main__":
    main()
