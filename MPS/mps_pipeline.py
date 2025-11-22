import os
import numpy as np
import pandas as pd
from time import time
from mps_utils import (
    load_dedt_tot,
    build_grid_edges,
    bin_slice,
    fixed_percent_block_mask,
    simulate_with_mps,
    compute_metrics,
    save_result,
    save_metrics_csv
)

# ================================
# Main MPS Evaluation Pipeline
# ================================
def run_mps_pipeline(
    mat_file="DEDT_Tot.mat",
    grid_size=64,
    test_fraction=0.1,
    output_dir="MPS_results",
    save_individual=True
):
    print("=== Running MPS Pipeline: Leave-One-Out Evaluation ===")
    os.makedirs(output_dir, exist_ok=True)

    DEDT_tot = load_dedt_tot(mat_file)
    num_slices = len(DEDT_tot)
    print(f"Loaded {num_slices} slices.")

    x_edges, y_edges = build_grid_edges(DEDT_tot, grid_size)

    metrics_list = []
    start = time()

    for k in range(num_slices):
        print(f"\n🔹 Evaluating Slice #{k + 1}")

        data_k = DEDT_tot[k, 0]
        z_grid = bin_slice(data_k, x_edges, y_edges)

        TI_slices = [bin_slice(DEDT_tot[i, 0], x_edges, y_edges) for i in range(num_slices) if i != k]
        TI_stack = np.stack(TI_slices, axis=0)

        z_masked, mask = fixed_percent_block_mask(z_grid, test_fraction * 100)

        output_ds = simulate_with_mps(TI_stack, z_masked)
        z_simulated = np.squeeze(output_ds["sim"][0].val)

        y_true = z_grid[mask]
        y_pred = z_simulated[mask]
        metrics_dict = compute_metrics(y_true, y_pred)
        metrics_dict["Slice"] = k + 1

        metrics_list.append(metrics_dict)

        if save_individual:
            save_result(z_simulated, output_dir, slice_idx=k)

    df = pd.DataFrame(metrics_list)
    save_metrics_csv(df, output_dir)

    duration = (time() - start) / 60
    print(f"\nAll slices evaluated in {duration:.1f} min.")
    print(df)

# ================================
# Run if executed directly
# ================================
if __name__ == "__main__":
    run_mps_pipeline()