import numpy as np
import matplotlib.pyplot as plt
import os
from mps_utils import load_dedt_tot, build_grid_edges, bin_slice

# ================================
# Plot Simulated vs True for a Slice
# ================================
def plot_mps_result(
    mat_file="DEDT_Tot.mat",
    slice_index=0,
    result_dir="MPS_results",
    grid_size=128
):
    # Load data and compute bin edges
    DEDT_tot = load_dedt_tot(mat_file)
    x_edges, y_edges = build_grid_edges(DEDT_tot, slice_idxs=range(len(DEDT_tot)), bins=grid_size)

    # Get original z grid
    z_true, _, _ = bin_slice(DEDT_tot[slice_index, 0], x_edges, y_edges)

    # Load simulated result
    slice_filename = f"slice_{slice_index + 1:03d}.npy"
    result_path = os.path.join(result_dir, slice_filename)
    if not os.path.exists(result_path):
        raise FileNotFoundError(f"Simulated slice not found: {result_path}")
    z_sim = np.load(result_path)

    # Plot original, simulated, and difference
    fig, axs = plt.subplots(1, 3, figsize=(16, 5))
    vmin = np.nanmin([z_true, z_sim])
    vmax = np.nanmax([z_true, z_sim])
    diff = z_sim - z_true

    axs[0].imshow(z_true, cmap='viridis', vmin=vmin, vmax=vmax)
    axs[0].set_title("Original Slice")
    axs[0].axis('off')
    plt.colorbar(axs[0].imshow(z_true, cmap='viridis', vmin=vmin, vmax=vmax), ax=axs[0])

    axs[1].imshow(z_sim, cmap='viridis', vmin=vmin, vmax=vmax)
    axs[1].set_title("MPS Simulated Slice")
    axs[1].axis('off')
    plt.colorbar(axs[1].imshow(z_sim, cmap='viridis', vmin=vmin, vmax=vmax), ax=axs[1])

    axs[2].imshow(diff, cmap='bwr')
    axs[2].set_title("Difference (Sim - True)")
    axs[2].axis('off')
    plt.colorbar(axs[2].imshow(diff, cmap='bwr'), ax=axs[2])

    plt.suptitle(f"MPS Prediction - Slice #{slice_index + 1}", fontsize=16)
    plt.tight_layout()
    plt.show()


# ================================
# Run Example
# ================================
if __name__ == "__main__":
    plot_mps_result(slice_index=0)  # Change to any index: 0, 1, ..., N-1