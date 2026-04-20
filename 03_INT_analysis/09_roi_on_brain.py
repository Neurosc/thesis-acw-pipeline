"""
Glass Brain Visualization - Effect Size Gradient
=================================================
Displays all 26 ROIs (p < 0.05 uncorrected) on a transparent glass brain.
Color gradient represents effect size (Median_Diff): darker red = larger difference.
"""

import numpy as np
import nibabel as nib
from nilearn import plotting
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable


# ══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION
# ══════════════════════════════════════════════════════════════════════════════

MNI_PATH = r"C:\Users\JLU-MBB\Desktop\Thesis\atlases\mni_icbm152_1mm.nii"
OUTPUT_PATH = r"C:\Users\JLU-MBB\Desktop\Thesis\plots\glass_brain_rois.png"

# All 26 ROIs with p < 0.05 uncorrected
# Format: (ROI_Index, X, Y, Z, Median_Diff, P_Value)
SIGNIFICANT_ROIS = [
    (12, -48, -58, -12, 3.98, 0.005),
    (21, -38, -80, -2, 4.55, 0.002),
    (22, 46, -34, 40, 1.84, 0.038),
    (24, -4, 8, 38, -1.23, 0.035),
    (29, 48, -66, 28, 1.18, 0.035),
    (57, 43.43, -86.65, -4.08, 1.45, 0.023),
    (65, 5.53, -68.61, 52.58, 1.25, 0.033),
    (70, 3.98, -42.98, 30.85, 1.87, 0.033),
    (75, 14.99, -46.62, 72.18, 1.63, 0.027),
    (81, 8.65, -58.98, 62.79, 1.49, 0.022),
    (88, 35.05, -13.83, 66.71, 2.46, 0.044),
    (94, 6.69, 41.64, -3.44, 2.87, 0.032),
    (156, 41.54, 10.92, -33.69, 3.84, 0.012),
    (165, 43.49, -71.70, 18.67, 0.95, 0.030),
    (203, -42.79, -64.94, 4.14, 1.14, 0.041),
    (218, -40.32, -54.34, -19.48, 4.11, 0.013),
    (220, -37.91, -80.45, 4.00, 1.71, 0.041),
    (243, -15.81, -70.81, 59.64, 3.23, 0.007),
    (246, -23.15, -61.92, 64.46, 2.56, 0.015),
    (266, -52.91, 19.31, 10.22, 2.43, 0.015),
    (273, -48.61, 37.37, 5.56, 2.94, 0.010),
    (314, -57.96, -30.02, -4.54, 2.08, 0.016),
    (320, -59.66, -55.32, -3.78, 2.44, 0.035),
    (321, -54.49, -42.21, 10.16, 1.20, 0.035),
    (344, -28.82, -45.20, -18.17, 2.09, 0.024),
    (351, -45.73, 44.15, -3.89, 3.30, 0.041),
]

SPHERE_RADIUS = 6  # mm


# ══════════════════════════════════════════════════════════════════════════════
# HELPER FUNCTION
# ══════════════════════════════════════════════════════════════════════════════

def create_sphere_mask(center_mni, radius_mm, affine, shape):
    """Create a sphere mask at given MNI coordinates."""
    i, j, k = np.meshgrid(
        np.arange(shape[0]),
        np.arange(shape[1]),
        np.arange(shape[2]),
        indexing='ij'
    )
    voxel_coords = np.stack([i, j, k, np.ones_like(i)], axis=-1)
    mni_coords = np.dot(voxel_coords, affine.T)[..., :3]
    distances = np.sqrt(np.sum((mni_coords - center_mni) ** 2, axis=-1))
    return (distances <= radius_mm).astype(np.float32)


# ══════════════════════════════════════════════════════════════════════════════
# MAIN SCRIPT
# ══════════════════════════════════════════════════════════════════════════════

def main():
    print("Loading MNI template for reference...")
    mni_img = nib.load(MNI_PATH)
    affine = mni_img.affine
    shape = mni_img.shape[:3]
    
    # ── Get effect size range ──────────────────────────────────────────────────
    effect_sizes = [abs(r[4]) for r in SIGNIFICANT_ROIS]
    min_effect = min(effect_sizes)
    max_effect = max(effect_sizes)
    print(f"Effect size range: {min_effect:.2f} to {max_effect:.2f}")
    
    # ── Create colormap ────────────────────────────────────────────────────────
    colors = ['#FFCCCC', '#FF6666', '#FF0000', '#CC0000', '#800000']
    cmap = LinearSegmentedColormap.from_list('effect_size', colors, N=256)
    norm = Normalize(vmin=min_effect, vmax=max_effect)
    
    # ── Create effect size map ─────────────────────────────────────────────────
    print("Creating ROI spheres...")
    effect_mask = np.zeros(shape, dtype=np.float32)
    
    for roi_idx, x, y, z, diff, pval in SIGNIFICANT_ROIS:
        sphere = create_sphere_mask(np.array([x, y, z]), SPHERE_RADIUS, affine, shape)
        abs_diff = abs(diff)
        effect_mask = np.maximum(effect_mask, sphere * abs_diff)
        print(f"  ROI {roi_idx}: ({x:.1f}, {y:.1f}, {z:.1f}), diff={diff:.2f}")
    
    effect_img = nib.Nifti1Image(effect_mask, affine)
    
    # ── Create glass brain figure ──────────────────────────────────────────────
    print("Generating glass brain...")
    
    fig, ax = plt.subplots(figsize=(14, 6), facecolor='black')
    ax.set_facecolor('black')
    
    # Plot glass brain with effect size overlay
    display = plotting.plot_glass_brain(
        effect_img,
        display_mode='lyrz',      # Left, Right, Top views
        colorbar=False,
        cmap=cmap,
        vmin=min_effect,
        vmax=max_effect,
        alpha=0.9,
        black_bg=True,
        axes=ax,
        title=None
    )
    
    # ── Add colorbar manually ──────────────────────────────────────────────────
    sm = ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    
    cbar_ax = fig.add_axes([0.92, 0.25, 0.015, 0.5])
    cbar = fig.colorbar(sm, cax=cbar_ax)
    cbar.set_label('Effect Size (Δτ seconds)\nControls > Meditators', 
                   color='white', fontsize=11, fontname='Times New Roman')
    cbar.ax.yaxis.set_tick_params(color='white')
    cbar.outline.set_edgecolor('white')
    plt.setp(plt.getp(cbar.ax.axes, 'yticklabels'), color='white')
    
    # ── Add title ──────────────────────────────────────────────────────────────
    fig.suptitle(
        'ROIs with Significant Tau Differences (p < 0.05 uncorrected, N=26)',
        color='white',
        fontsize=14,
        fontweight='bold',
        fontname='Times New Roman',
        y=0.95
    )
    
    # ── Save ───────────────────────────────────────────────────────────────────
    print("Saving figure...")
    plt.savefig(
        OUTPUT_PATH,
        dpi=300,
        bbox_inches='tight',
        facecolor='black',
        edgecolor='none'
    )
    plt.show()
    print(f"Saved: {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
    