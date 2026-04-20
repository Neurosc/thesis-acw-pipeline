# plot_self_rois_final.py
# Purpose: Publication-quality glass brain showing all 37 self ROIs
#          color-coded by Qin et al. 2020 hierarchical layer
#
# Output: self_rois_final.png
# Run:    python plot_self_rois_final.py

import numpy as np
import nibabel as nib
from nilearn import plotting
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap

# ── EDIT THIS PATH ────────────────────────────────────────────────────────────
atlas_path = r"C:\Users\JLU-MBB\Desktop\Thesis\self_atlas_3mm.nii\self_atlas_3mm.nii"
# ─────────────────────────────────────────────────────────────────────────────

# Layer definitions: which ROI numbers belong to each layer
layers = {
    "Interoception":  list(range(1, 12)),   # ROIs 1-11
    "Exteroception":  list(range(12, 26)),  # ROIs 12-25
    "Cognition":      list(range(26, 38)),  # ROIs 26-37
}

# Colors per layer — colorblind-friendly palette
layer_colors = {
    "Interoception": "#E84040",  # red
    "Exteroception": "#4C72B0",  # blue
    "Cognition":     "#2CA02C",  # green
}

# Load atlas
atlas_img = nib.load(atlas_path)
atlas_data = atlas_img.get_fdata()

# ── Build one NIfTI image per layer ──────────────────────────────────────────
layer_imgs = {}
for layer_name, roi_nums in layers.items():
    layer_data = np.zeros_like(atlas_data)
    for roi_num in roi_nums:
        layer_data[atlas_data == roi_num] = 1
    layer_imgs[layer_name] = nib.Nifti1Image(layer_data, atlas_img.affine)

# ── Plot ──────────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(16, 5), facecolor='white')

# Start with empty glass brain
display = plotting.plot_glass_brain(
    None,
    display_mode='lyrz',
    colorbar=False,
    black_bg=False,
    figure=fig,
    annotate=True,
    alpha=0.7,
)

# Add each layer as a colored overlay
for layer_name, layer_img in layer_imgs.items():
    color = layer_colors[layer_name]
    # Build a simple 2-color colormap: transparent → layer color
    cmap = LinearSegmentedColormap.from_list(
        layer_name, ["white", color], N=2
    )
    display.add_overlay(
        layer_img,
        threshold=0.5,
        cmap=cmap,
        alpha=0.85,
    )

# ── Title ─────────────────────────────────────────────────────────────────────
fig.suptitle(
    "Self-Referential ROIs — Qin et al. (2020) Hierarchical Model",
    fontsize=14,
    fontweight='bold',
    y=1.01,
    color='#222222',
)

# ── Legend ────────────────────────────────────────────────────────────────────
legend_patches = [
    mpatches.Patch(color=layer_colors["Interoception"],
                   label=f"Interoception  (n=11)"),
    mpatches.Patch(color=layer_colors["Exteroception"],
                   label=f"Exteroception  (n=14)"),
    mpatches.Patch(color=layer_colors["Cognition"],
                   label=f"Cognition  (n=12)"),
]
fig.legend(
    handles=legend_patches,
    loc='lower center',
    ncol=3,
    fontsize=12,
    frameon=True,
    framealpha=0.9,
    edgecolor='#cccccc',
    bbox_to_anchor=(0.5, -0.08),
)
























