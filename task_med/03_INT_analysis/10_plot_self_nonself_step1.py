#!/usr/bin/env python3
# plot_self_nonself_slices.py
# Purpose: Show self (red) and nonself (blue) ROIs on a grid of axial slices
#          overlaid on the MNI template, upsampled to MNI resolution for quality.
# Output:  plots/self_nonself_slices.png

import numpy as np
import nibabel as nib
from nilearn.image import resample_to_img
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# ── Paths ──────────────────────────────────────────────────────────────────────
mni_path     = r"C:\Users\JLU-MBB\Desktop\Thesis\atlases\mni_icbm152_3mm.nii"
self_path    = r"C:\Users\JLU-MBB\Desktop\Thesis\atlases\self_atlas_3mm.nii"
nonself_path = r"C:\Users\JLU-MBB\Desktop\Thesis\atlases\nonself_roi\nonself_atlas_3mm.nii.gz"
output_path  = r"C:\Users\JLU-MBB\Desktop\Thesis\plots\self_nonself_slices.png"

# ── Load and upsample to MNI resolution ───────────────────────────────────────
print("Loading images...")
mni_img     = nib.load(mni_path)
self_img    = nib.load(self_path)
nonself_img = nib.load(nonself_path)

print("Upsampling atlases to MNI resolution...")
self_res    = resample_to_img(self_img,    mni_img, interpolation='nearest')
nonself_res = resample_to_img(nonself_img, mni_img, interpolation='nearest')

mni     = mni_img.get_fdata()
self_d  = self_res.get_fdata()
nonself = nonself_res.get_fdata()

# Normalize MNI for display
mni = (mni - mni.min()) / (mni.max() - mni.min())

# Binary masks
self_mask    = (self_d > 0).astype(float)
nonself_mask = (nonself > 0).astype(float)
print(f"Volume shape: {mni.shape}")

# ── Select axial slices that contain ROIs ─────────────────────────────────────
z_with_rois = np.where(
    (self_mask.sum(axis=(0,1)) + nonself_mask.sum(axis=(0,1))) > 0
)[0]

n_slices  = 16
z_indices = np.linspace(z_with_rois[0], z_with_rois[-1], n_slices).astype(int)

# ── Plot ───────────────────────────────────────────────────────────────────────
n_cols = 8
n_rows = n_slices // n_cols

fig, axes = plt.subplots(n_rows, n_cols, figsize=(20, 6))
fig.patch.set_facecolor('black')

for idx, z in enumerate(z_indices):
    ax = axes[idx // n_cols, idx % n_cols]
    ax.set_facecolor('black')

    # MNI background
    ax.imshow(mni[:, :, z].T, cmap='gray', origin='lower', vmin=0, vmax=1)

    # Nonself — blue
    nonself_slice = nonself_mask[:, :, z].T
    nonself_rgba  = np.zeros((*nonself_slice.shape, 4))
    nonself_rgba[nonself_slice > 0] = [0.30, 0.45, 0.69, 0.6]
    ax.imshow(nonself_rgba, origin='lower')

    # Self — red (on top)
    self_slice = self_mask[:, :, z].T
    self_rgba  = np.zeros((*self_slice.shape, 4))
    self_rgba[self_slice > 0] = [0.91, 0.25, 0.25, 0.9]
    ax.imshow(self_rgba, origin='lower')

    ax.set_title(f'z={z}', color='white', fontsize=7, pad=2)
    ax.axis('off')

# ── Legend and title ───────────────────────────────────────────────────────────
legend = [
    mpatches.Patch(color='#E84040', label='Self ROIs (n=37)'),
    mpatches.Patch(color='#4C72B0', label='Non-Self ROIs (n=323)'),
]
fig.legend(handles=legend, loc='lower center', ncol=2,
           fontsize=12, frameon=False, labelcolor='white')

fig.suptitle('Self and Non-Self ROIs — Axial Slices',
             fontsize=14, fontweight='bold', color='white', y=1.01)

plt.tight_layout()
plt.savefig(output_path, dpi=300, bbox_inches='tight',
            facecolor='black', edgecolor='none')
plt.show()
print(f"Saved: {output_path}")