"""
QC Motion Visualization for fMRIPrep Confounds (Single Subject)
Produces a 3-panel figure: Framewise Displacement, DVARS, and censored frames.
Reference: Goldberg et al. 2024 (FD threshold = 0.3 mm)
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from pathlib import Path

# ---------------------------------------------------------------------------
# Configurable paths and parameters
# ---------------------------------------------------------------------------
CONFOUNDS_PATH = Path(
    "/BICNAS2/group-northoff/jkokino/data/dmt_med/derivatives/fmriprep"
    "/sub-01/ses-01/func"
    "/sub-01_ses-01_task-rest_desc-confounds_timeseries.tsv.gz"
)
OUTPUT_DIR = Path("/BICNAS2/group-northoff/jkokino/har_med_codes/00_QC/figures")
FD_THRESHOLD = 0.3  # mm, Goldberg et al. 2024

# ---------------------------------------------------------------------------
# Step 1: Setup — ensure output directory exists
# ---------------------------------------------------------------------------
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Derive subject ID from filename for figure title (e.g. "sub-01_ses-01")
stem = CONFOUNDS_PATH.name.replace(".tsv.gz", "").replace(".tsv", "")
subject_id = "_".join(stem.split("_")[:2])  # e.g. "sub-01_ses-01"

# ---------------------------------------------------------------------------
# Step 2: Load confounds file
# ---------------------------------------------------------------------------
print(f"Loading confounds from: {CONFOUNDS_PATH}")
df = pd.read_csv(CONFOUNDS_PATH, sep="\t", compression="gzip")
print(f"  Shape: {df.shape}  ({df.shape[0]} frames, {df.shape[1]} columns)")

# Verify required columns exist
required = {"framewise_displacement", "dvars"}
missing = required - set(df.columns)
if missing:
    fd_like = [c for c in df.columns if "fd" in c.lower() or "dvars" in c.lower()]
    raise ValueError(
        f"Missing columns: {missing}. "
        f"Columns containing 'fd' or 'dvars': {fd_like}"
    )
print("  Required columns (framewise_displacement, dvars) confirmed.")

# ---------------------------------------------------------------------------
# Step 3: Extract FD and DVARS; replace NaN with 0 for visualization only
# ---------------------------------------------------------------------------
fd_raw = df["framewise_displacement"].values.astype(float)   # keep NaN for stats
dvars_raw = df["dvars"].values.astype(float)

fd_plot = np.where(np.isnan(fd_raw), 0.0, fd_raw)      # NaN → 0 for plotting
dvars_plot = np.where(np.isnan(dvars_raw), 0.0, dvars_raw)

n_frames = len(fd_raw)

# ---------------------------------------------------------------------------
# Step 4: Summary statistics (computed on non-NaN values)
# ---------------------------------------------------------------------------
fd_valid = fd_raw[~np.isnan(fd_raw)]
dvars_valid = dvars_raw[~np.isnan(dvars_raw)]

n_censored = int(np.sum(fd_raw[~np.isnan(fd_raw)] > FD_THRESHOLD))
pct_censored = 100.0 * n_censored / len(fd_valid) if len(fd_valid) > 0 else 0.0

print("\n--- Motion Summary ---")
print(f"  Total frames          : {n_frames}")
print(f"  Mean FD               : {fd_valid.mean():.4f} mm")
print(f"  Median FD             : {np.median(fd_valid):.4f} mm")
print(f"  Max FD                : {fd_valid.max():.4f} mm")
print(f"  Frames with FD > {FD_THRESHOLD} mm : {n_censored}")
print(f"  % frames censored     : {pct_censored:.2f}%")
print(f"  Mean DVARS            : {dvars_valid.mean():.4f}")
print("----------------------\n")

# ---------------------------------------------------------------------------
# Step 5: Identify high-motion frames and save indices
# ---------------------------------------------------------------------------
# NaN FD treated as False (frame not censored) — np.nan > threshold is False
high_motion_mask = np.where(np.isnan(fd_raw), False, fd_raw > FD_THRESHOLD)
high_motion_indices = np.where(high_motion_mask)[0].astype(int)

indices_path = OUTPUT_DIR / f"{subject_id}_high_motion_indices.npy"
np.save(indices_path, high_motion_indices)

# Build 1-D censoring array for the strip panel (1 = censored, 0 = kept)
censor_strip = high_motion_mask.astype(float)

# ---------------------------------------------------------------------------
# Step 6: 3-panel figure
# ---------------------------------------------------------------------------
frames = np.arange(n_frames)

fig, axes = plt.subplots(
    3, 1,
    figsize=(10, 8),
    sharex=True,
    gridspec_kw={"height_ratios": [3, 3, 1]},
)
fig.suptitle(f"Motion QC — {subject_id}", fontsize=13, fontweight="bold", y=1.01)

# Panel 1: Framewise Displacement
ax1 = axes[0]
ax1.plot(frames, fd_plot, color="steelblue", linewidth=0.8, label="FD")
ax1.axhline(FD_THRESHOLD, color="black", linestyle="--", linewidth=1.0,
            label=f"Threshold ({FD_THRESHOLD} mm)")
ax1.set_ylabel("FD (mm)")
ax1.set_title("Framewise Displacement")
ax1.legend(fontsize=8, loc="upper right")
ax1.set_xlim(0, n_frames - 1)

# Panel 2: DVARS
ax2 = axes[1]
ax2.plot(frames, dvars_plot, color="darkorange", linewidth=0.8, label="DVARS")
ax2.set_ylabel("DVARS")
ax2.set_title("DVARS (raw, before denoising)")
ax2.legend(fontsize=8, loc="upper right")

# Panel 3: Censored frames strip
ax3 = axes[2]
cmap = mcolors.ListedColormap(["#d3d3d3", "#d62728"])  # light gray / red
ax3.imshow(
    censor_strip.reshape(1, -1),
    aspect="auto",
    cmap=cmap,
    vmin=0, vmax=1,
    interpolation="nearest",
    extent=[0, n_frames, 0, 1],
)
ax3.set_yticks([])
ax3.set_xlabel("Frame index")
ax3.set_title(f"Censored frames (FD > {FD_THRESHOLD} mm)")

plt.tight_layout()

figure_path = OUTPUT_DIR / f"{subject_id}_motion_qc.png"
fig.savefig(figure_path, dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------------------
# Step 7: Done
# ---------------------------------------------------------------------------
print(f"Figure saved  : {figure_path}")
print(f"Indices saved : {indices_path}")
