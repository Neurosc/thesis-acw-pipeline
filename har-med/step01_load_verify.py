import nibabel as nib
import pandas as pd
import numpy as np

BOLD_FILE = (
    "/BICNAS2/group-northoff/jkokino/data/dmt_med/derivatives/fmriprep"
    "/sub-01/ses-01/func"
    "/sub-01_ses-01_task-rest_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz"
)
CONFOUNDS_FILE = (
    "/BICNAS2/group-northoff/jkokino/data/dmt_med/derivatives/fmriprep"
    "/sub-01/ses-01/func"
    "/sub-01_ses-01_task-rest_desc-confounds_timeseries.tsv.gz"
)

# ── BOLD ──────────────────────────────────────────────────────────────────────
print("=" * 60)
print("BOLD IMAGE")
print("=" * 60)

img = nib.load(BOLD_FILE)
data = img.get_fdata()

tr = img.header.get_zooms()[3]

print(f"Shape         : {img.shape}  (x, y, z, timepoints)")
print(f"TR from header: {tr} s")
print(f"Signal min    : {data.min():.4f}")
print(f"Signal max    : {data.max():.4f}")

# ── CONFOUNDS ─────────────────────────────────────────────────────────────────
print()
print("=" * 60)
print("CONFOUNDS")
print("=" * 60)

conf = pd.read_csv(CONFOUNDS_FILE, sep="\t")

print(f"Rows          : {conf.shape[0]}")
print(f"Columns       : {conf.shape[1]}")
print()
print("Column names:")
for col in conf.columns:
    print(f"  {col}")

# ── NaN CHECK ─────────────────────────────────────────────────────────────────
print()
print("=" * 60)
print("NaN CHECK (columns with NaNs only)")
print("=" * 60)

nan_counts = conf.isnull().sum()
nan_cols = nan_counts[nan_counts > 0]

if nan_cols.empty:
    print("No NaNs found in any column.")
else:
    for col, count in nan_cols.items():
        print(f"  {col:<50} {count} NaN(s)")
