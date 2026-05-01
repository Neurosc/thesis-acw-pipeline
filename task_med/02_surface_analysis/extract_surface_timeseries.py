import scipy.io
import numpy as np
import pandas as pd
import os

# ── Paths ──────────────────────────────────────────────────────────────────────
parcels_file   = "/home/jkokino/archive/Kaan_code_myelin/DATA/myDataParcels.txt"
data_root      = "/home/jkokino/meditation_project/data/parcellated"
output_root    = "/home/jkokino/meditation_project/timeseries_surface"

groups = {
    "controls":   "control",
    "meditators": "meditator"
}

# ── Scan intervals (1-indexed, inclusive) ─────────────────────────────────────
# Each block of 194 timepoints = one scan
scan_intervals = {
    "metta1": (1,   194),
    "metta2": (195, 388),
    "conc1":  (389, 582),
    "conc2":  (583, 776),
    "ca1":    (777, 970),
    "ca2":    (971, 1164),
}

# ── Load parcel labels (self vs nonself) ───────────────────────────────────────
print("Loading parcel labels...")
self_indices    = []
nonself_indices = []

with open(parcels_file, "r") as f:
    for i, line in enumerate(f):
        parts = line.strip().split("\t")
        if len(parts) < 2:
            continue
        # value is in second column like [[1]] or [[2]]
        val_str = parts[1].strip()
        val = int(val_str.replace("[", "").replace("]", "").strip())
        if val == 2:
            self_indices.append(i)       # 0-indexed
        else:
            nonself_indices.append(i)    # 0-indexed

print(f"Self ROIs:    {len(self_indices)}")
print(f"Nonself ROIs: {len(nonself_indices)}")

# Column names = 1-indexed parcel numbers
self_col_names    = [i + 1 for i in self_indices]
nonself_col_names = [i + 1 for i in nonself_indices]

# ── Process all subjects ───────────────────────────────────────────────────────
for group_out, group_in in groups.items():
    group_path = os.path.join(data_root, group_in)
    subjects   = sorted(os.listdir(group_path))

    for subject in subjects:
        mat_path = os.path.join(group_path, subject,
                                f"{subject}_concatenated_fsLR32K.parcellated.mat")

        if not os.path.exists(mat_path):
            print(f"WARNING: Missing file for {subject}, skipping.")
            continue

        print(f"Processing {subject} ({group_out})...")
        mat  = scipy.io.loadmat(mat_path)
        data = mat["parcellated"]  # shape: (1164, 360) — timepoints × ROIs

        for scan_name, (start, end) in scan_intervals.items():
            # Convert to 0-indexed
            scan_data = data[start-1:end, :]  # shape: (194, 360)

            # ── Self CSV ──────────────────────────────────────────────────────
            self_data = scan_data[:, self_indices]
            self_df   = pd.DataFrame(self_data, columns=self_col_names)
            self_df.insert(0, "Timepoint", range(len(self_df)))

            self_dir = os.path.join(output_root, "self", group_out, subject)
            os.makedirs(self_dir, exist_ok=True)
            self_path = os.path.join(self_dir, f"{subject}_{scan_name}_timeseries.csv")
            self_df.to_csv(self_path, index=False)

            # ── Nonself CSV ───────────────────────────────────────────────────
            nonself_data = scan_data[:, nonself_indices]
            nonself_df   = pd.DataFrame(nonself_data, columns=nonself_col_names)
            nonself_df.insert(0, "Timepoint", range(len(nonself_df)))

            nonself_dir = os.path.join(output_root, "nonself", group_out, subject)
            os.makedirs(nonself_dir, exist_ok=True)
            nonself_path = os.path.join(nonself_dir, f"{subject}_{scan_name}_timeseries.csv")
            nonself_df.to_csv(nonself_path, index=False)

        print(f"  Done: {scan_name} saved.")

print("\n=== ALL DONE ===")
print(f"Output: {output_root}")
