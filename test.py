import scipy.io as sio
import numpy as np

test_file = "/home/jkokino/meditation_project/data/parcellated/control/sub-048/sub-048_concatenated_fsLR32K.parcellated.mat"
data = sio.loadmat(test_file)

# Get ROI labels (clean them up)
roi_labels_raw = data['ROI_labels'].flatten()
roi_labels = [str(r[0]).strip('[]') for r in roi_labels_raw]

print("First 10 cleaned ROI labels:")
for i, label in enumerate(roi_labels[:10]):
    print(f"  {i}: {label}")

print(f"\nTotal ROIs: {len(roi_labels)}")