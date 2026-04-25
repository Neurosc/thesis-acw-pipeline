import nibabel as nib
import numpy as np
a1 = nib.load('self_atlas_1mm.nii.gz')
a3 = nib.load('self_atlas_3mm.nii.gz')
print('1mm unique values:', np.unique(a1.get_fdata()))
print('3mm unique values:', np.unique(a3.get_fdata()))
