import nibabel as nib
import numpy as np
import pandas as pd
import os
from pathlib import Path


# Base directory
base_dir   = '/BICNAS2/group-northoff/jkokino/normalized_1mm'
output_dir = '/home/jkokino/meditation_project/timeseries/nonself'
master_atlas = '/home/jkokino/meditation_project/templates/nonself_roi/nonself_atlas_1mm.nii.gz'
os.makedirs(output_dir, exist_ok=True)

# Task types
tasks = ['ca1', 'ca2', 'conc1', 'conc2', 'metta1', 'metta2']

def extract_roi_timeseries(bold_file, roi_atlas_file):
    """
    Extract timeseries for each ROI from the atlas
    """
    # Load functional data
    bold_img = nib.load(bold_file)
    bold_data = bold_img.get_fdata()  # (x, y, z, time)
    
    print(f"    BOLD shape: {bold_data.shape}")
    
    # Load ROI atlas
    roi_img = nib.load(roi_atlas_file)
    roi_atlas = roi_img.get_fdata()  # (x, y, z) with ROI numbers
    
    print(f"    ROI atlas shape: {roi_atlas.shape}")
    
    # Get unique ROI numbers (excluding 0 which is background)
    roi_numbers = np.unique(roi_atlas)
    roi_numbers = roi_numbers[roi_numbers > 0]  # Remove 0 (background)
    
    print(f"    Found {len(roi_numbers)} ROIs")
    
    # Extract timeseries for each ROI
    roi_timeseries = {}
    
    for roi_num in roi_numbers:
        # Create mask for this ROI
        roi_mask = (roi_atlas == roi_num)
        n_voxels = np.sum(roi_mask)
        
        if n_voxels == 0:
            print(f"      Warning: ROI {int(roi_num)} has 0 voxels!")
            continue
        
        # Average voxels in this ROI across time
        # bold_data[roi_mask, :] gets all timepoints for voxels in this ROI
        timeseries = bold_data[roi_mask].mean(axis=0)
        roi_timeseries[int(roi_num)] = timeseries
        
        if int(roi_num) <= 3:  # Print first few for debugging
            print(f"      ROI {int(roi_num)}: {n_voxels} voxels, {len(timeseries)} timepoints")
    
    return roi_timeseries

print("Function defined!")

# Change to False when ready to run all subjects
TEST_MODE = False

for group in ['controls', 'meditators']:
    group_dir = os.path.join(base_dir, group)
    subject_dirs = sorted([d for d in os.listdir(group_dir)
                          if d.startswith('sub-') and
                          os.path.isdir(os.path.join(group_dir, d))])
    
    print(f"Found {len(subject_dirs)} subjects in {group}")
    
    for subject in subject_dirs:
        print(f"\n  Processing: {subject}")

        func_dir = os.path.join(group_dir, subject, 'func')
        
        # Create output directory for this subject
        subject_output = os.path.join(output_dir, group, subject)
        os.makedirs(subject_output, exist_ok=True)
        
        # Process each task
        for task in tasks:
            bold_file = os.path.join(func_dir, f'{subject}_task-{task}_bold_space-MNI.nii.gz')            

            try:
                # Extract ROI timeseries 
                roi_timeseries = extract_roi_timeseries(bold_file, master_atlas)
                
                # Save as single CSV
                df = pd.DataFrame(roi_timeseries)
                df.index.name = 'Timepoint'
                csv_file = os.path.join(subject_output, f'{subject}_{task}_timeseries.csv')
                df.to_csv(csv_file)

                
                print(f"     Saved {len(roi_timeseries)} ROI timeseries for {task}")
                
            except Exception as e:
                print(f"     Error in {task}: {str(e)}")
                import traceback
                traceback.print_exc()

        if TEST_MODE:
            print("TEST MODE: stopping after first subject")
            break
    
    if TEST_MODE:
        break