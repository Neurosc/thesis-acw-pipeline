#!/bin/bash
# Create master Glasser atlas using 3dUndump

template_1mm=/home/jkokino/meditation_project/templates/MNI/mni_icbm152_1mm.nii
template_3mm=/home/jkokino/meditation_project/templates/MNI/mni_icbm152_3mm.nii.gz
coords_file=/home/jkokino/meditation_project/templates/nonself_roi/glasser_coordinates_nonself_clean.txt
output_dir=/home/jkokino/meditation_project/templates/nonself_roi

cd $output_dir

# Convert coordinates file to 3dUndump format (X Y Z Value)
tail -n +2 $coords_file | awk '{print $3, $4, $5, $1}' > glasser_coords_undump.txt

# Create all spheres at once using 3dUndump
3dUndump \
    -prefix nonself_atlas_1mm \
    -master $template_1mm \
    -srad 4 \
    -xyz glasser_coords_undump.txt

# Convert to NIfTI
3dAFNItoNIFTI -prefix nonself_atlas_1mm.nii.gz nonself_atlas_1mm+tlrc

# Downsample to 3mm
3dresample \
    -input nonself_atlas_1mm.nii.gz \
    -master $template_3mm \
    -prefix nonself_atlas_3mm.nii.gz \
    -rmode NN

# Clean up intermediate files
rm -f nonself_atlas_1mm+tlrc.* glasser_coords_undump.txt

echo " Master atlas created: nonself_atlas_3mm.nii.gz"