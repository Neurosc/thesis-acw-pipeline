#!/bin/bash
# Test supervisor's method vs 3dUndump method

template_dir=/home/jkokino/meditation_project/templates/MNI_files
output_dir=/home/jkokino/meditation_project/templates/glasser_files
cd $output_dir

template_3mm=$template_dir/mni_icbm152_3mm.nii.gz
template_1mm=$template_dir/mni_icbm152_t1_tal_nlin_asym_09c.nii

# Method 1: Supervisor's 3dcalc method
echo "Creating sphere with supervisor's method..."
a=34; b=14; c=12
3dcalc \
    -a $template_3mm \
    -expr "step(16-(x+$a)*(x+$a)-(y+$b)*(y+$b)-(z-$c)*(z-$c))" \
    -prefix $output_dir/test_supervisor_method.nii.gz

# Method 2: 3dUndump with MNI coordinates
echo "Creating sphere with 3dUndump method..."
echo "-34 14 12 1" > $output_dir/test_coord.txt

3dUndump \
    -prefix test_undump_method \
    -master $template_1mm \
    -srad 4 \
    -xyz $output_dir/test_coord.txt

3dAFNItoNIFTI -prefix $output_dir/test_undump_method.nii.gz test_undump_method+tlrc

# Downsample to 3mm
3dresample \
    -input $output_dir/test_undump_method.nii.gz \
    -master $template_3mm \
    -prefix $output_dir/test_undump_method_3mm.nii.gz \
    -rmode NN

# Clean up
rm -f test_undump_method+tlrc.* test_coord.txt

echo "Done! Compare these files in FSLeyes:"
echo "  $output_dir/test_supervisor_method.nii.gz"
echo "  $output_dir/test_undump_method_3mm.nii.gz"