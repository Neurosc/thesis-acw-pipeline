#!/bin/bash
# 01_normalize_to_mni_1mm.sh
# Normalize all subjects to 1mm MNI space
# Uses linear interpolation and float32 to save storage

new_storage=/BICNAS2/group-northoff/jkokino
base_dir=/home/jkokino/meditation_project/data/preprocessed/BIDS_nifti
mni_template=/home/jkokino/meditation_project/templates/MNI/mni_icbm152_1mm.nii

for group in controls meditators; do
    for subject_dir in $base_dir/$group/sub-*/; do
        subject=$(basename $subject_dir)

        anat_dir=$subject_dir/anat
        func_dir=$subject_dir/func

        mkdir -p $new_storage/normalized_1mm/$group/$subject/func

        cd $anat_dir

        transform_matrix=${subject}_T1w_at.nii.Xaff12.1D

        for bold_file in $func_dir/*_bold.nii.gz; do
            [[ $bold_file == *"_space-MNI"* ]] && continue

            filename=$(basename $bold_file .nii.gz)
            output_file=$new_storage/normalized_1mm/$group/$subject/func/${filename}_space-MNI.nii.gz

            # Skip if already done
            [ -f $output_file ] && continue

            echo "Processing: $subject / $filename"

            # Deoblique
            temp_deoblique=/tmp/${subject}_${filename}_deoblique.nii.gz
            3dWarp -deoblique -prefix $temp_deoblique $bold_file > /dev/null 2>&1

            # Normalize to 1mm with linear interpolation and float32
            3dAllineate \
                -1Dmatrix_apply $transform_matrix \
                -input $temp_deoblique \
                -master $mni_template \
                -prefix $output_file \
                -final linear \
                -float \
                > /dev/null 2>&1

            3drefit -space MNI $output_file

            rm -f $temp_deoblique
            echo "  Done: $output_file"
        done
    done
done
echo "All subjects normalized to 1mm!"