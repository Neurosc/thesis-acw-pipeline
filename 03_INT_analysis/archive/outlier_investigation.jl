# ══════════════════════════════════════════════════════════════════════════════
# ROI-Level Permutation Test: Controls vs Meditators
# ══════════════════════════════════════════════════════════════════════════════
#
# Pipeline:
#   1. Load coordinate files to get ROI names and metadata
#   2. Exclude artifact-prone ROIs (OFC, anterior temporal)
#   3. Extract per-ROI tau values (averaged across scans within subjects)
#   4. Run permutation test for each ROI (controls vs meditators)
#   5. Apply FDR correction for multiple comparisons
#   6. Save results
#
# ══════════════════════════════════════════════════════════════════════════════

using MultipleTesting, DataFrames, CSV, Random, JLD2, Statistics
using DataFrames: combine
Random.seed!(123)

# Load helper functions
include("C:/Users/JLU-MBB/Desktop/Thesis/codes/INT_analysis/01_functions.jl")


# ══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION
# ══════════════════════════════════════════════════════════════════════════════

CONTROL_PATH = "C:/Users/JLU-MBB/Desktop/Thesis/results/ACW_results/controls"
MEDITATOR_PATH = "C:/Users/JLU-MBB/Desktop/Thesis/results/ACW_results/meditators"
SELF_COORDS_PATH = "C:/Users/JLU-MBB/Desktop/Thesis/atlases/glasser_coordinates_self.txt"
NONSELF_COORDS_PATH = "C:/Users/JLU-MBB/Desktop/Thesis/atlases/glasser_coordinates_nonself_clean.txt"
OUTPUT_PATH = "C:/Users/JLU-MBB/Desktop/Thesis"

N_PERMUTATIONS = 1000
VIS_THRESHOLD = 0.01

# Artifact-prone ROIs to exclude (OFC and anterior temporal regions)
# These showed consistent outliers (tau >15 sec) in >50% of subjects
EXCLUDE_ROIS = [
    "R_47l_ROI", "R_47m_ROI", "R_47s_ROI", "L_47s_ROI", "L_47m_ROI",
    "L_TGd_ROI", "L_11l_ROI", "R_11l_ROI", "R_10pp_ROI", "L_10v_ROI",
    "R_TE2p_ROI", "R_10v_ROI", "R_13l_ROI", "R_OFC_ROI", "R_pOFC_ROI",
    "L_TE1p_ROI"
]


# ══════════════════════════════════════════════════════════════════════════════
# STEP 1: FIND DATA FILES
# ══════════════════════════════════════════════════════════════════════════════

function find_acw_files(path)
    all_files = readdir(path, join=true)
    self_files = filter(f -> contains(f, "timeseries_self") && endswith(f, ".jld2"), all_files)
    nonself_files = filter(f -> contains(f, "timeseries_nonself") && endswith(f, ".jld2"), all_files)
    return self_files, nonself_files
end

control_self_files, control_nonself_files = find_acw_files(CONTROL_PATH)
med_self_files, med_nonself_files = find_acw_files(MEDITATOR_PATH)

println("Files found:")
println("  Control: $(length(control_self_files)) self, $(length(control_nonself_files)) nonself")
println("  Meditator: $(length(med_self_files)) self, $(length(med_nonself_files)) nonself")


# ══════════════════════════════════════════════════════════════════════════════
# STEP 2: LOAD ROI METADATA AND IDENTIFY EXCLUDED ROIs
# ══════════════════════════════════════════════════════════════════════════════

println("\nLoading ROI metadata...")

self_coords = readlines(SELF_COORDS_PATH)
nonself_coords = readlines(NONSELF_COORDS_PATH)

n_self_rois = length(self_coords) - 1
n_nonself_rois = length(nonself_coords) - 1
n_total_rois = n_self_rois + n_nonself_rois

# Extract ROI names and layers
all_roi_names = Vector{String}(undef, n_total_rois)
all_roi_layers = Vector{String}(undef, n_total_rois)

for i in 1:n_self_rois
    parts = split(self_coords[i + 1])
    all_roi_names[i] = parts[2]
    all_roi_layers[i] = parts[6]
end

for i in 1:n_nonself_rois
    parts = split(nonself_coords[i + 1])
    all_roi_names[n_self_rois + i] = parts[2]
    all_roi_layers[n_self_rois + i] = "Nonself"
end

# Identify which ROIs to include (not in exclusion list)
include_mask = [!(name in EXCLUDE_ROIS) for name in all_roi_names]
included_indices = findall(include_mask)
n_included = length(included_indices)
n_excluded = n_total_rois - n_included

println("  Total ROIs: $n_total_rois")
println("  Excluded (artifact-prone): $n_excluded")
println("  Included in analysis: $n_included")


# ══════════════════════════════════════════════════════════════════════════════
# STEP 3: EXTRACT PER-ROI TAU VALUES
# ══════════════════════════════════════════════════════════════════════════════

println("\nExtracting per-ROI tau values...")

function get_subject_roi_tau(filepath)
    data = load(filepath)
    scans = data["scans"]
    
    if isempty(scans)
        return nothing
    end
    
    tau_per_scan = [scan.acw_results[2] for scan in scans]
    
    if isempty(tau_per_scan)
        return nothing
    end
    
    tau_matrix = reduce(hcat, tau_per_scan)'
    n_rois = size(tau_matrix, 2)
    roi_means = [mean(filter(!isnan, tau_matrix[:, roi])) for roi in 1:n_rois]
    
    return roi_means
end

function extract_group_data(files, group_name)
    data_list = []
    for (idx, f) in enumerate(files)
        tau_vec = get_subject_roi_tau(f)
        if tau_vec === nothing
            println("  WARNING: $group_name subject $idx returned nothing")
        else
            push!(data_list, tau_vec)
        end
    end
    println("  $group_name: $(length(data_list)) valid subjects")
    return isempty(data_list) ? nothing : reduce(hcat, data_list)'
end

control_self_matrix = extract_group_data(control_self_files, "Control self")
control_nonself_matrix = extract_group_data(control_nonself_files, "Control nonself")
med_self_matrix = extract_group_data(med_self_files, "Meditator self")
med_nonself_matrix = extract_group_data(med_nonself_files, "Meditator nonself")

control_matrix = hcat(control_self_matrix, control_nonself_matrix)
med_matrix = hcat(med_self_matrix, med_nonself_matrix)

println("\nFinal matrices (before exclusion):")
println("  Controls: $(size(control_matrix)) (subjects × ROIs)")
println("  Meditators: $(size(med_matrix)) (subjects × ROIs)")


# ══════════════════════════════════════════════════════════════════════════════
# STEP 4: RUN PERMUTATION TEST (only on included ROIs)
# ══════════════════════════════════════════════════════════════════════════════

println("\nRunning permutation tests on $n_included ROIs ($N_PERMUTATIONS permutations each)...")

perm_pvalues = Float64[]
perm_differences = Float64[]
tested_indices = Int[]

for roi in included_indices
    control_roi = filter(!isnan, control_matrix[:, roi])
    med_roi = filter(!isnan, med_matrix[:, roi])
    
    if length(control_roi) < 3 || length(med_roi) < 3
        push!(perm_differences, NaN)
        push!(perm_pvalues, NaN)
        push!(tested_indices, roi)
        continue
    end
    
    # Real difference (positive = controls > meditators)
    real_diff = median(control_roi) - median(med_roi)
    push!(perm_differences, real_diff)
    push!(tested_indices, roi)
    
    # Null distribution
    all_subjects = vcat(control_roi, med_roi)
    n_controls = length(control_roi)
    
    null_diffs = Float64[]
    for _ in 1:N_PERMUTATIONS
        shuffled = shuffle(all_subjects)
        perm_diff = median(shuffled[1:n_controls]) - median(shuffled[n_controls+1:end])
        push!(null_diffs, perm_diff)
    end
    
    p_val = mean(abs.(null_diffs) .>= abs(real_diff))
    push!(perm_pvalues, p_val)
end

println("  Permutation tests complete.")


# ══════════════════════════════════════════════════════════════════════════════
# STEP 5: FDR CORRECTION
# ══════════════════════════════════════════════════════════════════════════════

valid_idx = findall(.!isnan.(perm_pvalues))
adjusted_pvalues = fill(NaN, length(perm_pvalues))
adjusted_pvalues[valid_idx] = adjust(perm_pvalues[valid_idx], BenjaminiHochberg())


# ══════════════════════════════════════════════════════════════════════════════
# STEP 6: PRINT RESULTS
# ══════════════════════════════════════════════════════════════════════════════

n_significant = sum(adjusted_pvalues .< 0.05)
n_trend = sum(perm_pvalues .< 0.01)

println("\n" * "="^80)
println("PERMUTATION TEST RESULTS (excluding $n_excluded artifact-prone ROIs)")
println("="^80)
println("Tested ROIs: $n_included")
println("Significant after FDR (p_adj < 0.05): $n_significant")
println("Trend-level (p_raw < 0.01): $n_trend")

# Top 10 ROIs
sorted_order = sortperm(perm_pvalues)
top10 = sorted_order[1:min(10, length(sorted_order))]

println("\nTop 10 ROIs (Controls > Meditators = positive difference):")
println("-"^100)
println("$(lpad("Rank", 5)) $(rpad("ROI Name", 35)) $(lpad("Type", 10)) $(lpad("Layer", 15)) $(lpad("Diff", 8)) $(lpad("p-perm", 10)) $(lpad("p-adj", 10))")
println("-"^100)

for (rank, i) in enumerate(top10)
    roi = tested_indices[i]
    roi_type = roi <= n_self_rois ? "Self" : "Nonself"
    println(
        "$(lpad(rank, 5)) " *
        "$(rpad(all_roi_names[roi], 35)) " *
        "$(lpad(roi_type, 10)) " *
        "$(lpad(all_roi_layers[roi], 15)) " *
        "$(lpad(round(perm_differences[i], digits=2), 8)) " *
        "$(lpad(round(perm_pvalues[i], digits=4), 10)) " *
        "$(lpad(round(adjusted_pvalues[i], digits=4), 10))"
    )
end
println("-"^100)


# ══════════════════════════════════════════════════════════════════════════════
# STEP 7: SAVE RESULTS
# ══════════════════════════════════════════════════════════════════════════════

# Build results DataFrame
results_df = DataFrame(
    ROI_Index = tested_indices,
    ROI_Name = [all_roi_names[i] for i in tested_indices],
    Layer = [all_roi_layers[i] for i in tested_indices],
    ROI_Type = [i <= n_self_rois ? "Self" : "Nonself" for i in tested_indices],
    Median_Diff = perm_differences,
    P_Permutation = perm_pvalues,
    P_Adjusted_FDR = adjusted_pvalues,
    Significant = adjusted_pvalues .< 0.05
)
sort!(results_df, :P_Permutation)

# Visualization DataFrame (ROIs below threshold with coordinates)
sig_mask = perm_pvalues .< VIS_THRESHOLD
sig_indices = findall(sig_mask)
vis_rows = []

for i in sig_indices
    roi = tested_indices[i]
    
    if roi <= n_self_rois
        parts = split(self_coords[roi + 1])
    else
        parts = split(nonself_coords[roi - n_self_rois + 1])
    end
    
    push!(vis_rows, (
        ROI_Index = roi,
        ROI_Name = all_roi_names[roi],
        ROI_Type = roi <= n_self_rois ? "Self" : "Nonself",
        Layer = all_roi_layers[roi],
        X = parse(Float64, parts[3]),
        Y = parse(Float64, parts[4]),
        Z = parse(Float64, parts[5]),
        Median_Diff = perm_differences[i],
        P_Value = perm_pvalues[i],
        P_Adjusted = adjusted_pvalues[i]
    ))
end
vis_df = DataFrame(vis_rows)

# Save
CSV.write(joinpath(OUTPUT_PATH, "roi_permutation_results_clean.csv"), results_df)
CSV.write(joinpath(OUTPUT_PATH, "significant_rois_coordinates_clean.csv"), vis_df)

println("\n" * "="^80)
println("FILES SAVED")
println("="^80)
println("1. roi_permutation_results_clean.csv - $n_included ROIs (excluding artifacts)")
println("2. significant_rois_coordinates_clean.csv - $(nrow(vis_df)) ROIs with p < $VIS_THRESHOLD")
println("="^80)