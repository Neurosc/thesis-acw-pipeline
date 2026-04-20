# ══════════════════════════════════════════════════════════════════════════════
# ROI-Level Permutation Test: Controls vs Meditators
# ══════════════════════════════════════════════════════════════════════════════
#
# Pipeline:
#   1. Load coordinate files to get ROI names and metadata
#   2. Extract per-ROI tau values (averaged across scans within subjects)
#   3. Run permutation test for each ROI (controls vs meditators)
#   4. Apply FDR correction for multiple comparisons
#   5. Save results
#
# Output files:
#   - roi_level_permutation_results.csv (all 364 ROIs)
#   - significant_rois_coordinates.csv (ROIs with p < 0.01 for visualization)
#
# ══════════════════════════════════════════════════════════════════════════════

using MultipleTesting, DataFrames, CSV, Random, JLD2, Statistics, IntrinsicTimescales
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
VIS_THRESHOLD = 0.01  # p-value threshold for visualization output


# ══════════════════════════════════════════════════════════════════════════════
# STEP 1: FIND DATA FILES
# ══════════════════════════════════════════════════════════════════════════════

function find_acw_files(path)
    """Return (self_files, nonself_files) for a given directory."""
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
# STEP 2: LOAD ROI METADATA (names and layers from coordinate files)
# ══════════════════════════════════════════════════════════════════════════════

println("\nLoading ROI metadata...")

self_coords = readlines(SELF_COORDS_PATH)
nonself_coords = readlines(NONSELF_COORDS_PATH)

n_self_rois = length(self_coords) - 1      # -1 for header
n_nonself_rois = length(nonself_coords) - 1
n_total_rois = n_self_rois + n_nonself_rois

# Extract ROI names and layers
all_roi_names = Vector{String}(undef, n_total_rois)
all_roi_layers = Vector{String}(undef, n_total_rois)

for i in 1:n_self_rois
    parts = split(self_coords[i + 1])  # +1 to skip header
    all_roi_names[i] = parts[2]
    all_roi_layers[i] = parts[6]
end

for i in 1:n_nonself_rois
    parts = split(nonself_coords[i + 1])
    all_roi_names[n_self_rois + i] = parts[2]
    all_roi_layers[n_self_rois + i] = "Nonself"
end

println("  Self ROIs: $n_self_rois")
println("  Nonself ROIs: $n_nonself_rois")
println("  Total: $n_total_rois")


# ══════════════════════════════════════════════════════════════════════════════
# STEP 3: EXTRACT PER-ROI TAU VALUES
# ══════════════════════════════════════════════════════════════════════════════
#
# For each subject: average tau across scans for each ROI separately
# Result: one tau value per ROI per subject
#

println("\nExtracting per-ROI tau values...")

function get_subject_roi_tau(filepath)
    """
    Extract per-ROI tau values for one subject (averaged across scans).
    Returns: Vector of length n_rois, or nothing if file is empty/invalid
    """
    data = load(filepath)
    scans = data["scans"]
    
    if isempty(scans)
        return nothing
    end
    
    # Index 2 = tau (index 1 = AUC)
    tau_per_scan = [scan.acw_results[2] for scan in scans]
    
    if isempty(tau_per_scan)
        return nothing
    end
    
    # Stack as matrix: scans × ROIs
    tau_matrix = reduce(hcat, tau_per_scan)'
    
    # Average across scans for each ROI (ignoring NaNs)
    n_rois = size(tau_matrix, 2)
    roi_means = [mean(filter(!isnan, tau_matrix[:, roi])) for roi in 1:n_rois]
    
    return roi_means
end

function extract_group_data(files, group_name)
    """Extract tau data for all subjects in a group, return as matrix."""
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

# Extract all data (result: matrices of subjects × ROIs)
control_self_matrix = extract_group_data(control_self_files, "Control self")
control_nonself_matrix = extract_group_data(control_nonself_files, "Control nonself")
med_self_matrix = extract_group_data(med_self_files, "Meditator self")
med_nonself_matrix = extract_group_data(med_nonself_files, "Meditator nonself")

# Combine self + nonself ROIs horizontally (subjects × 364 ROIs)
control_matrix = hcat(control_self_matrix, control_nonself_matrix)
med_matrix = hcat(med_self_matrix, med_nonself_matrix)

println("\nFinal matrices:")
println("  Controls: $(size(control_matrix)) (subjects × ROIs)")
println("  Meditators: $(size(med_matrix)) (subjects × ROIs)")


# ══════════════════════════════════════════════════════════════════════════════
# STEP 4: RUN PERMUTATION TEST FOR EACH ROI
# ══════════════════════════════════════════════════════════════════════════════
#
# For each ROI:
#   1. Calculate real difference (median controls - median meditators)
#   2. Shuffle group labels 1000 times to build null distribution
#   3. p-value = proportion of null differences >= real difference
#

println("\nRunning permutation tests ($N_PERMUTATIONS permutations per ROI)...")

perm_pvalues = Float64[]
perm_differences = Float64[]

for roi in 1:n_total_rois
    # Get tau values for this ROI (remove NaNs)
    control_roi = filter(!isnan, control_matrix[:, roi])
    med_roi = filter(!isnan, med_matrix[:, roi])
    
    # Skip if too few subjects
    if length(control_roi) < 3 || length(med_roi) < 3
        push!(perm_differences, NaN)
        push!(perm_pvalues, NaN)
        continue
    end
    
    # Real difference (positive = controls > meditators)
    real_diff = median(control_roi) - median(med_roi)
    push!(perm_differences, real_diff)
    
    # Build null distribution by shuffling group labels
    all_subjects = vcat(control_roi, med_roi)
    n_controls = length(control_roi)
    
    null_diffs = Float64[]
    for _ in 1:N_PERMUTATIONS
        shuffled = shuffle(all_subjects)
        perm_diff = median(shuffled[1:n_controls]) - median(shuffled[n_controls+1:end])
        push!(null_diffs, perm_diff)
    end
    
    # Two-tailed p-value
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
println("PERMUTATION TEST RESULTS")
println("="^80)
println("Significant after FDR (p_adj < 0.05): $n_significant / $n_total_rois")
println("Trend-level (p_raw < 0.01): $n_trend")

# Top 10 ROIs
top10_idx = sortperm(perm_pvalues)[1:10]

println("\nTop 10 ROIs:")
println("-"^95)
println("$(lpad("Rank", 5)) $(lpad("ROI Name", 40)) $(lpad("Layer", 15)) $(lpad("Diff", 8)) $(lpad("p-perm", 8)) $(lpad("p-adj", 8))")
println("-"^95)

for (rank, idx) in enumerate(top10_idx)
    println(
        "$(lpad(rank, 5)) " *
        "$(lpad(all_roi_names[idx], 40)) " *
        "$(lpad(all_roi_layers[idx], 15)) " *
        "$(lpad(round(perm_differences[idx], digits=2), 8)) " *
        "$(lpad(round(perm_pvalues[idx], digits=4), 8)) " *
        "$(lpad(round(adjusted_pvalues[idx], digits=4), 8))"
    )
end
println("-"^95)


# ══════════════════════════════════════════════════════════════════════════════
# STEP 7: SAVE RESULTS
# ══════════════════════════════════════════════════════════════════════════════

# Full results DataFrame
results_df = DataFrame(
    ROI_Index = 1:n_total_rois,
    ROI_Name = all_roi_names,
    Layer = all_roi_layers,
    ROI_Type = vcat(fill("Self", n_self_rois), fill("Nonself", n_nonself_rois)),
    Median_Diff = perm_differences,
    P_Permutation = perm_pvalues,
    P_Adjusted_FDR = adjusted_pvalues,
    Significant = adjusted_pvalues .< 0.05
)
sort!(results_df, :P_Permutation)

# Visualization DataFrame (only ROIs below threshold, with coordinates)
vis_indices = findall(perm_pvalues .< VIS_THRESHOLD)
vis_rows = []

for idx in vis_indices
    # Get coordinates from appropriate file
    if idx <= n_self_rois
        parts = split(self_coords[idx + 1])
    else
        parts = split(nonself_coords[idx - n_self_rois + 1])
    end
    
    push!(vis_rows, (
        ROI_Index = idx,
        ROI_Name = all_roi_names[idx],
        ROI_Type = idx <= n_self_rois ? "Self" : "Nonself",
        Layer = all_roi_layers[idx],
        X = parse(Float64, parts[3]),
        Y = parse(Float64, parts[4]),
        Z = parse(Float64, parts[5]),
        Median_Diff = perm_differences[idx],
        P_Value = perm_pvalues[idx],
        P_Adjusted = adjusted_pvalues[idx]
    ))
end
vis_df = DataFrame(vis_rows)

# Save
CSV.write(joinpath(OUTPUT_PATH, "roi_level_permutation_results.csv"), results_df)
CSV.write(joinpath(OUTPUT_PATH, "significant_rois_coordinates.csv"), vis_df)

println("\n" * "="^80)
println("FILES SAVED")
println("="^80)
println("1. roi_level_permutation_results.csv - All $n_total_rois ROIs")
println("2. significant_rois_coordinates.csv - $(nrow(vis_df)) ROIs with p < $VIS_THRESHOLD")
println("="^80)