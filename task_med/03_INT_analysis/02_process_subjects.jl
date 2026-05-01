# ══════════════════════════════════════════════════════════════════════════════
# ACW Group Analysis (Scan-First Approach)
# ══════════════════════════════════════════════════════════════════════════════
# 
# Pipeline:
#   1. Load ACW results for controls and meditators (self & nonself ROIs)
#   2. For each subject: median across ROIs per scan, then mean across 6 scans
#   3. Pair subjects (keep only those with both self & nonself data)
#   4. Run statistical tests (within-group and between-group)
#
# Methodological notes:
#   - Median across ROIs: robust to right-skewed tau distributions
#   - Mean across scans: scans are independent replicates
#   - No bootstrap: ROI count imbalance (37 vs 327) doesn't bias between-group comparisons
#
# ══════════════════════════════════════════════════════════════════════════════

using Statistics, DataFrames, HypothesisTests, JLD2

# Load helper functions
include("C:\\Users\\JLU-MBB\\Desktop\\Thesis\\codes\\INT_analysis\\01_functions.jl")  

# ══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION
# ══════════════════════════════════════════════════════════════════════════════

ACW_TYPE = :tau  # :tau or :auc

CONTROL_PATH = "C:/Users/JLU-MBB/Desktop/Thesis/results/ACW_results_surface/controls"
MEDITATOR_PATH = "C:/Users/JLU-MBB/Desktop/Thesis/results/ACW_results_surface/meditators"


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


# ══════════════════════════════════════════════════════════════════════════════
# STEP 2: COMPUTE SUBJECT-LEVEL ACW VALUES
# ══════════════════════════════════════════════════════════════════════════════
# 
# Both self and nonself use the same approach:
#   → Median across ROIs per scan (robust to skewed distributions)
#   → Mean across 6 scans (scans are independent replicates)
#

function process_files(files; acw_type=:tau)
    """
    Process ROI files: median across ROIs per scan, mean across scans.
    Returns DataFrame with columns [:subject, :subject_mean_acw]
    """
    # Get all scan-level data
    all_scans = vcat([get_all_scans_acw(f, acw_type=acw_type) for f in files]...)
    df = DataFrame(all_scans)
    
    # Mean across scans within each subject
    grouped = groupby(df, :subject)
    return DataFrames.combine(grouped, :acw => mean => :subject_mean_acw)
end

# Process all groups (same function for self and nonself now)
control_self = process_files(control_self_files, acw_type=ACW_TYPE)
control_nonself = process_files(control_nonself_files, acw_type=ACW_TYPE)
med_self = process_files(med_self_files, acw_type=ACW_TYPE)
med_nonself = process_files(med_nonself_files, acw_type=ACW_TYPE)


# ══════════════════════════════════════════════════════════════════════════════
# STEP 3: PAIR SUBJECTS (keep only those with both self & nonself data)
# ══════════════════════════════════════════════════════════════════════════════

function pair_self_nonself(self_df, nonself_df)
    """
    Join self and nonself data on subject ID, remove any NaN rows.
    Returns DataFrame with columns [:subject, :self_acw, :nonself_acw]
    """
    paired = innerjoin(
        rename(self_df, :subject_mean_acw => :self_acw),
        rename(nonself_df, :subject_mean_acw => :nonself_acw),
        on=:subject
    )
    # Remove subjects with missing data
    return filter(row -> !isnan(row.self_acw) && !isnan(row.nonself_acw), paired)
end

control_paired = pair_self_nonself(control_self, control_nonself)
med_paired = pair_self_nonself(med_self, med_nonself)


# ══════════════════════════════════════════════════════════════════════════════
# STEP 4: GROUP SUMMARY
# ══════════════════════════════════════════════════════════════════════════════

function print_summary(name, df)
    println("  $name Self     (N=$(nrow(df))): $(round(mean(df.self_acw), digits=2)) ± $(round(std(df.self_acw), digits=2))")
    println("  $name Nonself  (N=$(nrow(df))): $(round(mean(df.nonself_acw), digits=2)) ± $(round(std(df.nonself_acw), digits=2))")
end

println("\n" * "="^60)
println("GROUP SUMMARY ($(ACW_TYPE))")
println("="^60)
print_summary("Controls", control_paired)
print_summary("Meditators", med_paired)


# ══════════════════════════════════════════════════════════════════════════════
# STEP 5: STATISTICAL TESTS
# ══════════════════════════════════════════════════════════════════════════════

println("\n" * "="^60)
println("STATISTICAL TESTS")
println("="^60)

# --- Within-group: Self vs Nonself (paired, same subjects) ---
# Wilcoxon signed-rank test: are self and nonself ACW different within each group?
p_control_within = pvalue(SignedRankTest(control_paired.self_acw, control_paired.nonself_acw))
p_med_within = pvalue(SignedRankTest(med_paired.self_acw, med_paired.nonself_acw))

println("\nWithin-Group (Wilcoxon signed-rank, paired):")
println("  Controls (Self vs Nonself):   p = $(round(p_control_within, digits=6))")
println("  Meditators (Self vs Nonself): p = $(round(p_med_within, digits=6))")

# --- Between-group: Controls vs Meditators (independent samples) ---
# Mann-Whitney U test: do groups differ in self ROIs? In nonself ROIs?
p_self_between = pvalue(MannWhitneyUTest(control_paired.self_acw, med_paired.self_acw))
p_nonself_between = pvalue(MannWhitneyUTest(control_paired.nonself_acw, med_paired.nonself_acw))

println("\nBetween-Group (Mann-Whitney U, independent):")
println("  Self ROIs (C vs M):    p = $(round(p_self_between, digits=6))")
println("  Nonself ROIs (C vs M): p = $(round(p_nonself_between, digits=6))")


# ══════════════════════════════════════════════════════════════════════════════
# STEP 6: OVERALL MEDITATION EFFECT (Correct Analysis)
# ══════════════════════════════════════════════════════════════════════════════
#
# Average self and nonself within each subject first, then compare groups.
# This respects the paired structure (self & nonself from same subject).
#

control_paired.overall_acw = (control_paired.self_acw .+ control_paired.nonself_acw) ./ 2
med_paired.overall_acw = (med_paired.self_acw .+ med_paired.nonself_acw) ./ 2

println("\nOverall Meditation Effect (subject-level average of self + nonself):")
println("  Controls   (N=$(nrow(control_paired))): $(round(mean(control_paired.overall_acw), digits=2)) ± $(round(std(control_paired.overall_acw), digits=2))")
println("  Meditators (N=$(nrow(med_paired))): $(round(mean(med_paired.overall_acw), digits=2)) ± $(round(std(med_paired.overall_acw), digits=2))")

p_overall = pvalue(MannWhitneyUTest(control_paired.overall_acw, med_paired.overall_acw))
pooled_std = sqrt((std(control_paired.overall_acw)^2 + std(med_paired.overall_acw)^2) / 2)
cohens_d = (mean(control_paired.overall_acw) - mean(med_paired.overall_acw)) / pooled_std

println("  Mann-Whitney U: p = $(round(p_overall, digits=4))")
println("  Cohen's d:      d = $(round(cohens_d, digits=3))")
println("="^60)


# ══════════════════════════════════════════════════════════════════════════════
# STEP 7: DIFFERENCE SCORE ANALYSIS (Primary Hypothesis Test)
# ══════════════════════════════════════════════════════════════════════════════
#
# Approach: Calculate (Self - Nonself) for each subject, then compare 
# this difference between groups.
#
# Hypothesis: Controls show larger positive difference (more differentiation),
#             Meditators show smaller difference (less differentiation).
#

# Calculate difference scores
control_paired.diff_score = control_paired.self_acw .- control_paired.nonself_acw
med_paired.diff_score = med_paired.self_acw .- med_paired.nonself_acw

println("\n" * "="^60)
println("DIFFERENCE SCORE ANALYSIS (Self - Nonself)")
println("="^60)

# Summary statistics
println("\nDifference Scores:")
println("  Controls   (N=$(nrow(control_paired))): $(round(mean(control_paired.diff_score), digits=3)) ± $(round(std(control_paired.diff_score), digits=3))")
println("  Meditators (N=$(nrow(med_paired))): $(round(mean(med_paired.diff_score), digits=3)) ± $(round(std(med_paired.diff_score), digits=3))")

# Between-group test on difference scores
diff_test = MannWhitneyUTest(control_paired.diff_score, med_paired.diff_score)
p_diff = pvalue(diff_test)

# Effect size (Cohen's d)
pooled_std_diff = sqrt((std(control_paired.diff_score)^2 + std(med_paired.diff_score)^2) / 2)
cohens_d_diff = (mean(control_paired.diff_score) - mean(med_paired.diff_score)) / pooled_std_diff

println("\nBetween-Group Comparison (Mann-Whitney U):")
println("  p = $(round(p_diff, digits=6))")
println("  Cohen's d = $(round(cohens_d_diff, digits=3))")

# Interpretation helper
mean_diff_control = mean(control_paired.diff_score)
mean_diff_med = mean(med_paired.diff_score)
