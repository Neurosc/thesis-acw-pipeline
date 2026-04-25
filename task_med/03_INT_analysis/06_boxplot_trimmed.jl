using Plots, StatsPlots, HypothesisTests, Statistics, JLD2
Random.seed!(123)

ACW_TYPE = :auc  # ← switch here
MAX_ACW = 30.0   # ← trimming threshold

pltcolors = cgrad(:matter, 5, categorical=true)

# ===== TRIMMED EXTRACTION FUNCTIONS =====
function get_subject_acw_trimmed(filepath; acw_type=:tau, max_acw=40.0, use_median=false)
    data = load(filepath)
    scans = data["scans"]
    idx = get_acw_index(acw_type)

    if isempty(scans)
        return NaN
    end

    all_values = Float64[]
    for scan in scans
        vals = scan.acw_results[idx]
        trimmed = filter(v -> !isnan(v) && v <= max_acw, vals)
        append!(all_values, trimmed)
    end

    isempty(all_values) && return NaN
    return use_median ? median(all_values) : mean(all_values)
end

function get_subject_acw_bootstrap_trimmed(filepath, n_bootstrap=1000; acw_type=:tau, max_acw=40.0, use_median=false)
    data = load(filepath)
    scans = data["scans"]
    idx = get_acw_index(acw_type)

    if isempty(scans)
        return NaN
    end

    bootstrap_values = Float64[]
    for i in 1:n_bootstrap
        scan_acws = Float64[]
        for scan in scans
            vals = scan.acw_results[idx]
            trimmed = filter(v -> !isnan(v) && v <= max_acw, vals)
            isempty(trimmed) && continue
            sampled = sample(trimmed, min(37, length(trimmed)), replace=false)
            push!(scan_acws, use_median ? median(sampled) : mean(sampled))
        end
        isempty(scan_acws) && continue
        push!(bootstrap_values, use_median ? median(scan_acws) : mean(scan_acws))
    end

    isempty(bootstrap_values) && return NaN
    return use_median ? median(bootstrap_values) : mean(bootstrap_values)
end

# ===== EXTRACT WITH TRIMMING =====
println("Extracting trimmed $(ACW_TYPE) values (max=$(MAX_ACW)s)...")

# Self: simple trimmed average
get_self(f) = (subject=match(r"sub-\d+", basename(f)).match, 
               acw=get_subject_acw_trimmed(f, acw_type=ACW_TYPE, max_acw=MAX_ACW))

control_self_df = DataFrame([get_self(f) for f in control_self_files])
med_self_df = DataFrame([get_self(f) for f in med_self_files])

# Nonself: bootstrap trimmed
get_nonself(f) = (subject=match(r"sub-\d+", basename(f)).match,
                  acw=get_subject_acw_bootstrap_trimmed(f, acw_type=ACW_TYPE, max_acw=MAX_ACW))

control_nonself_df = DataFrame([get_nonself(f) for f in control_nonself_files])
med_nonself_df = DataFrame([get_nonself(f) for f in med_nonself_files])

# ===== MATCH PAIRS =====
control_paired_df = innerjoin(
    rename(control_self_df, :acw => :self_acw),
    rename(control_nonself_df, :acw => :nonself_acw),
    on = :subject)
control_paired_df = filter(row -> !isnan(row.self_acw) && !isnan(row.nonself_acw), control_paired_df)

med_paired_df = innerjoin(
    rename(med_self_df, :acw => :self_acw),
    rename(med_nonself_df, :acw => :nonself_acw),
    on = :subject)
med_paired_df = filter(row -> !isnan(row.self_acw) && !isnan(row.nonself_acw), med_paired_df)

println("Matched control pairs: ", nrow(control_paired_df))
println("Matched meditator pairs: ", nrow(med_paired_df))

# ===== SUMMARY =====
println("\n=== TRIMMED DATA ($(ACW_TYPE) ≤ $(MAX_ACW)s) ===")
println("Controls Self     (N=$(nrow(control_paired_df))): $(round(mean(control_paired_df.self_acw), digits=2)) ± $(round(std(control_paired_df.self_acw), digits=2))")
println("Controls Nonself  (N=$(nrow(control_paired_df))): $(round(mean(control_paired_df.nonself_acw), digits=2)) ± $(round(std(control_paired_df.nonself_acw), digits=2))")
println("Meditators Self   (N=$(nrow(med_paired_df))): $(round(mean(med_paired_df.self_acw), digits=2)) ± $(round(std(med_paired_df.self_acw), digits=2))")
println("Meditators Nonself(N=$(nrow(med_paired_df))): $(round(mean(med_paired_df.nonself_acw), digits=2)) ± $(round(std(med_paired_df.nonself_acw), digits=2))")

# ===== STATISTICAL TESTS =====
control_paired_test = SignedRankTest(control_paired_df.self_acw, control_paired_df.nonself_acw)
med_paired_test = SignedRankTest(med_paired_df.self_acw, med_paired_df.nonself_acw)
self_between = MannWhitneyUTest(control_paired_df.self_acw, med_paired_df.self_acw)
nonself_between = MannWhitneyUTest(control_paired_df.nonself_acw, med_paired_df.nonself_acw)

p_control = pvalue(control_paired_test)
p_med = pvalue(med_paired_test)
p_self = pvalue(self_between)
p_nonself = pvalue(nonself_between)

println("\n=== STATISTICAL TESTS ===")
println("\nWithin-Group (Wilcoxon signed-rank):")
println("  Controls (Self vs Nonself):   p = ", round(p_control, digits=6))
println("  Meditators (Self vs Nonself): p = ", round(p_med, digits=6))
println("\nBetween-Group (Mann-Whitney U):")
println("  Self ROIs (C vs M):           p = ", round(p_self, digits=6))
println("  Nonself ROIs (C vs M):        p = ", round(p_nonself, digits=6))

# ===== BOXPLOT =====
sig_label(p) = p < 0.001 ? "***" : p < 0.01 ? "**" : p < 0.05 ? "*" : "ns"

all_data = vcat(control_paired_df.self_acw, control_paired_df.nonself_acw,
                med_paired_df.self_acw, med_paired_df.nonself_acw)
all_labels = vcat(fill("Control\nSelf", nrow(control_paired_df)),
                  fill("Control\nNonself", nrow(control_paired_df)),
                  fill("Meditator\nSelf", nrow(med_paired_df)),
                  fill("Meditator\nNonself", nrow(med_paired_df)))

y_max = maximum(all_data)

p_box = boxplot(all_labels, all_data,
    ylabel="Intrinsic Timescale (seconds)",
    title="Intrinsic Neural Timescales ($(ACW_TYPE), trimmed ≤ $(MAX_ACW)s)",
    legend=false, fillalpha=0.7, color=pltcolors[3],
    linewidth=2, size=(900, 700), ylims=(0, y_max * 1.2))

dotplot!(all_labels, all_data, marker=(:circle, 4, 0.4), color=:black)

# Significance bars
plot!([1, 2], [y_max*1.02, y_max*1.02], color=:black, linewidth=1.5)
annotate!(1.5, y_max*1.05, text(sig_label(p_control), 10, :center))

plot!([3, 4], [y_max*1.02, y_max*1.02], color=:black, linewidth=1.5)
annotate!(3.5, y_max*1.05, text(sig_label(p_med), 10, :center))

plot!([1, 3], [y_max*1.09, y_max*1.09], color=:gray, linewidth=1.5)
annotate!(2, y_max*1.12, text(sig_label(p_self), 10, :center))

plot!([2, 4], [y_max*1.09, y_max*1.09], color=:gray, linewidth=1.5)
annotate!(3, y_max*1.12, text(sig_label(p_nonself), 10, :center))

display(p_box)
savefig("$(ACW_TYPE)_boxplot_trimmed_$(Int(MAX_ACW))s.png")