# ══════════════════════════════════════════════════════════════════════════════
# TRAIT ANALYSIS: Full Timeseries (1164 TRs), Surface Data
# ══════════════════════════════════════════════════════════════════════════════

using MAT, Statistics, DataFrames, HypothesisTests, Glob
import PlotlyJS as PJS
using IntrinsicTimescales

# ══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION
# ══════════════════════════════════════════════════════════════════════════════

BASE_PATH = "C:/Users/JLU-MBB/Desktop/Thesis/parcellated"
ATLAS_PATH = "C:/Users/JLU-MBB/Desktop/Thesis/atlases/myDataParcels.mat"
OUTPUT_PATH = "C:/Users/JLU-MBB/Desktop/Thesis/plots"

FS = 0.5
N_LAGS = 40

# ══════════════════════════════════════════════════════════════════════════════
# LOAD ATLAS
# ══════════════════════════════════════════════════════════════════════════════

atlas = matread(ATLAS_PATH)
parcels = atlas["myDataParcels"]

self_idx = [i for i in 1:360 if Int(parcels[i, 2][1]) == 2]
nonself_idx = [i for i in 1:360 if Int(parcels[i, 2][1]) == 1]
roi_names = [string(parcels[i, 1][1]) for i in 1:360]

println("Self ROIs: $(length(self_idx)), Nonself ROIs: $(length(nonself_idx))")

# ══════════════════════════════════════════════════════════════════════════════
# HELPER FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

function process_subject(filepath, self_idx, nonself_idx)
    data = matread(filepath)
    ts_matrix = data["parcellated"]
    
    tau_all = Float64[]
    for i in 1:360
        ts = ts_matrix[:, i]
        result = acw(ts', FS, dims=2, acwtypes=[:tau], n_lags=N_LAGS, skip_zero_lag=false)
        push!(tau_all, result.acw_results[1][1])
    end
    
    tau_self = median(filter(!isnan, tau_all[self_idx]))
    tau_nonself = median(filter(!isnan, tau_all[nonself_idx]))
    
    return tau_self, tau_nonself
end

sig_label(p) = p < 0.001 ? "***" : p < 0.01 ? "**" : p < 0.05 ? "*" : "ns"

function cohens_d(a, b)
    pooled = sqrt((std(a)^2 + std(b)^2) / 2)
    return (mean(a) - mean(b)) / pooled
end

# ══════════════════════════════════════════════════════════════════════════════
# PROCESS SUBJECTS
# ══════════════════════════════════════════════════════════════════════════════

control_files = glob("*/sub-*_concatenated_fsLR32K.parcellated.mat", joinpath(BASE_PATH, "control"))
meditator_files = glob("*/sub-*_concatenated_fsLR32K.parcellated.mat", joinpath(BASE_PATH, "meditator"))

println("\nProcessing $(length(control_files)) controls...")
ctrl_data = []
for (i, f) in enumerate(control_files)
    sub = match(r"sub-\d+", f).match
    tau_s, tau_ns = process_subject(f, self_idx, nonself_idx)
    push!(ctrl_data, (subject=sub, self_acw=tau_s, nonself_acw=tau_ns))
    println("  $i/$(length(control_files)) $sub: Self=$(round(tau_s, digits=2)), Nonself=$(round(tau_ns, digits=2))")
end

println("\nProcessing $(length(meditator_files)) meditators...")
med_data = []
for (i, f) in enumerate(meditator_files)
    sub = match(r"sub-\d+", f).match
    tau_s, tau_ns = process_subject(f, self_idx, nonself_idx)
    push!(med_data, (subject=sub, self_acw=tau_s, nonself_acw=tau_ns))
    println("  $i/$(length(meditator_files)) $sub: Self=$(round(tau_s, digits=2)), Nonself=$(round(tau_ns, digits=2))")
end

control_paired = DataFrame(ctrl_data)
med_paired = DataFrame(med_data)

# ══════════════════════════════════════════════════════════════════════════════
# OUTLIER CHECK
# ══════════════════════════════════════════════════════════════════════════════

println("\n" * "="^60)
println("OUTLIER CHECK (τ > 60s)")
println("="^60)

ctrl_outliers = filter(row -> row.self_acw > 60 || row.nonself_acw > 60, control_paired)
med_outliers = filter(row -> row.self_acw > 60 || row.nonself_acw > 60, med_paired)

println("Control outliers: $(nrow(ctrl_outliers))")
println("Meditator outliers: $(nrow(med_outliers))")
for row in eachrow(med_outliers)
    println("  $(row.subject): Self=$(round(row.self_acw, digits=1)), Nonself=$(round(row.nonself_acw, digits=1))")
end

control_trimmed = filter(row -> row.self_acw <= 60 && row.nonself_acw <= 60, control_paired)
med_trimmed = filter(row -> row.self_acw <= 60 && row.nonself_acw <= 60, med_paired)

println("\nAfter trimming: Controls $(nrow(control_paired))→$(nrow(control_trimmed)), Meditators $(nrow(med_paired))→$(nrow(med_trimmed))")

# ══════════════════════════════════════════════════════════════════════════════
# STATISTICAL ANALYSIS
# ══════════════════════════════════════════════════════════════════════════════

function run_analysis(ctrl_df, med_df, label)
    println("\n" * "="^60)
    println("ANALYSIS: $label")
    println("="^60)
    
    println("\nDESCRIPTIVE:")
    println("  Ctrl Self:    $(round(mean(ctrl_df.self_acw), digits=2)) ± $(round(std(ctrl_df.self_acw), digits=2)) (N=$(nrow(ctrl_df)))")
    println("  Ctrl Nonself: $(round(mean(ctrl_df.nonself_acw), digits=2)) ± $(round(std(ctrl_df.nonself_acw), digits=2))")
    println("  Med Self:     $(round(mean(med_df.self_acw), digits=2)) ± $(round(std(med_df.self_acw), digits=2)) (N=$(nrow(med_df)))")
    println("  Med Nonself:  $(round(mean(med_df.nonself_acw), digits=2)) ± $(round(std(med_df.nonself_acw), digits=2))")
    
    p_ctrl_within = pvalue(SignedRankTest(ctrl_df.self_acw, ctrl_df.nonself_acw))
    p_med_within = pvalue(SignedRankTest(med_df.self_acw, med_df.nonself_acw))
    
    println("\nWITHIN-GROUP (Wilcoxon):")
    println("  Controls:   p = $(round(p_ctrl_within, digits=4))")
    println("  Meditators: p = $(round(p_med_within, digits=4))")
    
    ctrl_overall = (ctrl_df.self_acw .+ ctrl_df.nonself_acw) ./ 2
    med_overall = (med_df.self_acw .+ med_df.nonself_acw) ./ 2
    p_overall = pvalue(MannWhitneyUTest(ctrl_overall, med_overall))
    d_overall = cohens_d(ctrl_overall, med_overall)
    
    println("\nBETWEEN-GROUP (Mann-Whitney):")
    println("  Overall: p = $(round(p_overall, digits=4)), d = $(round(d_overall, digits=3))")
    
    ctrl_diff = ctrl_df.self_acw .- ctrl_df.nonself_acw
    med_diff = med_df.self_acw .- med_df.nonself_acw
    p_diff = pvalue(MannWhitneyUTest(ctrl_diff, med_diff))
    d_diff = cohens_d(ctrl_diff, med_diff)
    
    println("\nDIFFERENCE SCORE:")
    println("  Ctrl: $(round(mean(ctrl_diff), digits=3)) ± $(round(std(ctrl_diff), digits=3))")
    println("  Med:  $(round(mean(med_diff), digits=3)) ± $(round(std(med_diff), digits=3))")
    println("  p = $(round(p_diff, digits=4)), d = $(round(d_diff, digits=3))")
    
    return (p_ctrl_within=p_ctrl_within, p_med_within=p_med_within, p_overall=p_overall, d_overall=d_overall)
end

results_full = run_analysis(control_paired, med_paired, "FULL SAMPLE")
results_trimmed = run_analysis(control_trimmed, med_trimmed, "TRIMMED (τ ≤ 60s)")

# ══════════════════════════════════════════════════════════════════════════════
# PLOT FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

function plot_4group(ctrl_df, med_df, p_ctrl, p_med, filename)
    y_max = maximum(vcat(ctrl_df.self_acw, ctrl_df.nonself_acw, med_df.self_acw, med_df.nonself_acw))
    bar_h = y_max * 1.08
    tick = y_max * 0.02
    
    traces = [
        PJS.violin(y=ctrl_df.self_acw, name="Ctrl-Self", box_visible=true, points="all", pointpos=0,
            fillcolor="rgba(51,34,136,0.4)", line_color="#332288", marker=PJS.attr(color="rgba(51,34,136,0.6)", size=6),
            box=PJS.attr(fillcolor="rgba(255,255,255,0)", line=PJS.attr(color="black", width=2))),
        PJS.violin(y=ctrl_df.nonself_acw, name="Ctrl-Nonself", box_visible=true, points="all", pointpos=0,
            fillcolor="rgba(17,119,51,0.4)", line_color="#117733", marker=PJS.attr(color="rgba(17,119,51,0.6)", size=6),
            box=PJS.attr(fillcolor="rgba(255,255,255,0)", line=PJS.attr(color="black", width=2))),
        PJS.violin(y=med_df.self_acw, name="Med-Self", box_visible=true, points="all", pointpos=0,
            fillcolor="rgba(170,153,221,0.5)", line_color="#AA99DD", marker=PJS.attr(color="rgba(170,153,221,0.8)", size=6),
            box=PJS.attr(fillcolor="rgba(255,255,255,0)", line=PJS.attr(color="black", width=2))),
        PJS.violin(y=med_df.nonself_acw, name="Med-Nonself", box_visible=true, points="all", pointpos=0,
            fillcolor="rgba(102,204,170,0.5)", line_color="#66CCAA", marker=PJS.attr(color="rgba(102,204,170,0.8)", size=6),
            box=PJS.attr(fillcolor="rgba(255,255,255,0)", line=PJS.attr(color="black", width=2)))
    ]
    
    layout = PJS.Layout(
        font=PJS.attr(family="Times New Roman", size=20),
        yaxis=PJS.attr(title="τ (seconds)", range=[0, y_max*1.2]),
        shapes=[
            PJS.attr(type="line", x0="Ctrl-Self", x1="Ctrl-Nonself", y0=bar_h, y1=bar_h, xref="x", yref="y", line=PJS.attr(color="black", width=1.5)),
            PJS.attr(type="line", x0="Ctrl-Self", x1="Ctrl-Self", y0=bar_h, y1=bar_h-tick, xref="x", yref="y", line=PJS.attr(color="black", width=1.5)),
            PJS.attr(type="line", x0="Ctrl-Nonself", x1="Ctrl-Nonself", y0=bar_h, y1=bar_h-tick, xref="x", yref="y", line=PJS.attr(color="black", width=1.5)),
            PJS.attr(type="line", x0="Med-Self", x1="Med-Nonself", y0=bar_h, y1=bar_h, xref="x", yref="y", line=PJS.attr(color="black", width=1.5)),
            PJS.attr(type="line", x0="Med-Self", x1="Med-Self", y0=bar_h, y1=bar_h-tick, xref="x", yref="y", line=PJS.attr(color="black", width=1.5)),
            PJS.attr(type="line", x0="Med-Nonself", x1="Med-Nonself", y0=bar_h, y1=bar_h-tick, xref="x", yref="y", line=PJS.attr(color="black", width=1.5))
        ],
        annotations=[
            PJS.attr(x=0.5, y=bar_h+y_max*0.04, text=sig_label(p_ctrl), showarrow=false, font=PJS.attr(size=20), xref="x", yref="y"),
            PJS.attr(x=2.5, y=bar_h+y_max*0.04, text=sig_label(p_med), showarrow=false, font=PJS.attr(size=20), xref="x", yref="y")
        ]
    )
    
    p = PJS.plot(traces, layout)
    PJS.savefig(p, filename, width=1200, height=800, scale=2)
    display(p)
end

function plot_overall(ctrl_df, med_df, filename)
    ctrl_all = (ctrl_df.self_acw .+ ctrl_df.nonself_acw) ./ 2
    med_all = (med_df.self_acw .+ med_df.nonself_acw) ./ 2
    p_val = pvalue(MannWhitneyUTest(ctrl_all, med_all))
    
    y_max = maximum(vcat(ctrl_all, med_all))
    bar_h = y_max * 1.05
    tick = y_max * 0.02
    
    traces = [
        PJS.violin(y=ctrl_all, name="Controls", box_visible=true, points="all", pointpos=0,
            fillcolor="rgba(51,34,136,0.4)", line_color="#332288", marker=PJS.attr(color="rgba(51,34,136,0.6)", size=8),
            box=PJS.attr(fillcolor="rgba(255,255,255,0)", line=PJS.attr(color="black", width=2))),
        PJS.violin(y=med_all, name="Meditators", box_visible=true, points="all", pointpos=0,
            fillcolor="rgba(170,153,221,0.5)", line_color="#AA99DD", marker=PJS.attr(color="rgba(170,153,221,0.8)", size=8),
            box=PJS.attr(fillcolor="rgba(255,255,255,0)", line=PJS.attr(color="black", width=2)))
    ]
    
    layout = PJS.Layout(
        font=PJS.attr(family="Times New Roman", size=20),
        yaxis=PJS.attr(title="τ (seconds)", range=[0, y_max*1.2]),
        shapes=[
            PJS.attr(type="line", x0="Controls", x1="Meditators", y0=bar_h, y1=bar_h, xref="x", yref="y", line=PJS.attr(color="black", width=1.5)),
            PJS.attr(type="line", x0="Controls", x1="Controls", y0=bar_h, y1=bar_h-tick, xref="x", yref="y", line=PJS.attr(color="black", width=1.5)),
            PJS.attr(type="line", x0="Meditators", x1="Meditators", y0=bar_h, y1=bar_h-tick, xref="x", yref="y", line=PJS.attr(color="black", width=1.5))
        ],
        annotations=[PJS.attr(x=0.5, y=bar_h+y_max*0.03, text=sig_label(p_val), showarrow=false, font=PJS.attr(size=22), xref="x", yref="y")]
    )
    
    p = PJS.plot(traces, layout)
    PJS.savefig(p, filename, width=1000, height=700, scale=2)
    display(p)
end

function plot_paired(ctrl_df, med_df, p_ctrl, p_med, filename)
    y_max = maximum(vcat(ctrl_df.self_acw, ctrl_df.nonself_acw, med_df.self_acw, med_df.nonself_acw))
    bar_h = y_max * 1.05
    tick = y_max * 0.02
    
    traces = []
    
    # Boxes
    push!(traces, PJS.box(y=ctrl_df.self_acw, x=fill("Self", nrow(ctrl_df)), name="Self", legendgroup="self",
        marker_color="#CC6677", fillcolor="rgba(204,102,119,0.4)", boxpoints=false, xaxis="x1"))
    push!(traces, PJS.box(y=ctrl_df.nonself_acw, x=fill("Nonself", nrow(ctrl_df)), name="Nonself", legendgroup="nonself",
        marker_color="#88CCEE", fillcolor="rgba(136,204,238,0.4)", boxpoints=false, xaxis="x1"))
    push!(traces, PJS.box(y=med_df.self_acw, x=fill("Self", nrow(med_df)), name="Self", legendgroup="self", showlegend=false,
        marker_color="#CC6677", fillcolor="rgba(204,102,119,0.4)", boxpoints=false, xaxis="x2"))
    push!(traces, PJS.box(y=med_df.nonself_acw, x=fill("Nonself", nrow(med_df)), name="Nonself", legendgroup="nonself", showlegend=false,
        marker_color="#88CCEE", fillcolor="rgba(136,204,238,0.4)", boxpoints=false, xaxis="x2"))
    
    # Paired lines - Controls
    for row in eachrow(ctrl_df)
        push!(traces, PJS.scatter(x=["Self","Nonself"], y=[row.self_acw, row.nonself_acw], mode="lines",
            line=PJS.attr(color="rgba(150,150,150,0.5)", width=1), showlegend=false, xaxis="x1"))
    end
    
    # Paired lines - Meditators
    for row in eachrow(med_df)
        push!(traces, PJS.scatter(x=["Self","Nonself"], y=[row.self_acw, row.nonself_acw], mode="lines",
            line=PJS.attr(color="rgba(150,150,150,0.5)", width=1), showlegend=false, xaxis="x2"))
    end
    
    # Scatter points
    push!(traces, PJS.scatter(x=fill("Self", nrow(ctrl_df)), y=ctrl_df.self_acw, mode="markers", showlegend=false,
        marker=PJS.attr(color="rgba(204,102,119,0.8)", size=8), xaxis="x1"))
    push!(traces, PJS.scatter(x=fill("Nonself", nrow(ctrl_df)), y=ctrl_df.nonself_acw, mode="markers", showlegend=false,
        marker=PJS.attr(color="rgba(136,204,238,0.8)", size=8), xaxis="x1"))
    push!(traces, PJS.scatter(x=fill("Self", nrow(med_df)), y=med_df.self_acw, mode="markers", showlegend=false,
        marker=PJS.attr(color="rgba(204,102,119,0.8)", size=8), xaxis="x2"))
    push!(traces, PJS.scatter(x=fill("Nonself", nrow(med_df)), y=med_df.nonself_acw, mode="markers", showlegend=false,
        marker=PJS.attr(color="rgba(136,204,238,0.8)", size=8), xaxis="x2"))
    
    layout = PJS.Layout(
        font=PJS.attr(family="Times New Roman", size=18),
        plot_bgcolor="white",
        yaxis=PJS.attr(title="τ (seconds)", range=[0, y_max*1.2], gridcolor="lightgray"),
        xaxis=PJS.attr(domain=[0, 0.45], title="Controls", categoryorder="array", categoryarray=["Self","Nonself"]),
        xaxis2=PJS.attr(domain=[0.55, 1], title="Meditators", categoryorder="array", categoryarray=["Self","Nonself"]),
        legend=PJS.attr(x=0.85, y=0.95),
        shapes=[
            PJS.attr(type="line", x0="Self", x1="Nonself", y0=bar_h, y1=bar_h, xref="x1", yref="y", line=PJS.attr(color="black", width=1.5)),
            PJS.attr(type="line", x0="Self", x1="Self", y0=bar_h, y1=bar_h-tick, xref="x1", yref="y", line=PJS.attr(color="black", width=1.5)),
            PJS.attr(type="line", x0="Nonself", x1="Nonself", y0=bar_h, y1=bar_h-tick, xref="x1", yref="y", line=PJS.attr(color="black", width=1.5)),
            PJS.attr(type="line", x0="Self", x1="Nonself", y0=bar_h, y1=bar_h, xref="x2", yref="y", line=PJS.attr(color="black", width=1.5)),
            PJS.attr(type="line", x0="Self", x1="Self", y0=bar_h, y1=bar_h-tick, xref="x2", yref="y", line=PJS.attr(color="black", width=1.5)),
            PJS.attr(type="line", x0="Nonself", x1="Nonself", y0=bar_h, y1=bar_h-tick, xref="x2", yref="y", line=PJS.attr(color="black", width=1.5))
        ],
        annotations=[
            PJS.attr(x=0.5, y=bar_h+y_max*0.03, text=sig_label(p_ctrl), showarrow=false, font=PJS.attr(size=20), xref="x1", yref="y"),
            PJS.attr(x=0.5, y=bar_h+y_max*0.03, text=sig_label(p_med), showarrow=false, font=PJS.attr(size=20), xref="x2", yref="y")
        ]
    )
    
    p = PJS.plot(traces, layout)
    PJS.savefig(p, filename, width=1000, height=600, scale=2)
    display(p)
end

function plot_acf(subject_file, filename)
    data = matread(subject_file)
    ts_matrix = data["parcellated"]
    
    selected = [(self_idx[1], "Self"), (self_idx[10], "Self"), (nonself_idx[1], "Nonself"), (nonself_idx[50], "Nonself")]
    colors = ["#332288", "#882255", "#117733", "#44AA77"]
    
    traces = []
    for (i, (roi_i, roi_type)) in enumerate(selected)
        ts = ts_matrix[:, roi_i]
        n = length(ts)
        μ, σ² = mean(ts), var(ts)
        acf = [sum((ts[1:n-k] .- μ) .* (ts[k+1:n] .- μ)) / ((n-k) * σ²) for k in 0:N_LAGS]
        lags = collect(0:N_LAGS) ./ FS
        
        result = acw(ts', FS, dims=2, acwtypes=[:tau], n_lags=N_LAGS, skip_zero_lag=false)
        τ = result.acw_results[1][1]
        
        push!(traces, PJS.scatter(x=lags, y=acf, mode="markers+lines",
            name="$(roi_names[roi_i]) ($roi_type, τ=$(round(τ,digits=1))s)",
            marker=PJS.attr(color=colors[i], size=5), line=PJS.attr(color=colors[i], width=2)))
        
        fitted = exp.(-lags ./ τ)
        push!(traces, PJS.scatter(x=lags, y=fitted, mode="lines", showlegend=false,
            line=PJS.attr(color=colors[i], width=2, dash="dash")))
    end
    
    layout = PJS.Layout(
        title="Autocorrelation Function - Single Subject",
        font=PJS.attr(family="Times New Roman", size=14),
        xaxis=PJS.attr(title="Lag (seconds)"),
        yaxis=PJS.attr(title="ACF", range=[-0.2, 1.1]),
        legend=PJS.attr(x=0.55, y=0.95),
        shapes=[PJS.attr(type="line", x0=0, x1=N_LAGS/FS, y0=0, y1=0, line=PJS.attr(color="black", width=1, dash="dot"))]
    )
    
    p = PJS.plot(traces, layout)
    PJS.savefig(p, filename, width=1000, height=600, scale=2)
    display(p)
end

# ══════════════════════════════════════════════════════════════════════════════
# GENERATE PLOTS
# ══════════════════════════════════════════════════════════════════════════════

println("\n" * "="^60)
println("GENERATING PLOTS")
println("="^60)

# Full sample
plot_4group(control_paired, med_paired, results_full.p_ctrl_within, results_full.p_med_within,
    joinpath(OUTPUT_PATH, "trait_4group_full.png"))
plot_overall(control_paired, med_paired, joinpath(OUTPUT_PATH, "trait_overall_full.png"))
plot_paired(control_paired, med_paired, results_full.p_ctrl_within, results_full.p_med_within,
    joinpath(OUTPUT_PATH, "trait_paired_full.png"))

# Trimmed sample
plot_4group(control_trimmed, med_trimmed, results_trimmed.p_ctrl_within, results_trimmed.p_med_within,
    joinpath(OUTPUT_PATH, "trait_4group_trimmed.png"))
plot_overall(control_trimmed, med_trimmed, joinpath(OUTPUT_PATH, "trait_overall_trimmed.png"))
plot_paired(control_trimmed, med_trimmed, results_trimmed.p_ctrl_within, results_trimmed.p_med_within,
    joinpath(OUTPUT_PATH, "trait_paired_trimmed.png"))

# ACF plot
plot_acf(joinpath(BASE_PATH, "control", "sub-048", "sub-048_concatenated_fsLR32K.parcellated.mat"),
    joinpath(OUTPUT_PATH, "single_subject_acf.png"))

println("\nDone! Plots saved to: $OUTPUT_PATH")
