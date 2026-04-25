# Tau Distribution Analysis: Justification for Using Median
# 
# Purpose: Show that tau values are right-skewed, causing mean to be pulled
#          by extreme values. This justifies using median as central tendency.
#
# Prerequisites: Run 01_functions.jl first (defines get_all_acw_values, file lists)
#
# Output: Two stacked histograms (self/nonself) with mean/median lines

using Plots, Statistics, StatsBase, JLD2

# ===== CONFIGURATION =====
ACW_TYPE = :tau

# Colors (fill in your preferred colors)
SELF_HIST_COLOR = "#332288"
NONSELF_HIST_COLOR = "#882255"
MEAN_COLOR = "#88ccee"
MEDIAN_COLOR = "#ddcc77"

# Plot settings
Plots.default(fontfamily="Times New Roman")

# ===== COLLECT TAU VALUES =====
println("Collecting $(ACW_TYPE) values...")

all_self_tau = Float64[]
for file in vcat(control_self_files, med_self_files)
    append!(all_self_tau, get_all_acw_values(file, acw_type=ACW_TYPE))
end

all_nonself_tau = Float64[]
for file in vcat(control_nonself_files, med_nonself_files)
    append!(all_nonself_tau, get_all_acw_values(file, acw_type=ACW_TYPE))
end

# ===== SUMMARY STATISTICS =====
self_mean, self_median = mean(all_self_tau), median(all_self_tau)
nonself_mean, nonself_median = mean(all_nonself_tau), median(all_nonself_tau)
self_gap = self_mean - self_median
nonself_gap = nonself_mean - nonself_median

println("\n=== SELF ROIs (N = $(length(all_self_tau))) ===")
println("  Mean:   $(round(self_mean, digits=2)) s")
println("  Median: $(round(self_median, digits=2)) s")
println("  Δ:      $(round(self_gap, digits=2)) s")

println("\n=== NONSELF ROIs (N = $(length(all_nonself_tau))) ===")
println("  Mean:   $(round(nonself_mean, digits=2)) s")
println("  Median: $(round(nonself_median, digits=2)) s")
println("  Δ:      $(round(nonself_gap, digits=2)) s")

# ===== VISUALIZATION =====
max_tau = max(maximum(all_self_tau), maximum(all_nonself_tau))
edges = 0:2.5:max_tau

# Self histogram
hist_self = fit(Histogram, all_self_tau, edges)
pct_self = (hist_self.weights ./ length(all_self_tau)) .* 100

# Nonself histogram  
hist_nonself = fit(Histogram, all_nonself_tau, edges)
pct_nonself = (hist_nonself.weights ./ length(all_nonself_tau)) .* 100

max_pct = max(maximum(pct_self), maximum(pct_nonself))

# Top plot: Self ROIs
p1 = Plots.bar(
    collect(hist_self.edges[1][1:end-1]),
    pct_self,
    bar_width=2.5,
    alpha=0.7,
    color=SELF_HIST_COLOR,
    label="",
    ylabel="Percentage (%)",
    title="Self ROIs (N = $(length(all_self_tau)))",
    xlims=(0, max_tau),
    ylims=(0, max_pct * 1.15),
    legend=:topright,
    legendfontsize=10
)
Plots.vline!(p1, [self_median], linewidth=2.5, color=MEDIAN_COLOR, linestyle=:solid, label="Median")
Plots.vline!(p1, [self_mean], linewidth=2.5, color=MEAN_COLOR, linestyle=:dash, label="Mean")

# Bottom plot: Nonself ROIs
p2 = Plots.bar(
    collect(hist_nonself.edges[1][1:end-1]),
    pct_nonself,
    bar_width=2.5,
    alpha=0.7,
    color=NONSELF_HIST_COLOR,
    label="",
    xlabel="τ (seconds)",
    ylabel="Percentage (%)",
    title="Nonself ROIs (N = $(length(all_nonself_tau)))",
    xlims=(0, max_tau),
    ylims=(0, max_pct * 1.15),
    legend=false
)

Plots.vline!(p2, [nonself_median], linewidth=2.5, color=MEDIAN_COLOR, linestyle=:solid, label="")
Plots.vline!(p2, [nonself_mean], linewidth=2.5, color=MEAN_COLOR, linestyle=:dash, label="")


# Combine
p_combined = Plots.plot(p1, p2, layout=(2, 1), size=(800, 700))


display(p_combined)
Plots.savefig("tau_distribution_median_justification.png")
println("\nSaved: tau_distribution_median_justification.png")