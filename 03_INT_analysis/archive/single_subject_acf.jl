# ACF Visualization: Self vs Nonself ROIs for a Single Subject
# Shows example autocorrelation functions to illustrate intrinsic timescales
#
# Prerequisites: JLD2 files with ACWResults containing .acf and .lags fields

using Plots, JLD2, Random

# ===== CONFIGURATION =====
SUBJECT_ID = "sub-095"
SCAN_INDEX = 6  # 1=ca1, 2=ca2, 3=conc1, 4=conc2, 5=metta1, 6=metta2
SCAN_NAMES = ["ca1", "ca2", "conc1", "conc2", "metta1", "metta2"]
N_ROIS = 5  # number of ROIs to plot per group

# Paths
CONTROL_PATH = "C:/Users/JLU-MBB/Desktop/Thesis/results/ACW_results/controls"
MEDITATOR_PATH = "C:/Users/JLU-MBB/Desktop/Thesis/results/ACW_results/meditators"

# Colors
SELF_COLOR = "#332288"
NONSELF_COLOR = "#117733"

Random.seed!(42)
Plots.default(fontfamily="Times New Roman")

# ===== LOAD DATA =====
function find_subject_files(subject_id, paths)
    for path in paths
        sf = joinpath(path, "timeseries_extracted_self_$(subject_id).jld2")
        nf = joinpath(path, "timeseries_extracted_nonself_$(subject_id).jld2")
        if isfile(sf) && isfile(nf)
            return sf, nf
        end
    end
    return nothing, nothing
end

self_file, nonself_file = find_subject_files(SUBJECT_ID, [CONTROL_PATH, MEDITATOR_PATH])

if isnothing(self_file)
    error("Could not find files for $(SUBJECT_ID)")
end

println("Loading data for $(SUBJECT_ID)...")
self_data = load(self_file)["scans"][SCAN_INDEX]
nonself_data = load(nonself_file)["scans"][SCAN_INDEX]

lags = collect(self_data.lags)
n_self_rois = size(self_data.acf, 1)
n_nonself_rois = size(nonself_data.acf, 1)

println("  Self ROIs: $(n_self_rois)")
println("  Nonself ROIs: $(n_nonself_rois)")
println("  Scan: $(SCAN_NAMES[SCAN_INDEX])")

# ===== SELECT RANDOM ROIs =====
self_roi_indices = sample(1:n_self_rois, min(N_ROIS, n_self_rois), replace=false)
nonself_roi_indices = sample(1:n_nonself_rois, min(N_ROIS, n_nonself_rois), replace=false)

# ===== PLOT =====
p = Plots.plot(
    title = "ACF — $(SUBJECT_ID) $(SCAN_NAMES[SCAN_INDEX]): Self vs Nonself ROIs",
    xlabel = "Lag (seconds)",
    ylabel = "Autocorrelation",
    ylims = (-0.4, 1.05),
    legend = :topright,
    size = (900, 600),
    background_color = :white
)

# Self ROIs
for (i, roi) in enumerate(self_roi_indices)
    acf_values = self_data.acf[roi, :]
    Plots.plot!(p, lags, acf_values,
        label = i == 1 ? "Self ROIs" : false,
        linewidth = 2,
        color = SELF_COLOR
    )
end

# Nonself ROIs
for (i, roi) in enumerate(nonself_roi_indices)
    acf_values = nonself_data.acf[roi, :]
    Plots.plot!(p, lags, acf_values,
        label = i == 1 ? "Nonself ROIs" : false,
        linewidth = 2,
        color = NONSELF_COLOR
    )
end

# Zero line
Plots.hline!(p, [0], color = :black, linewidth = 1, linestyle = :solid, label = false)

display(p)

# Save
output_path = "C:/Users/JLU-MBB/Desktop/Thesis/plots/acf_$(SUBJECT_ID)_$(SCAN_NAMES[SCAN_INDEX]).png"
Plots.savefig(p, output_path)
println("\nSaved: $(output_path)")