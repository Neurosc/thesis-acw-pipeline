using PlotlyJS, CSV, DataFrames
control_all = (control_paired_df.self_acw .+ control_paired_df.nonself_acw) ./ 2
meditator_all = (med_paired_df.self_acw .+ med_paired_df.nonself_acw) ./ 2
# Controls (dark purple)
trace_ctrl = PlotlyJS.violin(
    y = control_all,
    name = "Controls",
    box_visible = true,
    points = "all",
    pointpos = 0,
    fillcolor = "rgba(51, 34, 136, 0.4)",
    line_color = "#332288",
    marker = attr(color="rgba(51, 34, 136, 0.6)", size=8),
    box = attr(
        fillcolor = "rgba(255,255,255,0)",
        line = attr(color="black", width=2)
    )
)

# Meditators (light lavender - same family, lighter shade)
trace_med = PlotlyJS.violin(
    y = meditator_all,
    name = "Meditators",
    box_visible = true,
    points = "all",
    pointpos = 0,
    fillcolor = "rgba(170, 153, 221, 0.5)",
    line_color = "#AA99DD",
    marker = attr(color="rgba(170, 153, 221, 0.8)", size=8),
    box = attr(
        fillcolor = "rgba(255,255,255,0)",
        line = attr(color="black", width=2)
    )
)

# Significance
sig_label(p) = p < 0.001 ? "***" : p < 0.01 ? "**" : p < 0.05 ? "*" : "ns"

y_max = maximum(vcat(control_all, meditator_all))
p_overall = pvalue(MannWhitneyUTest(control_all, meditator_all))

bar_height = y_max * 1.05

layout = PlotlyJS.Layout(
    font = attr(family="Times New Roman", size=25),
    yaxis = attr(title="Intrinsic Timescale (seconds)", range=[0, y_max * 1.2]),
    shapes = [
        # Horizontal bar
        attr(
            type = "line",
            x0 = "Controls", x1 = "Meditators",
            y0 = bar_height, y1 = bar_height,
            xref = "x", yref = "y",
            line = attr(color="black", width=1.5)
        ),
        # Left tick
        attr(
            type = "line",
            x0 = "Controls", x1 = "Controls",
            y0 = bar_height, y1 = bar_height - 0.15,
            xref = "x", yref = "y",
            line = attr(color="black", width=1.5)
        ),
        # Right tick
        attr(
            type = "line",
            x0 = "Meditators", x1 = "Meditators",
            y0 = bar_height, y1 = bar_height - 0.15,
            xref = "x", yref = "y",
            line = attr(color="black", width=1.5)
        )
    ],
    annotations = [
        attr(
            x = 0.5,
            y = bar_height + 0.25,
            text = sig_label(p_overall),
            showarrow = false,
            font = attr(size=25),
            xref = "x", yref = "y"
        )
    ]
)

# Correct order: Controls first, Meditators second
p = PlotlyJS.plot([trace_ctrl, trace_med], layout)

display(p)
PlotlyJS.savefig(p, "C:/Users/JLU-MBB/Desktop/Thesis/plots/group_timescales_violin.png", width=1200, height=800, scale=2)

