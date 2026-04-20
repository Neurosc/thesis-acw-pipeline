## 03_boxplot_statistics.jl
# Visualizes intrinsic timescale results as violin plots
# Order: Control-Self, Control-Nonself, Meditator-Self, Meditator-Nonself

using PlotlyJS, CSV, DataFrames

control_paired_df = control_paired
med_paired_df = med_paired

p_control_paired = pvalue(SignedRankTest(control_paired_df.self_acw, control_paired_df.nonself_acw))
p_med_paired = pvalue(SignedRankTest(med_paired_df.self_acw, med_paired_df.nonself_acw))

# === COLOR SCHEME ===
# Self = purple family, Nonself = green family
# Controls = darker shade, Meditators = lighter shade

# Control-Self (dark purple)
trace_cs = PlotlyJS.violin(
    y = control_paired_df.self_acw,
    name = "Control-Self",
    box_visible = true,
    points = "all",
    pointpos = 0,
    fillcolor = "rgba(51, 34, 136, 0.4)",
    line_color = "#332288",
    marker = attr(color="rgba(51, 34, 136, 0.6)", size=6),
    box = attr(
        fillcolor = "rgba(255,255,255,0)",
        line = attr(color="black", width=2)
    )
)

# Control-Nonself (dark green)
trace_cn = PlotlyJS.violin(
    y = control_paired_df.nonself_acw,
    name = "Control-Nonself",
    box_visible = true,
    points = "all",
    pointpos = 0,
    fillcolor = "rgba(17, 119, 51, 0.4)",
    line_color = "#117733",
    marker = attr(color="rgba(17, 119, 51, 0.6)", size=6),
    box = attr(
        fillcolor = "rgba(255,255,255,0)",
        line = attr(color="black", width=2)
    )
)

# Meditator-Self (light lavender - more contrast from dark purple)
trace_ms = PlotlyJS.violin(
    y = med_paired_df.self_acw,
    name = "Meditator-Self",
    box_visible = true,
    points = "all",
    pointpos = 0,
    fillcolor = "rgba(170, 153, 221, 0.5)",
    line_color = "#AA99DD",
    marker = attr(color="rgba(170, 153, 221, 0.8)", size=6),
    box = attr(
        fillcolor = "rgba(255,255,255,0)",
        line = attr(color="black", width=2)
    )
)

# Meditator-Nonself (light mint - more contrast from dark green)
trace_mn = PlotlyJS.violin(
    y = med_paired_df.nonself_acw,
    name = "Meditator-Nonself",
    box_visible = true,
    points = "all",
    pointpos = 0,
    fillcolor = "rgba(102, 204, 170, 0.5)",
    line_color = "#66CCAA",
    marker = attr(color="rgba(102, 204, 170, 0.8)", size=6),
    box = attr(
        fillcolor = "rgba(255,255,255,0)",
        line = attr(color="black", width=2)
    )
)

# === SIGNIFICANCE LABELS ===
sig_label(p) = p < 0.001 ? "***" : p < 0.01 ? "**" : p < 0.05 ? "*" : "ns"

y_max = maximum(vcat(control_paired_df.self_acw, control_paired_df.nonself_acw,
                     med_paired_df.self_acw, med_paired_df.nonself_acw))

bar_height = y_max * 1.08

# === LAYOUT WITH SHAPES FOR SIGNIFICANCE BARS ===
layout = PlotlyJS.Layout(
    font = attr(family="Times New Roman", size=25),
    yaxis = attr(
        title="Intrinsic Timescale (seconds)", 
        rangemode="nonnegative",
        range=[0, y_max * 1.2]  # Give room for significance bars
    ),
    # Significance bars as shapes (more reliable than scatter)
    shapes = [
        # Bar connecting Control-Self to Control-Nonself
        attr(
            type = "line",
            x0 = "Control-Self", x1 = "Control-Nonself",
            y0 = bar_height, y1 = bar_height,
            xref = "x", yref = "y",
            line = attr(color="black", width=1.5)
        ),
        # Left tick of control bar
        attr(
            type = "line",
            x0 = "Control-Self", x1 = "Control-Self",
            y0 = bar_height, y1 = bar_height - 0.15,
            xref = "x", yref = "y",
            line = attr(color="black", width=1.5)
        ),
        # Right tick of control bar
        attr(
            type = "line",
            x0 = "Control-Nonself", x1 = "Control-Nonself",
            y0 = bar_height, y1 = bar_height - 0.15,
            xref = "x", yref = "y",
            line = attr(color="black", width=1.5)
        ),
        # Bar connecting Meditator-Self to Meditator-Nonself
        attr(
            type = "line",
            x0 = "Meditator-Self", x1 = "Meditator-Nonself",
            y0 = bar_height, y1 = bar_height,
            xref = "x", yref = "y",
            line = attr(color="black", width=1.5)
        ),
        # Left tick of meditator bar
        attr(
            type = "line",
            x0 = "Meditator-Self", x1 = "Meditator-Self",
            y0 = bar_height, y1 = bar_height - 0.15,
            xref = "x", yref = "y",
            line = attr(color="black", width=1.5)
        ),
        # Right tick of meditator bar
        attr(
            type = "line",
            x0 = "Meditator-Nonself", x1 = "Meditator-Nonself",
            y0 = bar_height, y1 = bar_height - 0.15,
            xref = "x", yref = "y",
            line = attr(color="black", width=1.5)
        )
    ],
    # Significance labels centered above bars
    annotations = [
        attr(
            x = 0.5,  # Midpoint between positions 0 and 1
            y = bar_height + 0.3,
            xref = "x",
            yref = "y",
            text = sig_label(p_control_paired),
            showarrow = false,
            font = attr(size=22)
        ),
        attr(
            x = 2.5,  # Midpoint between positions 2 and 3
            y = bar_height + 0.3,
            xref = "x",
            yref = "y",
            text = sig_label(p_med_paired),
            showarrow = false,
            font = attr(size=22)
        )
    ]
)

# === PLOT IN CORRECT ORDER ===
p = PlotlyJS.plot(
    [trace_cs, trace_cn, trace_ms, trace_mn],  # Correct order!
    layout
)

display(p)
PlotlyJS.savefig(p, "C:/Users/JLU-MBB/Desktop/Thesis/plots/timescales_violin.png", width=1200, height=800, scale=2)