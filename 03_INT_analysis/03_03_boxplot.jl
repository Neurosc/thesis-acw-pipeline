# ══════════════════════════════════════════════════════════════════════════════
# VISUALIZATION: Paired plots - Controls and Meditators side by side
# ══════════════════════════════════════════════════════════════════════════════

using PlotlyJS

# ── Color scheme ──────────────────────────────────────────────────────────────
SELF_COLOR = "#CC6677"         # Warm red/coral for Self
SELF_FILL = "rgba(204, 102, 119, 0.4)"
SELF_MARKER = "rgba(204, 102, 119, 0.8)"

NONSELF_COLOR = "#88CCEE"      # Cool blue for Nonself
NONSELF_FILL = "rgba(136, 204, 238, 0.4)"
NONSELF_MARKER = "rgba(136, 204, 238, 0.8)"

LINE_COLOR = "rgba(150, 150, 150, 0.5)"  # Gray for paired lines

# ── Significance labels ───────────────────────────────────────────────────────
sig_label(p) = p < 0.001 ? "***" : p < 0.01 ? "**" : p < 0.05 ? "*" : "ns"

p_control = pvalue(SignedRankTest(control_paired.self_acw, control_paired.nonself_acw))
p_med = pvalue(SignedRankTest(med_paired.self_acw, med_paired.nonself_acw))

# ══════════════════════════════════════════════════════════════════════════════
# PANEL 1: CONTROLS
# ══════════════════════════════════════════════════════════════════════════════

# Boxplots for Controls
box_ctrl_self = PlotlyJS.box(
    y = control_paired.self_acw,
    x = fill("Self", nrow(control_paired)),
    name = "Self",
    legendgroup = "self",
    marker_color = SELF_COLOR,
    line_color = SELF_COLOR,
    fillcolor = SELF_FILL,
    boxpoints = false,
    xaxis = "x1"
)

box_ctrl_nonself = PlotlyJS.box(
    y = control_paired.nonself_acw,
    x = fill("Nonself", nrow(control_paired)),
    name = "Nonself",
    legendgroup = "nonself",
    marker_color = NONSELF_COLOR,
    line_color = NONSELF_COLOR,
    fillcolor = NONSELF_FILL,
    boxpoints = false,
    xaxis = "x1"
)

# Paired lines for Controls
ctrl_lines = [
    PlotlyJS.scatter(
        x = ["Self", "Nonself"],
        y = [row.self_acw, row.nonself_acw],
        mode = "lines",
        line = PlotlyJS.attr(color = LINE_COLOR, width = 1),
        showlegend = false,
        xaxis = "x1"
    )
    for row in eachrow(control_paired)
]

# Scatter points for Controls
ctrl_scatter_self = PlotlyJS.scatter(
    x = fill("Self", nrow(control_paired)),
    y = control_paired.self_acw,
    mode = "markers",
    showlegend = false,
    legendgroup = "self",
    marker = PlotlyJS.attr(color = SELF_MARKER, size = 8, line = PlotlyJS.attr(color = SELF_COLOR, width = 1)),
    xaxis = "x1"
)

ctrl_scatter_nonself = PlotlyJS.scatter(
    x = fill("Nonself", nrow(control_paired)),
    y = control_paired.nonself_acw,
    mode = "markers",
    showlegend = false,
    legendgroup = "nonself",
    marker = PlotlyJS.attr(color = NONSELF_MARKER, size = 8, line = PlotlyJS.attr(color = NONSELF_COLOR, width = 1)),
    xaxis = "x1"
)

# ══════════════════════════════════════════════════════════════════════════════
# PANEL 2: MEDITATORS
# ══════════════════════════════════════════════════════════════════════════════

# Boxplots for Meditators
box_med_self = PlotlyJS.box(
    y = med_paired.self_acw,
    x = fill("Self", nrow(med_paired)),
    name = "Self",
    legendgroup = "self",
    showlegend = false,
    marker_color = SELF_COLOR,
    line_color = SELF_COLOR,
    fillcolor = SELF_FILL,
    boxpoints = false,
    xaxis = "x2"
)

box_med_nonself = PlotlyJS.box(
    y = med_paired.nonself_acw,
    x = fill("Nonself", nrow(med_paired)),
    name = "Nonself",
    legendgroup = "nonself",
    showlegend = false,
    marker_color = NONSELF_COLOR,
    line_color = NONSELF_COLOR,
    fillcolor = NONSELF_FILL,
    boxpoints = false,
    xaxis = "x2"
)

# Paired lines for Meditators
med_lines = [
    PlotlyJS.scatter(
        x = ["Self", "Nonself"],
        y = [row.self_acw, row.nonself_acw],
        mode = "lines",
        line = PlotlyJS.attr(color = LINE_COLOR, width = 1),
        showlegend = false,
        xaxis = "x2"
    )
    for row in eachrow(med_paired)
]

# Scatter points for Meditators
med_scatter_self = PlotlyJS.scatter(
    x = fill("Self", nrow(med_paired)),
    y = med_paired.self_acw,
    mode = "markers",
    showlegend = false,
    legendgroup = "self",
    marker = PlotlyJS.attr(color = SELF_MARKER, size = 8, line = PlotlyJS.attr(color = SELF_COLOR, width = 1)),
    xaxis = "x2"
)

med_scatter_nonself = PlotlyJS.scatter(
    x = fill("Nonself", nrow(med_paired)),
    y = med_paired.nonself_acw,
    mode = "markers",
    showlegend = false,
    legendgroup = "nonself",
    marker = PlotlyJS.attr(color = NONSELF_MARKER, size = 8, line = PlotlyJS.attr(color = NONSELF_COLOR, width = 1)),
    xaxis = "x2"
)

# ══════════════════════════════════════════════════════════════════════════════
# LAYOUT: Two panels side by side
# ══════════════════════════════════════════════════════════════════════════════

y_max = maximum(vcat(control_paired.self_acw, control_paired.nonself_acw,
                     med_paired.self_acw, med_paired.nonself_acw))

layout = PlotlyJS.Layout(
    font = PlotlyJS.attr(family = "Times New Roman", size = 20),
    plot_bgcolor = "white",
    width = 1000,
    height = 600,
    
    # Shared y-axis
    yaxis = PlotlyJS.attr(
        title = "Intrinsic Timescale τ (seconds)",
        range = [0, y_max * 1.2],
        zeroline = false,
        gridcolor = "lightgray"
    ),
    
    # Left panel (Controls)
    xaxis = PlotlyJS.attr(
        domain = [0, 0.45],
        title = "Controls",
        categoryorder = "array",
        categoryarray = ["Self", "Nonself"]
    ),
    
    # Right panel (Meditators)
    xaxis2 = PlotlyJS.attr(
        domain = [0.55, 1],
        title = "Meditators",
        categoryorder = "array",
        categoryarray = ["Self", "Nonself"]
    ),
    
    # Legend
    legend = PlotlyJS.attr(x = 0.85, y = 0.95),
    
    # Significance annotations
    annotations = [
        PlotlyJS.attr(
            x = 0.5,
            y = y_max * 1.1,
            xref = "x1",
            yref = "y",
            text = sig_label(p_control),
            showarrow = false,
            font = PlotlyJS.attr(size = 24)
        ),
        PlotlyJS.attr(
            x = 0.5,
            y = y_max * 1.1,
            xref = "x2",
            yref = "y",
            text = sig_label(p_med),
            showarrow = false,
            font = PlotlyJS.attr(size = 24)
        )
    ],
    
    # Significance bars
    shapes = [
        # Controls bar
        PlotlyJS.attr(type = "line", x0 = "Self", x1 = "Nonself", y0 = y_max * 1.05, y1 = y_max * 1.05,
                      xref = "x1", yref = "y", line = PlotlyJS.attr(color = "black", width = 1.5)),
        PlotlyJS.attr(type = "line", x0 = "Self", x1 = "Self", y0 = y_max * 1.05, y1 = y_max * 1.02,
                      xref = "x1", yref = "y", line = PlotlyJS.attr(color = "black", width = 1.5)),
        PlotlyJS.attr(type = "line", x0 = "Nonself", x1 = "Nonself", y0 = y_max * 1.05, y1 = y_max * 1.02,
                      xref = "x1", yref = "y", line = PlotlyJS.attr(color = "black", width = 1.5)),
        # Meditators bar
        PlotlyJS.attr(type = "line", x0 = "Self", x1 = "Nonself", y0 = y_max * 1.05, y1 = y_max * 1.05,
                      xref = "x2", yref = "y", line = PlotlyJS.attr(color = "black", width = 1.5)),
        PlotlyJS.attr(type = "line", x0 = "Self", x1 = "Self", y0 = y_max * 1.05, y1 = y_max * 1.02,
                      xref = "x2", yref = "y", line = PlotlyJS.attr(color = "black", width = 1.5)),
        PlotlyJS.attr(type = "line", x0 = "Nonself", x1 = "Nonself", y0 = y_max * 1.05, y1 = y_max * 1.02,
                      xref = "x2", yref = "y", line = PlotlyJS.attr(color = "black", width = 1.5))
    ]
)

# ══════════════════════════════════════════════════════════════════════════════
# COMBINE AND PLOT
# ══════════════════════════════════════════════════════════════════════════════

all_traces = [
    # Controls panel
    box_ctrl_self, box_ctrl_nonself,
    ctrl_lines...,
    ctrl_scatter_self, ctrl_scatter_nonself,
    # Meditators panel
    box_med_self, box_med_nonself,
    med_lines...,
    med_scatter_self, med_scatter_nonself
]

fig = PlotlyJS.plot(all_traces, layout)

display(fig)

PlotlyJS.savefig(fig, "C:/Users/JLU-MBB/Desktop/Thesis/plots/paired_self_nonself.png", width = 1000, height = 600, scale = 2)
PlotlyJS.savefig(fig, "C:/Users/JLU-MBB/Desktop/Thesis/plots/paired_self_nonself.html")