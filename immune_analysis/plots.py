"""Response boxplots, visit trend lines, and population-pair heatmaps."""

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from .analysis import GROUP_LABELS
from .correlations import LOG_RATIO_SD
from .database import POPULATIONS
from .timecourse import TOTAL_OUTCOME

POPULATION_LABELS = dict(zip(POPULATIONS, ("B cell", "CD8 T cell", "CD4 T cell", "NK cell", "Monocyte")))
GROUP_COLORS = {"yes": "#007E83", "no": "#B05231"}
OUTCOME_LABELS = {**POPULATION_LABELS, TOTAL_OUTCOME: "Total measured cells"}


def association_heatmap(pairs, metric, log_sd_max):
    reverse_pairs = pairs.rename(columns={"population_1": "population_2", "population_2": "population_1"})
    symmetric = pd.concat([pairs, reverse_pairs])
    grid = symmetric.pivot(index="population_1", columns="population_2", values=["value", "subjects"])
    values = grid["value"].reindex(index=POPULATIONS, columns=POPULATIONS)
    subjects = grid["subjects"].reindex(index=POPULATIONS, columns=POPULATIONS)
    log_scale = metric == LOG_RATIO_SD
    labels = list(POPULATION_LABELS.values())
    figure = go.Figure(go.Heatmap(
        x=labels, y=labels, z=values, customdata=subjects,
        zmin=0 if log_scale else -1, zmax=log_sd_max if log_scale else 1,
        colorscale="Blues" if log_scale else "RdBu",
        colorbar=dict(title="Log-ratio σ" if log_scale else "Spearman ρ"),
        texttemplate="%{z:.2f}", hoverongaps=False,
        hovertemplate="%{y} · %{x}<br>Value: %{z:.3f}<br>Subjects: %{customdata:.0f}<extra></extra>",
    ))
    figure.update_yaxes(autorange="reversed")
    figure.update_layout(template="plotly_white", height=385, margin=dict(l=10, r=10, t=15, b=10))
    return figure


def response_boxplots(frequencies):
    columns = 2
    rows = (len(POPULATIONS) + columns - 1) // columns
    figure = make_subplots(
        rows=rows, cols=columns, subplot_titles=list(POPULATION_LABELS.values()),
        vertical_spacing=0.12,
    )
    for index, population in enumerate(POPULATIONS):
        row, column = divmod(index, columns)
        values = frequencies[frequencies["population"] == population]
        for response, label in GROUP_LABELS.items():
            figure.add_trace(
                go.Box(
                    y=values.loc[values["response"] == response, "percentage"],
                    name=label,
                    legendgroup=response,
                    showlegend=index == 0,
                    marker_color=GROUP_COLORS[response],
                    boxpoints=False,
                    yhoverformat=".2f",
                ),
                row=row + 1, col=column + 1,
            )
        figure.update_yaxes(ticksuffix="%", row=row + 1, col=column + 1)
    figure.update_xaxes(fixedrange=True)
    figure.update_layout(
        template="plotly_white",
        height=290 * rows,
        margin=dict(l=35, r=20, b=30, t=80),
        legend=dict(orientation="h", x=0, y=1.08, yanchor="bottom"),
    )
    return figure


def visit_trend_chart(series, *, unit):
    """Mean measured value per arm at each visit, on a shared axis."""
    numeric = unit == "measured cells"
    figure = go.Figure()
    for response, label in GROUP_LABELS.items():
        arm = series.loc[series["response"] == response].sort_values("time_from_treatment_start")
        figure.add_trace(go.Scatter(
            x=arm["time_from_treatment_start"], y=arm["value"], mode="lines+markers", name=label,
            marker=dict(color=GROUP_COLORS[response], size=9), line=dict(color=GROUP_COLORS[response], width=2),
            hovertemplate="%{x} d<br>" + ("%{y:,.0f}" if numeric else "%{y:.2f}%") + f"<extra>{label}</extra>",
        ))
    visits = sorted(series["time_from_treatment_start"].unique())
    figure.update_xaxes(
        title_text="Days from the first treatment dose", tickmode="array", tickvals=list(visits),
        range=[min(visits) - 1.2, max(visits) + 1.2],
    )
    figure.update_yaxes(
        title_text="Mean measured cells per sample" if numeric else "Mean relative frequency",
        tickformat=",d" if numeric else "",
        ticksuffix="" if numeric else "%",
    )
    figure.update_layout(
        template="plotly_white", height=310, margin=dict(l=10, r=20, t=15, b=45),
        legend=dict(orientation="h", x=0, y=1.12, yanchor="bottom"),
    )
    return figure


def baseline_total_boxplot(counts):
    responses = counts.index.get_level_values("response")
    figure = go.Figure([
        go.Box(
            x=counts[responses == response], name=label,
            marker_color=GROUP_COLORS[response], boxpoints=False, xhoverformat=",.0f",
        )
        for response, label in GROUP_LABELS.items()
    ])
    figure.update_xaxes(title_text="Total measured cells per sample", tickformat=",d")
    figure.update_layout(
        template="plotly_white", height=280, showlegend=False, margin=dict(l=10, r=20, t=15, b=50),
    )
    return figure
