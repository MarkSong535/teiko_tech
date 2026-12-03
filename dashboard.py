"""Streamlit dashboard for the Loblaw Bio trial data."""

from math import isfinite

import streamlit as st
from psycopg import OperationalError

from immune_analysis.analysis import (
    ALPHA,
    GROUP_LABELS,
    compare_adjusted_frequencies,
    compare_responses,
    compare_total_counts,
    quintazide_note,
    read_trial_data,
    subject_frequencies,
    subject_visit_totals,
)
from immune_analysis.correlations import (
    LOG_RATIO_SD,
    METRICS,
    RESPONSE_GROUPS,
    SPEARMAN_COUNTS,
    SPEARMAN_PERCENTAGES,
    baseline_counts,
    compare_baseline_ratios,
    population_associations,
)
from immune_analysis.database import DATABASE_PATH, POPULATIONS, database_settings, load_database
from immune_analysis.plots import POPULATION_LABELS, association_heatmap, baseline_total_boxplot, response_boxplots

ASSOCIATION_GUIDE = {
    LOG_RATIO_SD: "A lower value means the ratio between the two cell types is steadier across subjects.",
    SPEARMAN_COUNTS: "Count correlations can track sample yield or processing as much as biology.",
    SPEARMAN_PERCENTAGES: "Percentages sum to 100%, which can push cell types into negative correlation.",
}


def render_overview(summary):
    sample_search, populations, layout = st.columns([2, 2, 1])
    query = sample_search.text_input("Sample ID", placeholder="Search sample identifiers")
    selected = populations.multiselect(
        "Immune Cell Types", POPULATIONS, format_func=POPULATION_LABELS.get,
    ) or POPULATIONS
    by_population = layout.toggle("One row per cell type", key="overview_by_population")
    if query:
        summary = summary[summary["sample"].str.contains(query.strip(), case=False, regex=False)]

    column_labels = {
        "sample": "Sample",
        "total_count": st.column_config.NumberColumn("Total count", format="localized"),
    }
    if by_population:
        overview = summary.loc[summary["population"].isin(selected)]
        column_labels["population"] = "Cell Type"
        column_labels["percentage"] = st.column_config.NumberColumn("Percentage", format="%.2f%%")
        filename = "sample_summary.csv"
    else:
        fields = [(metric, population) for population in selected for metric in ("count", "percentage")]
        overview = summary.set_index(["sample", "total_count", "population"]).unstack("population")
        overview = overview.reindex(columns=fields)
        overview.columns = [f"{population}_{metric}" for metric, population in fields]
        overview = overview.reset_index()
        for population in selected:
            label = POPULATION_LABELS[population]
            column_labels[f"{population}_count"] = st.column_config.NumberColumn(f"{label} count", format="localized")
            column_labels[f"{population}_percentage"] = st.column_config.NumberColumn(f"{label} %", format="%.2f%%")
        filename = "sample_overview.csv"

    st.caption(f"{overview['sample'].nunique():,} samples")
    st.dataframe(overview, hide_index=True, width="stretch", column_config=column_labels)
    st.download_button("Download filtered CSV", overview.to_csv(index=False), filename, "text/csv")


def render_responses(responses):
    frequencies = subject_frequencies(responses)
    comparison = compare_responses(frequencies)
    significant = comparison.loc[comparison["significant"].fillna(False), "population"]
    st.caption(
        "The boxplots compare each subject's mean cell-type percentage across visits in the melanoma PBMC cohort. "
        f"Two-sided Mann-Whitney U tests, Holm-corrected across the five cell types (adjusted p < {ALPHA:g})."
    )
    if significant.empty:
        st.info("No cell types met the adjusted significance threshold.")
    else:
        names = ", ".join(significant.map(POPULATION_LABELS))
        st.success(f"{names} met the adjusted significance threshold.")
    st.plotly_chart(response_boxplots(frequencies), width="stretch", config={"displaylogo": False})
    comparison = comparison.assign(population=comparison["population"].map(POPULATION_LABELS))
    st.dataframe(
        comparison, hide_index=True, width="stretch",
        column_config={
            "population": "Cell Type",
            "responders": "Responders",
            "nonresponders": "Non-responders",
            "responder_median_pct": st.column_config.NumberColumn("Responder median", format="%.2f%%"),
            "nonresponder_median_pct": st.column_config.NumberColumn("Non-responder median", format="%.2f%%"),
            "p_value": st.column_config.NumberColumn("p value", format="%.4g"),
            "holm_p_value": st.column_config.NumberColumn("Holm-adjusted p value", format="%.4g"),
            "significant": "Significant",
        },
    )


def render_adjusted_frequencies(responses):
    adjusted = compare_adjusted_frequencies(responses)
    st.subheader("Exploratory differences in mean cell percentages")
    st.caption(
        "Adjusted for project, age, and sex. Holm correction covers the five cell types at baseline and "
        "across visits. Across-visit averages include follow-up measurements when available."
    )
    adjusted["population"] = adjusted["population"].map(POPULATION_LABELS)
    for result in adjusted.loc[adjusted["holm_p_value"].lt(ALPHA)].itertuples(index=False):
        direction = "higher" if result.adjusted_difference > 0 else "lower"
        st.markdown(
            f"**{result.population} ({result.time_window.lower()})** was "
            f"**{abs(result.adjusted_difference):.2f} percentage points {direction}** in responders "
            f"(Holm-adjusted p = {result.holm_p_value:.3f})."
        )

    columns = {
        "time_window": "Time window",
        "population": "Cell Type",
        "adjusted_difference": st.column_config.NumberColumn("Difference (pp)", format="%+.2f"),
        "ci_lower": st.column_config.NumberColumn("95% CI lower", format="%+.2f"),
        "ci_upper": st.column_config.NumberColumn("95% CI upper", format="%+.2f"),
        "holm_p_value": st.column_config.NumberColumn("Holm-adjusted p value", format="%.3f"),
    }
    st.dataframe(adjusted[list(columns)], hide_index=True, width="stretch", column_config=columns)


def render_baseline(baseline, treatments):
    st.caption("Melanoma PBMC samples taken at the start of miraclib treatment. " + quintazide_note(treatments))
    projects, responses, sexes = st.columns(3)
    samples_by_project = baseline["samples_by_project"]
    projects.markdown("**Baseline samples**")
    projects.dataframe(
        samples_by_project, hide_index=True, width="stretch",
        column_config={"project": "Project", "samples": "Samples"},
    )

    subjects_by_response = baseline["subjects_by_response"].copy()
    subjects_by_response["response"] = subjects_by_response["response"].replace(GROUP_LABELS).fillna("Unknown")
    responses.markdown("**Subjects by response**")
    responses.dataframe(
        subjects_by_response, hide_index=True, width="stretch",
        column_config={"response": "Response", "subjects": "Subjects"},
    )

    subjects_by_sex = baseline["subjects_by_sex"].copy()
    subjects_by_sex["sex"] = subjects_by_sex["sex"].replace({"F": "Female", "M": "Male"})
    sexes.markdown("**Subjects by sex**")
    sexes.dataframe(
        subjects_by_sex, hide_index=True, width="stretch",
        column_config={"sex": "Sex", "subjects": "Subjects"},
    )


def render_baseline_totals(responses):
    st.subheader("Total cells measured at baseline")
    totals = subject_visit_totals(responses)
    baseline = totals[0].dropna()
    if baseline.empty:
        st.info("This cohort has no baseline counts with a recorded response.")
        return

    result = compare_total_counts(totals).iloc[0]
    if result["responders"] and result["nonresponders"]:
        st.markdown(
            f"Responders averaged **{result['responder_mean']:,.0f}** measured cells per sample. "
            f"Non-responders averaged **{result['nonresponder_mean']:,.0f}**."
        )
    if isfinite(result["adjusted_difference"]):
        st.markdown(
            f"**Adjusted difference {result['adjusted_difference']:+,.0f} cells** "
            f"(95% CI {result['ci_lower']:+,.0f} to {result['ci_upper']:+,.0f}, "
            f"Holm-adjusted p = {result['holm_p_value']:.3g})."
        )
        st.caption(
            "Exploratory comparison adjusted for project, age, and sex. Holm correction covers the three "
            "visits and two changes from baseline. Measured counts can reflect sample yield or processing."
        )
    else:
        st.info("There are too few usable observations to estimate the adjusted difference.")
    st.plotly_chart(baseline_total_boxplot(baseline), width="stretch", config={"displaylogo": False})


def render_correlations(responses):
    st.caption("One baseline PBMC profile per subject with melanoma and a recorded response to miraclib.")
    counts = baseline_counts(responses)
    if counts.empty:
        st.info("This cohort has no baseline profiles.")
        return

    associations = population_associations(counts)
    measure_column, group_column = st.columns(2)
    metric = measure_column.selectbox("Association measure", METRICS)
    group = group_column.selectbox("Response group", tuple(RESPONSE_GROUPS), format_func=RESPONSE_GROUPS.get)
    st.caption(ASSOCIATION_GUIDE[metric])
    selection = associations.loc[associations["metric"].eq(metric) & associations["response"].eq(group)]
    log_sd_max = associations.loc[associations["metric"].eq(LOG_RATIO_SD), "value"].max()
    if selection["value"].notna().any():
        st.plotly_chart(association_heatmap(selection, metric, log_sd_max if log_sd_max > 0 else 1), width="stretch")
    else:
        st.info("Too few usable observations, or too little variation, for this measure.")

    st.subheader("Baseline immune-cell ratios by response")
    ratios = compare_baseline_ratios(counts)
    st.caption(
        "Exploratory, and unadjusted for project, age, and sex. Holm correction covers the three ratios. "
        "A positive rank effect means a higher ratio in responders. The lymphocyte denominator is B, CD4 T, "
        "CD8 T, and NK cells."
    )
    ratio_columns = {
        "ratio": "Ratio", "responders": "Responders", "nonresponders": "Non-responders",
        "responder_median": st.column_config.NumberColumn("Responder median", format="%.3f"),
        "nonresponder_median": st.column_config.NumberColumn("Non-responder median", format="%.3f"),
        "rank_biserial": st.column_config.NumberColumn("Rank effect", format="%.3f"),
        "holm_p_value": st.column_config.NumberColumn("Holm-adjusted p value", format="%.4g"),
    }
    st.dataframe(ratios[list(ratio_columns)], hide_index=True, width="stretch", column_config=ratio_columns)
    st.caption("These counts describe relative abundance in blood. The dataset has no functional markers and no tumor measurements.")


def main():
    st.set_page_config(page_title="Loblaw Bio · Immune Cell Analysis", layout="wide")
    st.title("Immune Cell Analysis")
    try:
        if database_settings() is None and not DATABASE_PATH.exists() and not DATABASE_PATH.is_symlink():
            with st.spinner("Building cell-count.db from cell-count.csv"):
                load_database(database_path=DATABASE_PATH)
        data = read_trial_data()
    except (FileNotFoundError, ValueError) as error:
        st.error(str(error))
        return
    except OperationalError:
        st.error("Could not connect to PostgreSQL. Check the database connection settings in .env.")
        return
    overview, response, baseline, correlations = st.tabs([
        "Sample overview", "Miraclib response", "Baseline cohort", "Immune correlations",
    ])
    with overview:
        render_overview(data.summary)
    with response:
        render_responses(data.responses)
        render_adjusted_frequencies(data.responses)
    with baseline:
        render_baseline(data.baseline, data.treatments)
        render_baseline_totals(data.responses)
    with correlations:
        render_correlations(data.responses)


if __name__ == "__main__":
    main()
