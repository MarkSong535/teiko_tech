"""Streamlit dashboard for the Loblaw Bio trial data."""

from math import isfinite
from sqlite3 import DatabaseError

import streamlit as st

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
from immune_analysis.database import DATABASE_PATH, POPULATIONS
from immune_analysis.exploratory import visit_profiles
from immune_analysis.plots import (
    OUTCOME_LABELS,
    POPULATION_LABELS,
    association_heatmap,
    baseline_total_boxplot,
    response_boxplots,
    visit_trend_chart,
)
from immune_analysis.prediction import evaluate_baseline_prediction
from immune_analysis.timecourse import (
    INTERACTION_FAMILY,
    OUTCOMES,
    REPLICATE_COLUMNS,
    TREND_FAMILY,
    arm_visit_means,
    evaluate_replicate_prediction,
    subject_visit_panel,
    visit_consistency,
    visit_trends,
)

UNIT_WORDS = {"measured cells": "cells", "percentage points": "percentage points"}
TREND_LABELS = {TREND_FAMILY: "Change across both arms", INTERACTION_FAMILY: "Extra change in responders"}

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
    if comparison["p_value"].isna().all():
        st.info("The rank tests require usable percentages from both response groups.")
    elif significant.empty:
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


def render_prediction(predictions, contrasts, replicates):
    st.caption(
        "Logistic models train on baseline measurements from one project and score the other. AUROC near 0.50 is "
        "chance-level ranking, and a lower Brier score means smaller prediction error. The intervals cover the "
        "held-out subjects only, so a project never seen before could score differently."
    )
    pooled = predictions.loc[predictions["held_out_project"].eq("Pooled")].set_index("predictors")
    if {"Total count", "Age and sex", "Relative composition"} <= set(pooled.index):
        total, demographics, composition = (pooled.loc[name] for name in ("Total count", "Age and sex", "Relative composition"))
        first, second, third = st.columns(3)
        first.metric(
            "Total count AUROC", f"{total['auroc']:.3f}",
            f"95% CI {total['ci_lower']:.3f} to {total['ci_upper']:.3f}",
        )
        second.metric(
            "Age and sex", f"{demographics['auroc']:.3f}",
            f"{total['auroc'] - demographics['auroc']:+.3f} behind total count",
        )
        third.metric(
            "Relative composition", f"{composition['auroc']:.3f}",
            f"{total['auroc'] - composition['auroc']:+.3f} behind total count",
        )
        st.caption(
            "This is discrimination between recorded responders and non-responders among treated patients. It is not "
            "a treatment-specific biomarker claim: the file holds no untreated melanoma comparator, and the same two "
            "projects both chose these predictors and scored them."
        )

    show_projects = st.toggle("Show scores per held-out project", key="prediction_by_project")
    rows = predictions if show_projects else predictions.loc[predictions["held_out_project"].eq("Pooled")]
    st.dataframe(
        rows[["predictors", "held_out_project", "subjects", "auroc", "ci_lower", "ci_upper", "brier"]],
        hide_index=True, width="stretch", column_config={
            "predictors": "Baseline predictors", "held_out_project": "Held out",
            "auroc": st.column_config.NumberColumn("AUROC", format="%.3f"),
            "ci_lower": st.column_config.NumberColumn("CI lower", format="%.3f"),
            "ci_upper": st.column_config.NumberColumn("CI upper", format="%.3f"),
            "brier": st.column_config.NumberColumn("Brier score", format="%.4f"),
        },
    )
    if not contrasts.empty:
        st.caption("Paired AUROC differences on the same held-out subjects.")
        st.dataframe(contrasts, hide_index=True, width="stretch", column_config={
            "comparison": "Comparison",
            "auroc_difference": st.column_config.NumberColumn("AUROC difference", format="%+.3f"),
            "ci_lower": st.column_config.NumberColumn("CI lower", format="%.3f"),
            "ci_upper": st.column_config.NumberColumn("CI upper", format="%.3f"),
        })

    st.subheader("More samples from the same subject")
    st.caption(
        "The same held-out design scored on total measured cells from one, two, or three samples per subject. "
        f"Visits 7 and 14 fall during treatment, so a predictor that uses them describes monitoring rather than "
        "selection at entry. The gain column compares each row with the visit-0 total on the same subjects."
    )
    st.dataframe(
        replicates.loc[replicates["held_out_project"].eq("Pooled"), REPLICATE_COLUMNS],
        hide_index=True, width="stretch", column_config={
            "predictors": "Total-count predictors", "measured_at": st.column_config.NumberColumn("Latest visit"),
            "auroc": st.column_config.NumberColumn("AUROC", format="%.3f"),
            "ci_lower": st.column_config.NumberColumn("CI lower", format="%.3f"),
            "ci_upper": st.column_config.NumberColumn("CI upper", format="%.3f"),
            "brier": st.column_config.NumberColumn("Brier score", format="%.4f"),
            "gain_vs_baseline_auroc": st.column_config.NumberColumn("Gain over visit 0", format="%+.3f"),
            "gain_ci_lower": st.column_config.NumberColumn("Gain CI lower", format="%+.3f"),
            "gain_ci_upper": st.column_config.NumberColumn("Gain CI upper", format="%+.3f"),
        },
    )


def render_timecourse(trends, consistency, means):
    if not means["value"].notna().any():
        st.info("There are no response-cohort measurements for visits 0, 7, or 14.")
        return
    st.caption(
        "The analysis follows the response cohort across the available samples at visits 0, 7, and 14. Slopes adjust "
        "for project, age, and sex, use standard errors clustered by subject, and cover 14 days. Holm correction runs "
        "across the five populations and the measured total within each contrast. Follow-up samples were drawn after "
        "treatment began."
    )
    st.dataframe(
        trends.assign(contrast=trends["contrast"].map(TREND_LABELS), outcome=trends["outcome"].map(OUTCOME_LABELS)),
        hide_index=True, width="stretch", column_config={
            "contrast": "Contrast", "outcome": "Measure", "unit": "Unit",
            "slope_per_14_days": st.column_config.NumberColumn("Change per 14 days", format="%.3f"),
            "ci_lower": st.column_config.NumberColumn("CI lower", format="%.3f"),
            "ci_upper": st.column_config.NumberColumn("CI upper", format="%.3f"),
            "p_value": st.column_config.NumberColumn("Raw p", format="%.4g"),
            "holm_p_value": st.column_config.NumberColumn("Holm-adjusted p", format="%.4g"),
            "observations": st.column_config.NumberColumn("Samples"),
        },
    )

    st.subheader("Two arms across the treatment period")
    units = dict(OUTCOMES)
    choice = st.selectbox(
        "Measure", [column for column, _ in OUTCOMES], index=len(POPULATIONS),
        format_func=lambda column: OUTCOME_LABELS[column],
    )
    st.plotly_chart(
        visit_trend_chart(means.loc[means["outcome"].eq(choice)], unit=units[choice]),
        width="stretch", config={"displaylogo": False},
    )
    st.caption(
        "Lines are arm means at each visit. "
        + "; ".join(
            f"{TREND_LABELS[row.contrast]} {row.slope_per_14_days:+.3f} {UNIT_WORDS[row.unit]} per 14 days "
            f"(95% CI {row.ci_lower:+.3f} to {row.ci_upper:+.3f}, Holm-adjusted p = {row.holm_p_value:.3g})"
            for row in trends.loc[trends["outcome"].eq(choice)].itertuples(index=False)
        ) + "."
    )

    st.subheader("Whether a subject keeps their own level")
    st.caption(
        "Arm means at each visit are removed first, so these figures describe consistency across samples of the same "
        "subject. Subject SD is the between-subject SD over three samples, and the bound beside it is one-sided at "
        "95%. An intraclass correlation near zero means repeat samples of one subject look like independent draws."
    )
    st.dataframe(
        consistency.assign(outcome=consistency["outcome"].map(OUTCOME_LABELS)),
        hide_index=True, width="stretch", column_config={
            "outcome": "Measure", "unit": "Unit",
            "responder_minus_nonresponder_at_baseline": st.column_config.NumberColumn("Arm gap at baseline", format="%.3f"),
            "subject_sd": st.column_config.NumberColumn("Subject SD", format="%.3f"),
            "subject_sd_upper_95": st.column_config.NumberColumn("Upper 95%% bound", format="%.3f"),
            "within_visit_sd": st.column_config.NumberColumn("Spread between visits", format="%.3f"),
            "intraclass_correlation": st.column_config.NumberColumn("Intraclass correlation", format="%.3f"),
            "test_retest_r_visit_0_7": st.column_config.NumberColumn("Test-retest r, visits 0 and 7", format="%.3f"),
            "test_retest_r_visit_0_14": st.column_config.NumberColumn("Test-retest r, visits 0 and 14", format="%.3f"),
            "test_retest_r_visit_7_14": st.column_config.NumberColumn("Test-retest r, visits 7 and 14", format="%.3f"),
        },
    )


def render_correlations(responses):
    st.caption("One baseline PBMC profile per subject with melanoma and a recorded response to miraclib.")
    counts = baseline_counts(responses)
    if counts.empty:
        st.info("This cohort has no baseline profiles.")
        return

    associations = population_associations(counts)
    measure_column, group_column = st.columns(2)
    metric = measure_column.selectbox("Association measure", METRICS, key="association_measure")
    group = group_column.selectbox(
        "Response group", tuple(RESPONSE_GROUPS), format_func=RESPONSE_GROUPS.get, key="association_response",
    )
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
    st.caption(
        "These counts describe relative abundance in blood. The dataset has no functional markers "
        "and no tumor measurements."
    )


@st.cache_data(show_spinner=False, max_entries=2)
def trial_view(database_path, fingerprint):
    """Read a database version once and build the dashboard tables from its snapshot."""
    data = read_trial_data(database_path)
    panel = subject_visit_panel(data.responses)
    counts = visit_profiles(data.responses, "count")
    predictions, contrasts = evaluate_baseline_prediction(counts[0])
    return {
        "data": data,
        "trends": visit_trends(panel),
        "consistency": visit_consistency(panel),
        "means": arm_visit_means(panel),
        "predictions": predictions,
        "contrasts": contrasts,
        "replicates": evaluate_replicate_prediction(data.responses),
    }


def main():
    st.set_page_config(page_title="Loblaw Bio · Immune Cell Analysis", layout="wide")
    st.title("Immune Cell Analysis")
    try:
        version = DATABASE_PATH.stat()
        view = trial_view(DATABASE_PATH, (version.st_ino, version.st_mtime_ns, version.st_size))
    except FileNotFoundError:
        st.error("The SQLite database is missing. Run `make pipeline` to build it from cell-count.csv.")
        return
    except (OSError, ValueError, DatabaseError) as error:
        st.error(str(error))
        return
    data = view["data"]
    overview, response, baseline, prediction, timecourse, correlations = st.tabs([
        "Sample overview", "Miraclib response", "Baseline cohort", "Response prediction", "Change over visits",
        "Immune correlations",
    ])
    with overview:
        render_overview(data.summary)
    with response:
        render_responses(data.responses)
        render_adjusted_frequencies(data.responses)
    with baseline:
        render_baseline(data.baseline, data.treatments)
        render_baseline_totals(data.responses)
    with prediction:
        render_prediction(view["predictions"], view["contrasts"], view["replicates"])
    with timecourse:
        render_timecourse(view["trends"], view["consistency"], view["means"])
    with correlations:
        render_correlations(data.responses)


if __name__ == "__main__":
    main()
