"""Render the narrative report from the same tables exported as CSV."""

from hashlib import file_digest
from math import isfinite

import numpy as np
import pandas as pd
from scipy.stats import binomtest

from .analysis import ALPHA, COHORT, SUBJECT_PROFILE_KEYS, VISITS, quintazide_note
from .correlations import LOG_RATIO_SD
from .database import POPULATIONS, SOURCE_PATH
from .exploratory import PERMUTATION_DRAWS, PERMUTATION_SEED
from .plots import POPULATION_LABELS
from .prediction import BOOTSTRAP_DRAWS, BOOTSTRAP_SEED


def baseline_project_details(samples):
    condition, sample_type, treatment = COHORT
    baseline = samples.loc[
        samples["condition"].eq(condition) & samples["sample_type"].eq(sample_type)
        & samples["treatment"].eq(treatment) & samples["time_from_treatment_start"].eq(0)
    ]
    rows = []
    groups = [("Total", baseline), *baseline.groupby("project")]
    for project, group in groups:
        subjects = group.drop_duplicates(["project", "subject"])
        responders = subjects["response"].eq("yes").sum()
        nonresponders = subjects["response"].eq("no").sum()
        recorded = responders + nonresponders
        rate, lower, upper = np.nan, np.nan, np.nan
        if recorded:
            rate = responders / recorded
            lower, upper = binomtest(int(responders), int(recorded)).proportion_ci(method="wilson")
        rows.append({
            "project": project, "samples": len(group), "subjects": len(subjects), "responders": responders,
            "nonresponders": nonresponders, "female": subjects["sex"].eq("F").sum(), "male": subjects["sex"].eq("M").sum(),
            "response_rate": rate, "ci_lower": lower, "ci_upper": upper,
        })
    return pd.DataFrame(rows[1:] + rows[:1])


def dataset_audit(data, source_path=SOURCE_PATH):
    samples = data.samples
    subjects = samples.drop_duplicates(["project", "subject"])
    visits = samples.groupby(["project", "subject", "time_from_treatment_start"]).size().unstack(fill_value=0)
    complete = visits.reindex(columns=VISITS, fill_value=0).eq(1).all(axis=1) & visits.sum(axis=1).eq(len(VISITS))
    valid_percentages = data.summary.loc[data.summary["total_count"].gt(0)].groupby("sample")["percentage"].sum()
    cohort = samples.loc[samples["condition"].eq(COHORT[0]) & samples["treatment"].eq(COHORT[2])]
    outside_pbmc = cohort.loc[cohort["sample_type"].ne(COHORT[1])].drop_duplicates(["project", "subject"])
    audit = {
        "samples": len(samples), "subjects": len(subjects), "cell_type_rows": len(data.summary),
        "complete_visit_subjects": complete.sum(), "zero_cell_counts": data.summary["count"].eq(0).sum(),
        "min_total": data.summary["total_count"].min(), "max_total": data.summary["total_count"].max(),
        "valid_percentages_sum_to_100": bool(np.allclose(valid_percentages, 100, rtol=0, atol=1e-10)),
        "samples_without_response": samples["response"].isna().sum(),
        "subjects_without_response": subjects["response"].isna().sum(),
        "treated_subjects_without_response": (subjects["response"].isna() & subjects["treatment"].ne("none")).sum(),
        "melanoma_miraclib_subjects": len(cohort.drop_duplicates(["project", "subject"])),
        "melanoma_miraclib_subjects_outside_pbmc": len(outside_pbmc),
        "quintazide_samples": samples["treatment"].eq("quintazide").sum(),
    }
    if source_path.is_file():
        with source_path.open("rb") as source:
            audit["source_sha256"] = file_digest(source, "sha256").hexdigest()
        raw = pd.read_csv(source_path, usecols=["sample", *POPULATIONS], dtype={"sample": str}, keep_default_na=False)
        stored = data.summary.pivot(index="sample", columns="population", values="count")
        audit["counts_match_source"] = stored.reindex(columns=POPULATIONS).sort_index().equals(
            raw.set_index("sample")[list(POPULATIONS)].sort_index()
        )
    return pd.DataFrame([audit])


def markdown_table(headers, rows):
    return "\n".join([
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join("---" for _ in headers) + " |",
        *("| " + " | ".join(str(value) for value in row) + " |" for row in rows),
    ])


def number(value, spec):
    return format(value, spec) if isfinite(value) else "—"


def interval(lower, upper, spec):
    return f"{number(lower, spec)} to {number(upper, spec)}" if isfinite(lower) and isfinite(upper) else "—"


def render_report(data, tables):
    audit = tables["data_audit"].iloc[0]
    baseline = tables["baseline_project_details"]
    rank_tests = tables["response_comparison"]
    adjusted = tables["adjusted_frequency_comparison"]
    totals = tables["total_count_comparison"]
    pooled_prediction = tables["baseline_prediction"].query("held_out_project == 'Pooled'")
    significant = rank_tests.loc[rank_tests["significant"].fillna(False), "population"].map(POPULATION_LABELS)
    rank_summary = (
        f"**{', '.join(significant)}** met the Holm-adjusted threshold of {ALPHA:g}."
        if len(significant) else f"**No cell type** met the Holm-adjusted threshold of {ALPHA:g}."
    )
    cohort_subjects = data.responses[SUBJECT_PROFILE_KEYS].drop_duplicates()
    response_groups = cohort_subjects.groupby("response")
    demographics = markdown_table(
        ["Response", "Subjects", "Mean age", "Female"],
        ((response, len(group), f"{group['age'].mean():.1f}", f"{group['sex'].eq('F').mean():.1%}")
         for response, group in response_groups),
    )

    sections = [
        "# Immune cell analysis for Loblaw Bio",
        "## Data loading and sample overview",
        f"The database contains **{audit.samples:,} samples**, **{audit.subjects:,} subjects**, and "
        f"**{audit.cell_type_rows:,} sample-cell type rows**. Of those subjects, "
        f"{audit.complete_visit_subjects:,} have one sample at each of visits 0, 7, and 14. "
        f"There are {audit.subjects_without_response:,} subjects with a blank response.",
        f"The per-sample total ranges from {number(audit.min_total, ',.0f')} to {number(audit.max_total, ',.0f')} "
        "measured cells. Each cell-type percentage is its count divided by the total, multiplied by 100. "
        "[Sample summary](sample_summary.csv) · [Data audit](data_audit.csv)",
    ]
    if "source_sha256" in audit.index:
        verified = "matched" if audit.counts_match_source else "differed from"
        sections.append(f"The stored counts {verified} `cell-count.csv` by sample and cell type. SHA-256 `{audit.source_sha256}`.")

    sections.extend([
        "## Miraclib response in melanoma PBMC samples",
        "The two-sided Mann-Whitney U tests compare one mean percentage per subject across visits. "
        f"{rank_summary} "
        "[Interactive boxplots](response_boxplots.html)",
        markdown_table(
            ["Cell type", "Responders", "Non-responders", "Responder median", "Non-responder median", "Holm p"],
            ((POPULATION_LABELS[row.population], row.responders, row.nonresponders,
              number(row.responder_median_pct, ".2f") + "%", number(row.nonresponder_median_pct, ".2f") + "%",
              number(row.holm_p_value, ".4g")) for row in rank_tests.itertuples(index=False)),
        ),
        "### Adjusted percentage comparisons",
        "These exploratory regressions use one observation per subject and adjust for project, age, and sex. "
        "Holm correction covers the ten baseline and across-visit comparisons. Differences are in percentage points; "
        "intervals are pointwise. [Adjusted comparisons](adjusted_frequency_comparison.csv)",
        markdown_table(
            ["Time window", "Cell type", "Difference (pp)", "95% CI", "Holm p"],
            ((row.time_window, POPULATION_LABELS[row.population], number(row.adjusted_difference, "+.2f"),
              interval(row.ci_lower, row.ci_upper, "+.2f"), number(row.holm_p_value, ".4g"))
             for row in adjusted.itertuples(index=False)),
        ),
        "Across-visit averages include follow-up measurements. The visit-specific, paired-change, within-project, "
        "and Welch analyses are in the sensitivity table. [Frequency sensitivity](frequency_sensitivity.csv)",
        "## Baseline cohort",
        f"{quintazide_note(data.treatments)} The full melanoma miraclib cohort had "
        f"{audit.melanoma_miraclib_subjects:,} subjects, including {audit.melanoma_miraclib_subjects_outside_pbmc:,} "
        "with specimens outside PBMC.",
        markdown_table(
            ["Project", "Samples", "Subjects", "Responders", "Non-responders", "Female", "Male", "Response rate (95% CI)"],
            ((row.project, row.samples, row.subjects, row.responders, row.nonresponders, row.female, row.male,
              f"{number(row.response_rate, '.1%')} ({interval(row.ci_lower, row.ci_upper, '.1%')})")
             for row in baseline.itertuples(index=False)),
        ),
        demographics,
        "The project, response, and sex breakdowns are also available as individual CSVs. "
        "[By project](baseline_samples_by_project.csv) · [By response](baseline_subjects_by_response.csv) · "
        "[By sex](baseline_subjects_by_sex.csv) · [Project details](baseline_project_details.csv)",
        "## Exploratory count and composition results",
        "The baseline means and paired changes below use raw measured cell totals. Differences adjust for project, age, and sex. "
        "Measured cell yields can reflect sample collection or processing. [Total-count comparisons](total_count_comparison.csv)",
        markdown_table(
            ["Comparison", "Responder mean", "Non-responder mean", "Adjusted count difference", "95% CI", "Holm p"],
            ((row.comparison, number(row.responder_mean, ",.0f"), number(row.nonresponder_mean, ",.0f"),
              number(row.adjusted_difference, "+,.0f"), interval(row.ci_lower, row.ci_upper, "+,.0f"),
              number(row.holm_p_value, ".4g")) for row in totals.itertuples(index=False)),
        ),
    ])

    raw = tables["baseline_count_checks"].query("family == 'Cell types'")
    raw_signals = raw.loc[raw["holm_p_value"].lt(ALPHA), "population"].map(POPULATION_LABELS)
    cohorts = tables["baseline_count_checks"].query("family == 'Treated cohorts'")
    sections.append(
        f"Baseline counts below the adjusted threshold included **{', '.join(raw_signals) or 'none'}**. "
        f"The adjusted total-count difference was positive in {cohorts['adjusted_difference'].gt(0).sum()} of "
        f"{len(cohorts)} treated project, condition, and treatment groups. "
        "[Baseline count checks](baseline_count_checks.csv) · [Between-visit correlations](total_count_correlations.csv)"
    )
    composition = tables["composition_tests"]
    composition_baseline = composition.loc[composition["comparison"].eq("Baseline"), "p_value"].iloc[0]
    associations = tables["baseline_population_associations"]
    pairs = associations.loc[associations["metric"].eq(LOG_RATIO_SD) & associations["response"].eq("all")].dropna(subset=["value"])
    sections.append(
        f"The joint baseline composition test gave raw p = {number(composition_baseline, '.4g')}. "
        f"{composition['holm_p_value'].lt(ALPHA).sum()} of the six composition tests and "
        f"{tables['baseline_response_ratios']['holm_p_value'].lt(ALPHA).sum()} of the three baseline ratio tests "
        "met the adjusted threshold. [Joint composition tests](composition_tests.csv) · [Baseline ratios](baseline_response_ratios.csv)"
    )
    if not pairs.empty:
        pair = pairs.loc[pairs["value"].idxmin()]
        sections.append(
            f"The most consistent baseline count ratio was between {POPULATION_LABELS[pair.population_1]} and "
            f"{POPULATION_LABELS[pair.population_2]} (log-ratio SD {pair.value:.3f}). "
            "[Baseline associations](baseline_population_associations.csv)"
        )

    permutations = tables["permutation_checks"]
    significant_permutations = permutations.loc[permutations["holm_p_value"].lt(ALPHA)]
    sections.extend([
        "### Permutation sensitivity",
        f"The sensitivity tests shuffle null-model residuals within project and sex using {PERMUTATION_DRAWS:,} draws "
        f"and seed `{PERMUTATION_SEED}`. A result with zero exceedances has p = 1 / (draws + 1). "
        "[All permutation checks](permutation_checks.csv)",
        markdown_table(
            ["Comparison below threshold", "Cell type", "Holm p"],
            ((row.comparison, POPULATION_LABELS.get(row.population, row.population), number(row.holm_p_value, ".4g"))
             for row in significant_permutations.itertuples(index=False)),
        ) if not significant_permutations.empty else "No usable comparison reached the adjusted threshold.",
        "## Baseline prediction on held-out projects",
        "Each model trains on baseline measurements from one project and scores the other. "
        f"Pooled intervals use {BOOTSTRAP_DRAWS:,} stratified bootstrap draws of the fixed held-out scores with seed "
        f"`{BOOTSTRAP_SEED}`. AUROC near 0.50 is chance-level ranking; lower Brier scores mean smaller prediction error. "
        "[Prediction results by project](baseline_prediction.csv) · [Paired AUROC contrasts](prediction_contrasts.csv)",
        markdown_table(
            ["Baseline predictors", "Pooled AUROC", "95% CI", "Brier score"],
            ((row.predictors, number(row.auroc, ".3f"), interval(row.ci_lower, row.ci_upper, ".3f"),
              number(row.brier, ".4f")) for row in pooled_prediction.itertuples(index=False)),
        ) if not pooled_prediction.empty else "Prediction requires at least two projects with both response groups.",
        "## Reproduce this report",
        "Run `make pipeline` to refresh the database and regenerate this report and the linked files, then "
        "`make test` to verify the pipeline and dashboard.",
    ])
    return "\n\n".join(sections) + "\n"
