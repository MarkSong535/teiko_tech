"""Read the trial data and compare relative frequencies by response."""

from contextlib import closing
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from .database import POPULATIONS, read_database

ALPHA = 0.05
COHORT = ("melanoma", "PBMC", "miraclib")
QUINTAZIDE = "quintazide"
GROUP_LABELS = {"yes": "Responder", "no": "Non-responder"}

COHORT_SOURCE = """
FROM samples AS s
JOIN subjects AS u USING (project, subject)
WHERE u.condition = ? AND s.sample_type = ? AND u.treatment = ?
"""

RESPONSE_QUERY = """
WITH cohort AS (
    SELECT s.project, s.subject, s.sample, s.time_from_treatment_start, u.response
""" + COHORT_SOURCE + """
      AND u.response IN ('yes', 'no')
)
SELECT project, subject, response, time_from_treatment_start, population, count, percentage
FROM cohort
JOIN sample_summary USING (sample)
"""

BASELINE_COHORT = """
WITH baseline AS (
    SELECT s.sample, s.project, s.subject, u.response, u.sex
""" + COHORT_SOURCE + """
      AND s.time_from_treatment_start = 0
),
baseline_subjects AS (
    SELECT DISTINCT project, subject, response, sex
    FROM baseline
)
"""

BASELINE_QUERIES = {
    "samples_by_project": "SELECT project, COUNT(*) AS samples FROM baseline GROUP BY project ORDER BY project",
    "subjects_by_response": (
        "SELECT response, COUNT(*) AS subjects FROM baseline_subjects GROUP BY response ORDER BY response NULLS FIRST"
    ),
    "subjects_by_sex": "SELECT sex, COUNT(*) AS subjects FROM baseline_subjects GROUP BY sex ORDER BY sex",
}


@dataclass
class TrialData:
    summary: pd.DataFrame
    responses: pd.DataFrame
    baseline: dict[str, pd.DataFrame]
    treatments: tuple[str, ...]


def read_frame(cursor, query, params=()):
    cursor.execute(query, params)
    return pd.DataFrame.from_records(cursor.fetchall(), columns=[column[0] for column in cursor.description])


def read_trial_data(database_path=None):
    with read_database(database_path) as (connection, placeholder), closing(connection.cursor()) as cursor:
        summary = read_frame(
            cursor,
            "SELECT sample, total_count, population, count, percentage "
            "FROM sample_summary ORDER BY sample, population",
        )
        responses = read_frame(cursor, RESPONSE_QUERY.replace("?", placeholder), COHORT)
        baseline_cohort = BASELINE_COHORT.replace("?", placeholder)
        baseline = {
            name: read_frame(cursor, baseline_cohort + query, COHORT)
            for name, query in BASELINE_QUERIES.items()
        }
        cursor.execute("SELECT DISTINCT treatment FROM subjects ORDER BY treatment")
        treatments = tuple(row[0] for row in cursor)
    return TrialData(summary, responses, baseline, treatments)


def subject_frequencies(responses):
    """One row per subject and population: the mean relative frequency across that subject's visits."""
    keys = ["population", "project", "subject", "response"]
    return (
        responses.groupby(keys, as_index=False)["percentage"]
        .mean()
        .dropna(subset=["percentage"])
    )


def holm_adjust(p_values):
    """Holm-adjusted p-values, back in the input order."""
    p_values = np.asarray(p_values, dtype=float)
    order = np.argsort(p_values)
    adjusted = np.empty_like(p_values)
    ranked = p_values[order] * np.arange(len(order), 0, -1)
    adjusted[order] = np.minimum(1.0, np.maximum.accumulate(ranked))
    return adjusted


def compare_responses(frequencies):
    rows = []
    for population in POPULATIONS:
        group = frequencies[frequencies["population"] == population]
        responders = group.loc[group["response"] == "yes", "percentage"]
        nonresponders = group.loc[group["response"] == "no", "percentage"]
        p_value = np.nan
        if len(responders) and len(nonresponders):
            p_value = mannwhitneyu(responders, nonresponders, alternative="two-sided").pvalue
        rows.append({
            "population": population,
            "responders": len(responders),
            "nonresponders": len(nonresponders),
            "responder_median_pct": responders.median() if len(responders) else np.nan,
            "nonresponder_median_pct": nonresponders.median() if len(nonresponders) else np.nan,
            "p_value": p_value,
        })

    results = pd.DataFrame(rows)
    tested = results["p_value"].notna()
    # The correction family stays at five populations even if one group has no data.
    adjusted = holm_adjust(results["p_value"].fillna(1))
    results["holm_p_value"] = pd.Series(adjusted).where(tested)
    results["significant"] = results["holm_p_value"].lt(ALPHA).astype("boolean").where(tested)
    return results


def quintazide_note(treatments):
    if QUINTAZIDE in treatments:
        return "Quintazide is recorded in the source. The baseline analysis includes only miraclib."
    return "The source data has no quintazide treatment records."
