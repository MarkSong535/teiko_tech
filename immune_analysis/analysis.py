"""Read the trial data and compare relative frequencies by response."""

from contextlib import closing
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, t

from .database import POPULATIONS, read_database

ALPHA = 0.05
COHORT = ("melanoma", "PBMC", "miraclib")
QUINTAZIDE = "quintazide"
GROUP_LABELS = {"yes": "Responder", "no": "Non-responder"}
SUBJECT_PROFILE_KEYS = ["project", "subject", "response", "age", "sex"]
VISITS = (0, 7, 14)

COHORT_SOURCE = """
FROM samples AS s
JOIN subjects AS u USING (project, subject)
WHERE u.condition = ? AND s.sample_type = ? AND u.treatment = ?
"""

RESPONSE_QUERY = """
WITH cohort AS (
    SELECT s.project, s.subject, s.sample, s.time_from_treatment_start, u.response, u.age, u.sex
""" + COHORT_SOURCE + """
      AND u.response IN ('yes', 'no')
)
SELECT project, subject, sample, response, age, sex, time_from_treatment_start,
       population, count, percentage, total_count
FROM cohort
JOIN sample_summary USING (sample)
ORDER BY project, subject, time_from_treatment_start, sample, population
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
    samples: pd.DataFrame | None = None


def read_frame(cursor, query, params=()):
    cursor.execute(query, params)
    return pd.DataFrame.from_records(cursor.fetchall(), columns=[column[0] for column in cursor.description])


def read_trial_data(database_path=None, *, include_samples=False):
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
        samples = read_frame(cursor, """
            SELECT s.sample, s.project, s.subject, u.condition, u.age, u.sex, u.treatment, u.response,
                   s.sample_type, s.time_from_treatment_start
            FROM samples AS s JOIN subjects AS u USING (project, subject)
            ORDER BY s.sample
        """) if include_samples else None
    return TrialData(summary, responses, baseline, treatments, samples)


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


def subject_visit_totals(responses):
    """Average replicate sample totals to give each subject one count per visit."""
    return (
        responses.drop_duplicates(subset="sample")
        .pivot_table(
            index=SUBJECT_PROFILE_KEYS,
            columns="time_from_treatment_start", values="total_count", aggfunc="mean",
        )
        .reindex(columns=VISITS)
    )


def response_design(subjects):
    """Build the shared design matrix with the response indicator in column 1."""
    responded = subjects["response"].eq("yes").to_numpy()
    categories = pd.get_dummies(subjects[["project", "sex"]], drop_first=True, dtype=float)
    age = subjects["age"].to_numpy(dtype=float)
    return np.column_stack((np.ones(len(subjects)), responded, age - age.mean(), categories))


def adjusted_response_difference(outcomes):
    """Fit the responder contrast with project, age, and sex and use HC3 standard errors."""
    outcomes = outcomes.dropna()
    subjects = outcomes.index.to_frame(index=False)
    responded = subjects["response"].eq("yes").to_numpy()
    responders = outcomes[responded]
    nonresponders = outcomes[~responded]
    result = {
        "responders": len(responders), "nonresponders": len(nonresponders),
        "responder_mean": responders.mean(), "nonresponder_mean": nonresponders.mean(),
        "adjusted_difference": np.nan, "ci_lower": np.nan, "ci_upper": np.nan, "p_value": np.nan,
    }
    if responders.empty or nonresponders.empty:
        return result

    design = response_design(subjects)
    values = outcomes.to_numpy(dtype=float)
    coefficients, _, rank, _ = np.linalg.lstsq(design, values, rcond=None)
    if rank < design.shape[1] or len(subjects) <= rank:
        return result

    inverse = np.linalg.pinv(design)
    leverage = (design * inverse.T).sum(axis=1)
    if np.any(np.isclose(leverage, 1)):
        return result

    # HC3 inflates each residual according to the observation's leverage.
    residuals = values - design @ coefficients
    standard_error = np.linalg.norm(inverse[1] * residuals / (1 - leverage))
    if standard_error == 0:
        return result

    difference = coefficients[1]
    degrees_of_freedom = len(subjects) - rank
    margin = t.ppf(1 - ALPHA / 2, degrees_of_freedom) * standard_error
    return {
        **result, "adjusted_difference": difference,
        "ci_lower": difference - margin, "ci_upper": difference + margin,
        "p_value": 2 * t.sf(abs(difference) / standard_error, degrees_of_freedom),
    }


def compare_adjusted_frequencies(responses):
    """Compare all five cell percentages at baseline and across available visits."""
    index = [*SUBJECT_PROFILE_KEYS, "population"]
    by_visit = responses.groupby([*index, "time_from_treatment_start"], as_index=False)["percentage"].mean()
    windows = {
        "Baseline": by_visit.loc[by_visit["time_from_treatment_start"].eq(0)].set_index(index)["percentage"],
        "Across visits": by_visit.groupby(index)["percentage"].mean(),
    }
    rows = []
    for window, frequencies in windows.items():
        populations = frequencies.index.get_level_values("population")
        for population in POPULATIONS:
            comparison = adjusted_response_difference(frequencies[populations == population])
            rows.append({"time_window": window, "population": population, **comparison})

    results = pd.DataFrame(rows)
    p_values = results["p_value"]
    results["holm_p_value"] = pd.Series(holm_adjust(p_values.fillna(1))).where(p_values.notna())
    return results


def compare_total_counts(visit_totals):
    """Compare the total measured cells at each visit and paired changes from baseline."""
    contrasts = {
        "Baseline": visit_totals[0],
        "Visit 7": visit_totals[7],
        "Visit 14": visit_totals[14],
        "Change from baseline to visit 7": visit_totals[7] - visit_totals[0],
        "Change from baseline to visit 14": visit_totals[14] - visit_totals[0],
    }
    results = pd.DataFrame([
        {"comparison": name, **adjusted_response_difference(counts)}
        for name, counts in contrasts.items()
    ])
    p_values = results["p_value"]
    results["holm_p_value"] = pd.Series(holm_adjust(p_values.fillna(1))).where(p_values.notna())
    return results


def quintazide_note(treatments):
    if QUINTAZIDE in treatments:
        return "Quintazide is recorded in the source. The baseline analysis includes only miraclib."
    return "The source data has no quintazide treatment records."
