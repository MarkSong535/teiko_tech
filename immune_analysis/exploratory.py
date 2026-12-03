"""Sensitivity analyses for cell percentages, counts, and composition."""

from itertools import combinations

import numpy as np
import pandas as pd
from scipy.linalg import helmert
from scipy.stats import chi2, ttest_ind

from .analysis import SUBJECT_PROFILE_KEYS, VISITS, adjusted_response_difference, holm_adjust, response_design
from .database import POPULATIONS

PERMUTATION_SEED = 24019
PERMUTATION_DRAWS = 50_000


def visit_profiles(responses, value):
    """Return one complete cell-type profile per subject and visit where available."""
    columns = pd.MultiIndex.from_product([VISITS, POPULATIONS])
    return responses.pivot_table(
        index=SUBJECT_PROFILE_KEYS, columns=["time_from_treatment_start", "population"],
        values=value, aggfunc="mean",
    ).reindex(columns=columns)


def visit_contrasts(profiles):
    return {
        "Baseline": profiles[0],
        "Visit 7": profiles[7],
        "Visit 14": profiles[14],
        "Change to visit 7": profiles[7] - profiles[0],
        "Change to visit 14": profiles[14] - profiles[0],
    }


def average_visits(profiles):
    return profiles.T.groupby(level=1, sort=False).mean().T


def adjust_families(rows):
    results = pd.DataFrame(rows)
    if not results.empty:
        results["holm_p_value"] = results.groupby("family", sort=False)["p_value"].transform(
            lambda p: holm_adjust(p.fillna(1))
        ).where(results["p_value"].notna())
    return results


def frequency_sensitivity(profiles):
    rows = []
    for window, profile in visit_contrasts(profiles).items():
        family = "Paired change" if window.startswith("Change") else "Visit-specific"
        for cell_type in POPULATIONS:
            rows.append({
                "family": family, "comparison": window, "project": "All", "population": cell_type,
                **adjusted_response_difference(profile[cell_type]),
            })

    averages = average_visits(profiles)
    for project, subset in averages.groupby(level="project"):
        for cell_type in POPULATIONS:
            rows.append({
                "family": "Within-project", "comparison": "Across visits", "project": project, "population": cell_type,
                **adjusted_response_difference(subset[cell_type]),
            })

    responses = averages.index.get_level_values("response")
    for cell_type in POPULATIONS:
        responders = averages.loc[responses == "yes", cell_type].dropna()
        nonresponders = averages.loc[responses == "no", cell_type].dropna()
        p_value = np.nan
        if len(responders) >= 2 and len(nonresponders) >= 2:
            p_value = ttest_ind(responders, nonresponders, equal_var=False).pvalue
        rows.append({
            "family": "Welch", "comparison": "Across visits", "project": "All", "population": cell_type,
            "responders": len(responders), "nonresponders": len(nonresponders),
            "responder_mean": responders.mean(), "nonresponder_mean": nonresponders.mean(), "p_value": p_value,
        })
    return adjust_families(rows)


def composition_coordinates(counts):
    """Transform positive compositions into orthonormal Helmert log-ratio coordinates."""
    values = counts.to_numpy(dtype=float)
    values = np.log(np.where(values > 0, values, np.nan))
    return pd.DataFrame(values @ helmert(len(POPULATIONS)).T, index=counts.index)


def composition_wald(coordinates):
    values = coordinates.dropna()
    if values.empty:
        return np.nan, np.nan
    design = response_design(values.index.to_frame(index=False))
    if len(values) <= design.shape[1] or np.linalg.matrix_rank(design) < design.shape[1]:
        return np.nan, np.nan
    inverse = np.linalg.pinv(design)
    leverage = (design * inverse.T).sum(axis=1)
    if np.any(np.isclose(leverage, 1)):
        return np.nan, np.nan
    coefficients = inverse @ values.to_numpy()
    residuals = values.to_numpy() - design @ coefficients
    influence = residuals * (inverse[1] / (1 - leverage))[:, None]
    covariance = influence.T @ influence
    if np.linalg.matrix_rank(covariance) < values.shape[1]:
        return np.nan, np.nan
    estimate = coefficients[1]
    statistic = estimate @ np.linalg.solve(covariance, estimate)
    return statistic, chi2.sf(statistic, values.shape[1])


def composition_tests(count_profiles):
    coordinates = pd.concat({visit: composition_coordinates(count_profiles[visit]) for visit in VISITS}, axis=1)
    contrasts = {**visit_contrasts(coordinates), "Across visits": average_visits(coordinates)}
    rows = []
    for window, values in contrasts.items():
        statistic, p_value = composition_wald(values)
        rows.append({
            "family": "Composition", "comparison": window, "subjects": len(values.dropna()),
            "wald_statistic": statistic, "p_value": p_value,
        })
    return adjust_families(rows)


def baseline_count_checks(count_profiles, samples, summary):
    counts = count_profiles[0]
    rows = [
        {"family": "Cell types", "population": cell_type, **adjusted_response_difference(counts[cell_type])}
        for cell_type in POPULATIONS
    ]
    totals = counts.sum(axis=1, min_count=len(POPULATIONS))
    for project, subset in totals.groupby(level="project"):
        rows.append({
            "family": "Target projects", "project": project, "population": "Total",
            **adjusted_response_difference(subset),
        })

    sample_totals = summary[["sample", "total_count"]].drop_duplicates("sample")
    baseline = samples.loc[
        samples["time_from_treatment_start"].eq(0) & samples["response"].isin(["yes", "no"])
        & samples["treatment"].ne("none")
    ].merge(sample_totals, on="sample", validate="one_to_one")
    subjects = baseline.groupby([*SUBJECT_PROFILE_KEYS, "condition", "treatment"])["total_count"].mean()
    for (project, condition, treatment), subset in subjects.groupby(level=["project", "condition", "treatment"]):
        rows.append({
            "family": "Treated cohorts", "project": project, "condition": condition, "treatment": treatment,
            "population": "Total", **adjusted_response_difference(subset),
        })
    return adjust_families(rows)


def total_count_correlations(visit_totals):
    return pd.DataFrame([
        {"first_visit": first, "second_visit": second, "pearson_r": visit_totals[first].corr(visit_totals[second])}
        for first, second in combinations(VISITS, 2)
    ])


def permutation_checks(percentages, counts, *, draws=PERMUTATION_DRAWS):
    """Shuffle null-model residuals within project and sex, using two-sided HC3 t statistics."""
    labels = ["Baseline percentage", "Across-visit percentage", "Baseline count", "Baseline total"]
    total = counts[0].sum(axis=1, min_count=len(POPULATIONS)).rename("Total")
    profiles = pd.concat([percentages[0], average_visits(percentages), counts[0], total], axis=1, keys=labels)
    columns = ["family", "comparison", "population", "subjects", "permutations", "exceedances", "p_value", "holm_p_value"]
    profiles = profiles.dropna()
    if profiles.empty:
        return pd.DataFrame(columns=columns)
    subjects = profiles.index.to_frame(index=False)
    design = response_design(subjects)
    if len(profiles) <= design.shape[1] or np.linalg.matrix_rank(design) < design.shape[1]:
        return pd.DataFrame(columns=columns)
    null_basis, _ = np.linalg.qr(np.delete(design, 1, axis=1), mode="reduced")
    full_basis, triangle = np.linalg.qr(design, mode="reduced")
    weights = np.linalg.solve(triangle, full_basis.T)[1]
    leverage = (full_basis**2).sum(axis=1)
    if np.any(np.isclose(leverage, 1)):
        return pd.DataFrame(columns=columns)
    squared_weights = (weights / (1 - leverage))**2

    def statistic(values):
        residuals = values - full_basis @ (full_basis.T @ values)
        denominator = np.sqrt(squared_weights @ (residuals**2))
        return np.divide(weights @ values, denominator, out=np.full_like(denominator, np.nan), where=denominator > 0)

    observed = np.abs(statistic(profiles.to_numpy()))
    null_values = profiles.to_numpy() - null_basis @ (null_basis.T @ profiles.to_numpy())
    blocks = list(subjects.groupby(["project", "sex"]).indices.values())
    exceedances = np.zeros(profiles.shape[1], dtype=int)
    rng = np.random.default_rng(PERMUTATION_SEED)
    for start in range(0, draws, 128):
        size = min(128, draws - start)
        order = np.empty((size, len(subjects)), dtype=int)
        for block in blocks:
            order[:, block] = rng.permuted(np.broadcast_to(block, (size, len(block))), axis=1)
        shuffled = null_values[order].transpose(1, 0, 2).reshape(len(subjects), -1)
        simulated = np.abs(statistic(shuffled).reshape(size, profiles.shape[1]))
        exceedances += (simulated >= observed).sum(axis=0)

    rows = []
    for index, (comparison, cell_type) in enumerate(profiles.columns):
        family = "Percentages" if comparison in labels[:2] else comparison
        rows.append({
            "family": family, "comparison": comparison, "population": cell_type, "subjects": len(subjects),
            "permutations": draws, "exceedances": exceedances[index],
            "p_value": (exceedances[index] + 1) / (draws + 1) if np.isfinite(observed[index]) else np.nan,
        })
    return adjust_families(rows)[columns]
