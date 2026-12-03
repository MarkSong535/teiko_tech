"""Pairwise baseline relationships among the five PBMC populations."""

from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from .analysis import GROUP_LABELS, holm_adjust
from .database import POPULATIONS

SPEARMAN_COUNTS = "Spearman ρ of measured counts"
SPEARMAN_PERCENTAGES = "Spearman ρ of percentages"
LOG_RATIO_SD = "σ of log count ratios"
METRICS = (LOG_RATIO_SD, SPEARMAN_COUNTS, SPEARMAN_PERCENTAGES)
RESPONSE_GROUPS = {"all": "All subjects", **GROUP_LABELS}

BALANCES = {
    "CD4 / CD8 T cells": ("cd4_t_cell", ("cd8_t_cell",)),
    "NK / CD8 T cells": ("nk_cell", ("cd8_t_cell",)),
    "Monocytes / measured lymphocytes": ("monocyte", ("b_cell", "cd4_t_cell", "cd8_t_cell", "nk_cell")),
}


def baseline_counts(responses):
    """One baseline count vector per subject, with replicate samples averaged."""
    baseline = responses.loc[responses["time_from_treatment_start"].eq(0)]
    counts = baseline.pivot_table(
        index=["project", "subject", "response"], columns="population", values="count", aggfunc="mean"
    )
    return counts.reindex(columns=POPULATIONS).dropna()


def population_associations(counts):
    """All ten population pairs, overall and split by response group."""
    rows = []
    responses = counts.index.get_level_values("response")
    for response in RESPONSE_GROUPS:
        group = counts if response == "all" else counts.loc[responses == response]
        positive_totals = group.sum(axis=1).where(lambda totals: totals.gt(0))
        percentages = group.div(positive_totals, axis=0) * 100
        logs = np.log(group.where(group.gt(0)))
        raw_correlations = group.corr(method="spearman")
        percentage_correlations = percentages.corr(method="spearman")
        for first, second in combinations(POPULATIONS, 2):
            log_ratio = logs[first] - logs[second]
            for metric, value, subjects in (
                (LOG_RATIO_SD, log_ratio.std(), log_ratio.count()),
                (SPEARMAN_COUNTS, raw_correlations.loc[first, second], len(group)),
                (SPEARMAN_PERCENTAGES, percentage_correlations.loc[first, second], positive_totals.count()),
            ):
                rows.append({
                    "response": response, "population_1": first, "population_2": second,
                    "metric": metric, "value": value, "subjects": subjects,
                })
    return pd.DataFrame(rows)


def compare_baseline_ratios(counts):
    """Compare three immune-cell ratios between responders and non-responders."""
    rows = []
    responses = counts.index.get_level_values("response")
    for label, (numerator, denominator) in BALANCES.items():
        totals = counts[list(denominator)].sum(axis=1)
        ratios = counts[numerator].div(totals.where(totals.gt(0)))
        responders = ratios[responses == "yes"].dropna()
        nonresponders = ratios[responses == "no"].dropna()
        p_value = rank_biserial = np.nan
        if len(responders) and len(nonresponders):
            u, p_value = mannwhitneyu(responders, nonresponders, alternative="two-sided")
            rank_biserial = 2 * u / (len(responders) * len(nonresponders)) - 1
        rows.append({
            "ratio": label, "responders": len(responders), "nonresponders": len(nonresponders),
            "responder_median": responders.median(), "nonresponder_median": nonresponders.median(),
            "rank_biserial": rank_biserial, "p_value": p_value,
        })
    results = pd.DataFrame(rows)
    p_values = results["p_value"]
    results["holm_p_value"] = pd.Series(holm_adjust(p_values.fillna(1))).where(p_values.notna())
    return results
