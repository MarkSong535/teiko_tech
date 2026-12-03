"""Change over the treatment period, and what repeat draws add to prediction."""

from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import f
from statsmodels.regression.linear_model import OLS

from .analysis import ALPHA, SUBJECT_PROFILE_KEYS, VISITS, adjust_families, subject_visit_totals
from .database import POPULATIONS
from .exploratory import composition_coordinates, visit_profiles
from .prediction import auroc, logistic_predictions

TIME_SCALE = 14.0                                  # one design unit is the full treatment period
VISIT_PAIRS = tuple(combinations(VISITS, 2))
REPLICATE_SEED = 24019
REPLICATE_DRAWS = 4_000
TREND_FAMILY = "Change over the treatment period"
INTERACTION_FAMILY = "Extra change in responders"
BASELINE_PREDICTORS = "Baseline total count"
SINGLE_VISIT = {visit: f"Total count at visit {visit}" for visit in VISITS[1:]}
AVERAGE_TWO = f"Mean of visits {VISITS[0]} and {VISITS[1]}"
AVERAGE_ALL = f"Mean of visits {VISITS[0]}, {VISITS[1]}, and {VISITS[2]}"
MODEL_TWO = f"Model on visits {VISITS[0]} and {VISITS[1]}"
MODEL_ALL = f"Model on visits {VISITS[0]}, {VISITS[1]}, and {VISITS[2]}"
TOTAL_CHANGE_TWO = f"Change in total, visit {VISITS[0]} to {VISITS[1]}"
TOTAL_CHANGE_ALL = f"Change in total, visit {VISITS[0]} to {VISITS[2]}"
BASELINE_COMPOSITION = "Baseline composition"
COMPOSITION_CHANGE = f"Change in composition, visit {VISITS[0]} to {VISITS[1]}"
TREND_COLUMNS = [
    "contrast", "outcome", "unit", "subjects", "observations",
    "slope_per_14_days", "ci_lower", "ci_upper", "p_value", "holm_p_value",
]
CONSISTENCY_COLUMNS = [
    "outcome", "unit", "subjects", "responder_minus_nonresponder_at_baseline",
    "subject_sd", "subject_sd_upper_95", "within_visit_sd", "intraclass_correlation",
    *[f"test_retest_r_visit_{first}_{second}" for first, second in VISIT_PAIRS],
]
REPLICATE_COLUMNS = [
    "predictors", "measured_at", "held_out_project", "subjects", "auroc", "ci_lower", "ci_upper", "brier",
    "gain_vs_baseline_auroc", "gain_ci_lower", "gain_ci_upper",
]
TOTAL_OUTCOME = "total_count"
OUTCOMES = [(population, "percentage points") for population in POPULATIONS] + [
    (TOTAL_OUTCOME, "measured cells")
]


def subject_visit_panel(responses):
    """One row per subject and visit, with the measured value for every population and the sample total."""
    percentages = visit_profiles(responses, "percentage")
    counts = visit_profiles(responses, "count")
    totals = subject_visit_totals(responses)
    frames = []
    for visit in VISITS:
        frame = percentages[visit].copy()
        for population in POPULATIONS:
            frame[f"{population}_count"] = counts[visit][population]
        frame["total_count"] = totals[visit]
        frame["time_from_treatment_start"] = visit
        frames.append(frame.reset_index())
    panel = pd.concat(frames, ignore_index=True)
    return panel.sort_values([*SUBJECT_PROFILE_KEYS, "time_from_treatment_start"]).reset_index(drop=True)


def trend_design(observations, *, interaction):
    """Intercept, time, and the shared covariates, plus arm and arm-by-time when asked for."""
    elapsed = observations["time_from_treatment_start"].to_numpy(dtype=float) / TIME_SCALE
    age = observations["age"].to_numpy(dtype=float)
    blocks = [np.ones(len(observations)), elapsed]
    terms = ["intercept", "time"]
    if interaction:
        responded = observations["response"].eq("yes").to_numpy(dtype=float)
        blocks.append(responded)
        blocks.append(elapsed * responded)
        terms += ["response", "time by response"]
    blocks.append(age - age.mean())
    categories = pd.get_dummies(observations[["project", "sex"]], drop_first=True, dtype=float)
    blocks.extend(categories[column].to_numpy(dtype=float) for column in categories.columns)
    terms += ["age", *categories.columns]
    return np.column_stack(blocks), terms


def _slope_contrast(panel, column, *, interaction):
    observations = panel.loc[panel[column].notna()]
    subject_ids = pd.MultiIndex.from_frame(observations[["project", "subject"]]).to_numpy()
    clusters, subjects = pd.factorize(subject_ids)
    empty = {
        "subjects": len(subjects), "observations": len(observations),
        "slope_per_14_days": np.nan, "ci_lower": np.nan, "ci_upper": np.nan, "p_value": np.nan,
    }
    if len(subjects) < 2:
        return empty
    design, terms = trend_design(observations, interaction=interaction)
    fitted = OLS(observations[column].to_numpy(dtype=float), design).fit()
    if fitted.model.rank < design.shape[1] or fitted.df_resid <= 0:
        return empty
    robust = fitted.get_robustcov_results(cov_type="cluster", groups=clusters, use_t=True)
    term = terms.index("time by response" if interaction else "time")
    if not np.isfinite(robust.bse[term]) or robust.bse[term] == 0:
        return empty
    lower, upper = robust.conf_int(alpha=ALPHA)[term]
    return {
        **empty, "slope_per_14_days": robust.params[term], "ci_lower": lower, "ci_upper": upper,
        "p_value": robust.pvalues[term],
    }


def visit_trends(panel):
    """Mean change per 14 days across the panel, and the extra change in responders.

    Percentages are already in percentage points, so a slope is a change over the
    full 14-day period. Both contrasts adjust for age, sex, and project, and each
    family covers the five populations plus the measured total.
    """
    rows = []
    for contrast, interaction in ((TREND_FAMILY, False), (INTERACTION_FAMILY, True)):
        for outcome, unit in OUTCOMES:
            rows.append({
                "contrast": contrast, "family": contrast, "outcome": outcome, "unit": unit,
                **_slope_contrast(panel, outcome, interaction=interaction),
            })
    return adjust_families(rows)[TREND_COLUMNS]


def _subject_sd_bound(between, within, subjects, replicates):
    """One-sided 95% upper bound on the subject-level SD in a balanced one-way layout.

    The between and within mean squares are independent chi-square estimates, so their ratio
    bounds 1 + k * subject variance / within variance from above. The bound equals the point
    estimate when subject-level spread is genuinely large.
    """
    if within <= 0 or subjects < 2:
        return np.nan
    ratio = replicates * between / within          # between is the variance of subject means
    lower_limit = f.ppf(ALPHA, subjects - 1, subjects * (replicates - 1))
    variance = max((ratio / lower_limit - 1) * within / replicates, 0.0)
    return np.sqrt(variance)


def visit_consistency(panel):
    """Subject-level spread and test-retest correlation, after arm means at each visit are removed.

    Removing the arm mean at each visit leaves subject and measurement variation,
    so the intraclass correlation answers whether a subject keeps their own level
    rather than whether the two arms differ.
    """
    rows = []
    for outcome, unit in OUTCOMES:
        wide = panel.pivot_table(
            index=["project", "subject", "response"], columns="time_from_treatment_start", values=outcome,
        ).reindex(columns=VISITS)
        usable = wide.dropna()
        centered = usable - usable.groupby("response").transform("mean")
        values = centered[list(VISITS)].to_numpy(dtype=float)
        replicate = len(VISITS)
        subject_means = values.mean(axis=1, keepdims=True)
        between = (subject_means**2).sum() / max(len(values) - 1, 1)
        within = np.nan
        if len(values):
            within = ((values - subject_means)**2).sum() / (len(values) * (replicate - 1))
        subject_variance = max(between - within / replicate, 0.0)
        arm_gap = np.nan
        if {"yes", "no"} <= set(usable.index.get_level_values("response")):
            responders = usable.xs("yes", level="response")[VISITS[0]].mean()
            nonresponders = usable.xs("no", level="response")[VISITS[0]].mean()
            arm_gap = responders - nonresponders
        rows.append({
            "outcome": outcome, "unit": unit, "subjects": len(usable),
            "responder_minus_nonresponder_at_baseline": arm_gap,
            "subject_sd": np.sqrt(subject_variance),
            "subject_sd_upper_95": _subject_sd_bound(between, within, len(usable), replicate),
            "within_visit_sd": np.sqrt(within),
            "intraclass_correlation": subject_variance / (subject_variance + (replicate - 1) / replicate * within)
            if within > 0 else np.nan,
            **{
                f"test_retest_r_visit_{first}_{second}": centered[first].corr(centered[second])
                if len(centered) > 1 else np.nan
                for first, second in VISIT_PAIRS
            },
        })
    return pd.DataFrame(rows, columns=CONSISTENCY_COLUMNS)


def _subject_measurements(responses):
    """Per-subject counts and totals at every visit, keeping complete profiles only."""
    counts = visit_profiles(responses, "count")
    coordinates = pd.concat({visit: composition_coordinates(counts[visit]) for visit in VISITS}, axis=1)
    totals = subject_visit_totals(responses)
    usable = counts.notna().all(axis=1) & totals.notna().all(axis=1) & coordinates.notna().all(axis=1)
    return totals[usable], coordinates[usable]


def evaluate_replicate_prediction(responses, *, draws=REPLICATE_DRAWS):
    """Score total count measured once and averaged over visits, with each project held out.

    Later visits fall during treatment, so their scores describe monitoring rather
    than baseline triage; the `measured_at` column names the latest visit used. The
    gain column compares each predictor with the visit-0 total on the same subjects.
    """
    totals, coordinates = _subject_measurements(responses)
    subjects = totals.index.to_frame(index=False)
    membership = subjects["project"].to_numpy()
    observed = subjects["response"].eq("yes").to_numpy()
    folds = {project: membership == project for project in subjects["project"].unique()}
    if len(folds) < 2 or any(len(np.unique(observed[fold])) < 2 for fold in folds.values()):
        return pd.DataFrame(columns=REPLICATE_COLUMNS)

    def stack(*visits):
        return np.column_stack([totals[visit].to_numpy(dtype=float) for visit in visits])
    features = {
        BASELINE_PREDICTORS: (stack(VISITS[0]), VISITS[0]),
        SINGLE_VISIT[VISITS[1]]: (stack(VISITS[1]), VISITS[1]),
        SINGLE_VISIT[VISITS[2]]: (stack(VISITS[2]), VISITS[2]),
        AVERAGE_TWO: (stack(VISITS[0], VISITS[1]).mean(axis=1)[:, None], VISITS[1]),
        AVERAGE_ALL: (stack(*VISITS).mean(axis=1)[:, None], VISITS[2]),
        MODEL_TWO: (stack(VISITS[0], VISITS[1]), VISITS[1]),
        MODEL_ALL: (stack(*VISITS), VISITS[2]),
        TOTAL_CHANGE_TWO: ((totals[VISITS[1]] - totals[VISITS[0]]).to_numpy(dtype=float)[:, None], VISITS[1]),
        TOTAL_CHANGE_ALL: ((totals[VISITS[2]] - totals[VISITS[0]]).to_numpy(dtype=float)[:, None], VISITS[2]),
        BASELINE_COMPOSITION: (coordinates[VISITS[0]].to_numpy(dtype=float), VISITS[0]),
        COMPOSITION_CHANGE: ((coordinates[VISITS[1]] - coordinates[VISITS[0]]).to_numpy(dtype=float), VISITS[1]),
    }

    rng = np.random.default_rng(REPLICATE_SEED)
    strata = [np.flatnonzero(fold & (observed == response)) for fold in folds.values() for response in (False, True)]
    resamples = np.concatenate([rng.choice(group, size=(draws, len(group))) for group in strata], axis=1)
    bootstrap_observed = observed[resamples[0]]

    reference = BASELINE_PREDICTORS
    scores_by_predictor, measured_at_by_predictor, rows = {}, {}, []
    for name, (measurements, measured_at) in features.items():
        scores = np.empty(len(observed))
        for project, fold in folds.items():
            train = ~fold
            scores[fold] = logistic_predictions(measurements, observed, train)
            rows.append({
                "predictors": name, "measured_at": measured_at, "held_out_project": project,
                "subjects": int(fold.sum()), "auroc": auroc(scores[fold], observed[fold]),
                "brier": ((scores[fold] - observed[fold])**2).mean(),
            })
        scores_by_predictor[name] = scores
        measured_at_by_predictor[name] = measured_at

    scores = scores_by_predictor[reference]
    reference_auc = auroc(scores, observed)
    reference_draws = auroc(scores[resamples], bootstrap_observed)
    for name in features:
        scores = scores_by_predictor[name]
        observed_auc = auroc(scores, observed)
        draws_auc = auroc(scores[resamples], bootstrap_observed)
        lower, upper = np.quantile(draws_auc, [0.025, 0.975])
        gain = draws_auc - reference_draws
        gain_lower, gain_upper = np.quantile(gain, [0.025, 0.975])
        same = name == reference
        rows.append({
            "predictors": name, "measured_at": measured_at_by_predictor[name], "held_out_project": "Pooled",
            "subjects": len(observed), "auroc": observed_auc, "ci_lower": lower, "ci_upper": upper,
            "brier": ((scores - observed)**2).mean(),
            "gain_vs_baseline_auroc": 0.0 if same else observed_auc - reference_auc,
            "gain_ci_lower": np.nan if same else gain_lower,
            "gain_ci_upper": np.nan if same else gain_upper,
        })
    return pd.DataFrame(rows, columns=REPLICATE_COLUMNS)


def arm_visit_means(panel):
    """Mean value per arm and visit in long form, the series behind the trend lines."""
    means = (
        panel.groupby(["response", "time_from_treatment_start"])[[column for column, _ in OUTCOMES]]
        .mean().reset_index()
        .melt(id_vars=["response", "time_from_treatment_start"], var_name="outcome", value_name="value")
    )
    return means.sort_values(["outcome", "response", "time_from_treatment_start"]).reset_index(drop=True)
