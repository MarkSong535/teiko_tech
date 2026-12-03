"""Exploratory baseline prediction with whole projects held out."""

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata

from .exploratory import composition_coordinates

BOOTSTRAP_SEED = 24019
BOOTSTRAP_DRAWS = 4_000
PENALTY_STRENGTH = 1.0


def logistic_predictions(features, outcomes, train):
    """Standardize on the training project and fit an L2-penalized logistic model."""
    center = features[train].mean(axis=0)
    scale = features[train].std(axis=0)
    standardized = (features - center) / np.where(scale > 0, scale, 1)
    design = np.column_stack((np.ones(len(outcomes)), standardized))
    training, observed = design[train], outcomes[train]

    def objective(coefficients):
        logits = training @ coefficients
        penalty = np.r_[0.0, coefficients[1:]] * PENALTY_STRENGTH
        loss = (np.logaddexp(0, logits) - observed * logits).sum() + 0.5 * (coefficients @ penalty)
        gradient = training.T @ (expit(logits) - observed) + penalty
        return loss, gradient

    fit = minimize(
        objective, np.zeros(design.shape[1]), method="L-BFGS-B", jac=True,
        options={"ftol": 1e-13, "gtol": 1e-10},
    )
    if not fit.success:
        raise RuntimeError(f"Baseline logistic fit failed to converge: {fit.message}")
    return expit(design[~train] @ fit.x)


def auroc(scores, observed):
    """Return the probability of ranking a responder higher, with half credit for ties."""
    ranks = rankdata(scores, axis=-1)
    positives = observed.sum()
    negatives = len(observed) - positives
    return (ranks[..., observed].sum(axis=-1) - positives * (positives + 1) / 2) / (positives * negatives)


def evaluate_baseline_prediction(counts, *, draws=BOOTSTRAP_DRAWS):
    """Score each eligible subject once and bootstrap the fixed held-out predictions."""
    composition = composition_coordinates(counts).dropna()
    counts = counts.loc[composition.index]
    subjects = counts.index.to_frame(index=False)
    membership = subjects["project"].to_numpy()
    observed = subjects["response"].eq("yes").to_numpy()
    folds = {project: membership == project for project in subjects["project"].unique()}
    performance_columns = ["predictors", "held_out_project", "subjects", "auroc", "ci_lower", "ci_upper", "brier"]
    contrast_columns = ["comparison", "auroc_difference", "ci_lower", "ci_upper"]
    if len(folds) < 2 or any(len(np.unique(observed[fold])) < 2 for fold in folds.values()):
        return pd.DataFrame(columns=performance_columns), pd.DataFrame(columns=contrast_columns)

    demographics = np.column_stack((subjects["age"], pd.get_dummies(subjects["sex"], drop_first=True, dtype=float)))
    coordinates = composition.to_numpy()
    total = counts.sum(axis=1).to_numpy()[:, None]
    features = {
        "Training prevalence": None,
        "Age and sex": demographics,
        "Relative composition": coordinates,
        "Age, sex, and composition": np.column_stack((demographics, coordinates)),
        "Total count": total,
        "Age, sex, composition, and total count": np.column_stack((demographics, coordinates, total)),
        "CD4 share": counts[["cd4_t_cell"]].to_numpy() / total,
    }
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    strata = [np.flatnonzero(fold & (observed == response)) for fold in folds.values() for response in (False, True)]
    resamples = np.concatenate([rng.choice(group, size=(draws, len(group))) for group in strata], axis=1)
    bootstrap_observed = observed[resamples[0]]
    rows, bootstrap = [], {}
    for name, measurements in features.items():
        scores = np.empty(len(observed))
        for project, fold in folds.items():
            train = ~fold
            scores[fold] = (
                observed[train].mean() if measurements is None else logistic_predictions(measurements, observed, train)
            )
            rows.append({
                "predictors": name, "held_out_project": project, "subjects": fold.sum(),
                "auroc": auroc(scores[fold], observed[fold]), "brier": ((scores[fold] - observed[fold])**2).mean(),
            })

        bootstrap[name] = auroc(scores[resamples], bootstrap_observed)
        lower, upper = np.quantile(bootstrap[name], [0.025, 0.975])
        rows.append({
            "predictors": name, "held_out_project": "Pooled", "subjects": len(observed),
            "auroc": auroc(scores, observed), "ci_lower": lower, "ci_upper": upper,
            "brier": ((scores - observed)**2).mean(),
        })

    performance = pd.DataFrame(rows, columns=performance_columns)
    pooled = performance.loc[performance["held_out_project"].eq("Pooled")].set_index("predictors")["auroc"]
    contrasts = []
    for first, second in (("Total count", "Age and sex"), ("Age, sex, composition, and total count", "Total count")):
        lower, upper = np.quantile(bootstrap[first] - bootstrap[second], [0.025, 0.975])
        contrasts.append({
            "comparison": f"{first} minus {second}", "auroc_difference": pooled[first] - pooled[second],
            "ci_lower": lower, "ci_upper": upper,
        })
    return performance, pd.DataFrame(contrasts, columns=contrast_columns)
