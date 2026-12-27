"""Evaluation metrics and fast stratified nonparametric bootstrap CIs (Phase 4).

Handles binary classification metrics cleanly alongside explicit edge cases:
  - Single-class test folds (e.g. negative_only_specificity where test_pos == 0):
    ROC-AUC and PR-AUC are undefined (None) while specificity, FPR, and mean
    predicted probability remain exact and well-defined.
  - Uses exact, tie-safe NumPy/SciPy implementations mathematically equivalent
    to scikit-learn's roc_auc_score, average_precision_score, matthews_corrcoef,
    f1_score(average='macro'), balanced_accuracy_score, and brier_score_loss
    (verified to <1e-12 in unit tests), making 2,000-replicate stratified
    bootstrap CIs ~100x faster across all protocols and models.
"""

from __future__ import annotations

import math
from typing import Sequence

import numpy as np
from scipy.stats import rankdata

METRIC_KEYS: tuple[str, ...] = (
    "pr_auc",
    "roc_auc",
    "mcc",
    "macro_f1",
    "balanced_accuracy",
    "brier_score",
    "specificity",
    "fpr",
    "sensitivity",
    "precision",
)


def _safe_float(val: float | None) -> float | None:
    if val is None:
        return None
    f = float(val)
    return None if (math.isnan(f) or math.isinf(f)) else f


def _exact_roc_auc(yt: np.ndarray, yp: np.ndarray, n_pos: int, n_neg: int) -> float:
    """Exact tie-aware Mann-Whitney U ROC-AUC matching sklearn.metrics.roc_auc_score."""
    ranks = rankdata(yp, method="average")
    pos_rank_sum = float(np.sum(ranks[yt == 1]))
    return (pos_rank_sum - (n_pos * (n_pos + 1)) / 2.0) / float(n_pos * n_neg)


def _exact_pr_auc(yt: np.ndarray, yp: np.ndarray, n_pos: int) -> float:
    """Exact tie-aware Average Precision matching sklearn.metrics.average_precision_score."""
    order = np.argsort(-yp, kind="mergesort")
    yp_s = yp[order]
    yt_s = yt[order]
    distinct = np.flatnonzero(np.diff(yp_s))
    threshold_idxs = np.r_[distinct, len(yt_s) - 1]
    tps = np.cumsum(yt_s)[threshold_idxs].astype(np.float64)
    totals = (threshold_idxs + 1).astype(np.float64)
    prec = tps / totals
    rec = tps / float(n_pos)
    rec_deltas = np.diff(np.r_[0.0, rec])
    return float(np.sum(rec_deltas * prec))


def _compute_metrics_unchecked(
    yt: np.ndarray, yp: np.ndarray, threshold: float
) -> dict[str, float | int | None]:
    """Fast exact core metric computation assuming validated 1-D arrays."""
    y_pred = yp >= threshold
    pos_mask = yt == 1
    neg_mask = ~pos_mask

    n_total = int(len(yt))
    n_pos = int(np.sum(pos_mask))
    n_neg = n_total - n_pos

    tp = int(np.sum(pos_mask & y_pred))
    fn = n_pos - tp
    fp = int(np.sum(neg_mask & y_pred))
    tn = n_neg - fp

    specificity = _safe_float(tn / n_neg) if n_neg > 0 else None
    fpr = _safe_float(fp / n_neg) if n_neg > 0 else None
    sensitivity = _safe_float(tp / n_pos) if n_pos > 0 else None
    brier = _safe_float(float(np.mean((yp - yt) ** 2)))
    mean_prob = _safe_float(float(np.mean(yp)))

    if n_pos > 0 and n_neg > 0:
        pr_auc = _safe_float(_exact_pr_auc(yt, yp, n_pos))
        roc_auc = _safe_float(_exact_roc_auc(yt, yp, n_pos, n_neg))

        mcc_denom = math.sqrt(float((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)))
        mcc = _safe_float((tp * tn - fp * fn) / mcc_denom) if mcc_denom > 0.0 else 0.0

        f1_pos_d = 2 * tp + fp + fn
        f1_neg_d = 2 * tn + fn + fp
        f1_pos = (2.0 * tp / f1_pos_d) if f1_pos_d > 0 else 0.0
        f1_neg = (2.0 * tn / f1_neg_d) if f1_neg_d > 0 else 0.0
        macro_f1 = _safe_float(0.5 * (f1_pos + f1_neg))

        bal_acc = _safe_float(0.5 * ((tp / n_pos) + (tn / n_neg)))
        prec = _safe_float(tp / (tp + fp)) if (tp + fp) > 0 else 0.0
        sens = sensitivity
    else:
        pr_auc = None
        roc_auc = None
        mcc = None
        macro_f1 = None
        bal_acc = None
        prec = None
        sens = sensitivity

    return {
        "n_samples": n_total,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "tp": tp,
        "tn": tn,
        "fp": fp,
        "fn": fn,
        "pr_auc": pr_auc,
        "roc_auc": roc_auc,
        "mcc": mcc,
        "macro_f1": macro_f1,
        "balanced_accuracy": bal_acc,
        "brier_score": brier,
        "specificity": specificity,
        "fpr": fpr,
        "sensitivity": sens,
        "precision": prec,
        "mean_pred_prob": mean_prob,
    }


def compute_binary_metrics(
    y_true: Sequence[int] | np.ndarray,
    y_prob: Sequence[float] | np.ndarray,
    threshold: float = 0.5,
) -> dict[str, float | int | None]:
    """Compute canonical binary classification and specificity metrics."""
    yt = np.asarray(y_true, dtype=np.int64)
    yp = np.asarray(y_prob, dtype=np.float64)
    if yt.ndim != 1 or yp.ndim != 1 or len(yt) != len(yp):
        raise ValueError("y_true and y_prob must be 1-D arrays of identical length.")
    if len(yt) == 0:
        raise ValueError("Cannot compute metrics on empty arrays.")
    if np.any(np.isnan(yp)) or np.any(np.isinf(yp)):
        raise ValueError("y_prob contains NaN or Inf values.")
    if np.any((yp < 0.0) | (yp > 1.0)):
        raise ValueError("y_prob values must lie within [0.0, 1.0].")
    if not set(np.unique(yt).tolist()).issubset({0, 1}):
        raise ValueError(f"y_true must contain only 0 and 1; got {np.unique(yt).tolist()}")
    return _compute_metrics_unchecked(yt, yp, threshold)


def stratified_bootstrap_ci(
    y_true: Sequence[int] | np.ndarray,
    y_prob: Sequence[float] | np.ndarray,
    *,
    threshold: float = 0.5,
    n_resamples: int = 2000,
    confidence_level: float = 0.95,
    seed: int = 20261226,
) -> dict[str, dict[str, float | None]]:
    """Compute stratified nonparametric percentile bootstrap CIs for all metrics.

    Resamples positive indices and negative indices independently with replacement
    to preserve exact class counts in every bootstrap replicate.
    """
    yt = np.asarray(y_true, dtype=np.int64)
    yp = np.asarray(y_prob, dtype=np.float64)
    point = compute_binary_metrics(yt, yp, threshold=threshold)

    pos_idx = np.flatnonzero(yt == 1)
    neg_idx = np.flatnonzero(yt == 0)
    n_pos = len(pos_idx)
    n_neg = len(neg_idx)
    alpha = (1.0 - confidence_level) / 2.0
    q_low, q_high = 100.0 * alpha, 100.0 * (1.0 - alpha)

    rng = np.random.default_rng(seed)
    samples: dict[str, list[float]] = {k: [] for k in METRIC_KEYS}

    pos_draws = (
        rng.choice(pos_idx, size=(n_resamples, n_pos), replace=True)
        if n_pos > 0
        else None
    )
    neg_draws = (
        rng.choice(neg_idx, size=(n_resamples, n_neg), replace=True)
        if n_neg > 0
        else None
    )

    for i in range(n_resamples):
        if pos_draws is not None and neg_draws is not None:
            idx = np.concatenate((pos_draws[i], neg_draws[i]))
        elif pos_draws is not None:
            idx = pos_draws[i]
        else:
            idx = neg_draws[i]
        m = _compute_metrics_unchecked(yt[idx], yp[idx], threshold)
        for k in METRIC_KEYS:
            val = m[k]
            if val is not None:
                samples[k].append(float(val))

    out: dict[str, dict[str, float | None]] = {}
    for k in METRIC_KEYS:
        vals = samples[k]
        if vals:
            arr = np.asarray(vals, dtype=np.float64)
            out[k] = {
                "point": _safe_float(point[k]) if isinstance(point[k], (int, float)) else None,
                "ci_low": _safe_float(float(np.percentile(arr, q_low))),
                "ci_high": _safe_float(float(np.percentile(arr, q_high))),
                "boot_sd": _safe_float(float(np.std(arr, ddof=1))) if len(arr) > 1 else 0.0,
            }
        else:
            out[k] = {"point": None, "ci_low": None, "ci_high": None, "boot_sd": None}
    return out


def format_metric(val: float | None, digits: int = 6) -> str:
    """Format numeric metric for canonical CSV output, preserving empty string for undefined."""
    if val is None:
        return ""
    return f"{float(val):.{digits}f}"
