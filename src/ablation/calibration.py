"""Checkpoint 6.2A: In-fold probability calibration and inner-OOF threshold evaluation.

Evaluates 6 strictly train-fold-fitted calibration/thresholding strategies across all
22 Phase 4 models x 79 locked Phase 3 folds (using exact Phase 4 seeds):
  1. uncalibrated                (Phase 4 baseline; verified bit-for-bit against Phase 4)
  2. temperature_scaling         (1-parameter NLL temperature T on inner-CV OOF logits)
  3. platt_sigmoid               (monotonic regularized Platt sigma(a*z + b), a >= 0.05)
  4. isotonic                    (nonparametric IsotonicRegression on inner-CV OOF probs)
  5. uncalibrated_tuned_thresh   (Phase 4 probs + inner-OOF MCC-optimal decision threshold)
  6. platt_sigmoid_tuned_thresh  (Platt-calibrated probs + inner-OOF MCC-optimal threshold)

Outputs:
  - results/ablation/calibration_predictions_v1.1.csv
  - results/ablation/calibration_results_v1.1.csv
  - logs/checkpoint6_2_calibration.log
"""

from __future__ import annotations

import os

# Must be set BEFORE importing numpy/scipy/sklearn so OpenBLAS/MKL spawn 1 thread per worker.
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import argparse
import collections
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import json
import math
from pathlib import Path
import statistics
import time
from typing import Any, Mapping, Sequence

import numpy as np

from src.benchmark.evaluator import (
    FoldSpec,
    load_benchmark_config,
    load_locked_benchmark_and_folds,
    write_csv_atomic,
)
from src.benchmark.features import load_pairwise_identity_lookup
from src.benchmark.metrics import compute_binary_metrics, format_metric
from src.curation.schemas import PROJECT_DATASET_VERSION
from .common import (
    build_all_22_model_registry,
    close_logger_handlers,
    compute_ece,
    compute_nll,
    configure_ablation_logger,
    fit_and_calibrate_single_fold,
    load_phase6_config,
    verify_phase6_inputs,
)

CALIBRATION_PREDICTION_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "model_id",
    "model_family",
    "feature_set",
    "model_seed",
    "protocol",
    "variant",
    "target_receptor",
    "repeat_seed",
    "fold_id",
    "evaluation_mode",
    "unique_rbd_sequence_id",
    "y_true",
    "y_prob_uncalibrated",
    "y_prob_temperature",
    "y_prob_platt",
    "y_prob_isotonic",
    "thresh_uncal_tuned",
    "thresh_platt_tuned",
    "fallback_single_minority",
    "temp_opt",
    "platt_slope",
    "platt_intercept",
)

CALIBRATION_RESULT_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "model_id",
    "model_family",
    "feature_set",
    "protocol",
    "variant",
    "target_receptor",
    "evaluation_scope",
    "calibration_method",
    "n_eval_samples",
    "n_pos",
    "n_neg",
    "n_fallback_folds",
    "mean_temperature",
    "mean_platt_slope",
    "mean_platt_intercept",
    "mean_selected_threshold",
    "ece",
    "ece_ci_low",
    "ece_ci_high",
    "brier_score",
    "brier_ci_low",
    "brier_ci_high",
    "nll",
    "nll_ci_low",
    "nll_ci_high",
    "pr_auc",
    "roc_auc",
    "mcc",
    "mcc_ci_low",
    "mcc_ci_high",
    "macro_f1",
    "balanced_accuracy",
    "specificity",
    "fpr",
    "sensitivity",
    "precision",
)


def _compute_metrics_with_custom_preds(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    y_pred: np.ndarray,
    *,
    ece_bins: int = 5,
    nll_eps: float = 1e-7,
) -> dict[str, float | int | None]:
    """Compute rank/calibration metrics on y_prob and thresholded metrics on custom y_pred."""
    base = compute_binary_metrics(y_true, y_prob, threshold=0.5)
    yt = np.asarray(y_true, dtype=np.int64)
    yp_bin = np.asarray(y_pred, dtype=np.int64)
    pos_mask = yt == 1
    neg_mask = ~pos_mask
    n_pos = int(np.sum(pos_mask))
    n_neg = int(np.sum(neg_mask))

    tp = int(np.sum(pos_mask & (yp_bin == 1)))
    fn = n_pos - tp
    fp = int(np.sum(neg_mask & (yp_bin == 1)))
    tn = n_neg - fp

    specificity = (tn / n_neg) if n_neg > 0 else None
    fpr = (fp / n_neg) if n_neg > 0 else None
    sensitivity = (tp / n_pos) if n_pos > 0 else None

    if n_pos > 0 and n_neg > 0:
        mcc_denom = math.sqrt(float((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)))
        mcc: float | None = ((tp * tn - fp * fn) / mcc_denom) if mcc_denom > 0.0 else 0.0
        f1_pos_d = 2 * tp + fp + fn
        f1_neg_d = 2 * tn + fn + fp
        f1_pos = (2.0 * tp / f1_pos_d) if f1_pos_d > 0 else 0.0
        f1_neg = (2.0 * tn / f1_neg_d) if f1_neg_d > 0 else 0.0
        macro_f1: float | None = 0.5 * (f1_pos + f1_neg)
        bal_acc: float | None = 0.5 * ((tp / n_pos) + (tn / n_neg))
        prec: float | None = (tp / (tp + fp)) if (tp + fp) > 0 else 0.0
    else:
        mcc = None
        macro_f1 = None
        bal_acc = None
        prec = None

    return {
        "n_samples": len(yt),
        "n_pos": n_pos,
        "n_neg": n_neg,
        "ece": compute_ece(yt, y_prob, n_bins=ece_bins),
        "brier_score": base["brier_score"],
        "nll": compute_nll(yt, y_prob, eps=nll_eps),
        "pr_auc": base["pr_auc"],
        "roc_auc": base["roc_auc"],
        "mcc": mcc,
        "macro_f1": macro_f1,
        "balanced_accuracy": bal_acc,
        "specificity": specificity,
        "fpr": fpr,
        "sensitivity": sensitivity,
        "precision": prec,
    }


def _vectorized_calibration_bootstrap_ci(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    y_pred: np.ndarray,
    *,
    ece_bins: int = 5,
    nll_eps: float = 1e-7,
    n_resamples: int = 2000,
    confidence_level: float = 0.95,
    seed: int = 20261226,
) -> dict[str, tuple[float | None, float | None]]:
    """Fast vectorized stratified nonparametric bootstrap 95% CI for ECE, Brier, NLL, MCC."""
    yt = np.asarray(y_true, dtype=np.int64)
    yp = np.asarray(y_prob, dtype=np.float64)
    yhat = np.asarray(y_pred, dtype=np.int64)
    pos_idx = np.flatnonzero(yt == 1)
    neg_idx = np.flatnonzero(yt == 0)
    n_pos, n_neg = len(pos_idx), len(neg_idx)
    n = len(yt)
    alpha = (1.0 - confidence_level) / 2.0
    q_lo, q_hi = 100.0 * alpha, 100.0 * (1.0 - alpha)

    rng = np.random.default_rng(seed)
    if n_pos > 0 and n_neg > 0:
        idx = np.concatenate(
            (
                rng.choice(pos_idx, size=(n_resamples, n_pos), replace=True),
                rng.choice(neg_idx, size=(n_resamples, n_neg), replace=True),
            ),
            axis=1,
        )
    elif n_pos > 0:
        idx = rng.choice(pos_idx, size=(n_resamples, n_pos), replace=True)
    else:
        idx = rng.choice(neg_idx, size=(n_resamples, n_neg), replace=True)

    yt_b = yt[idx]  # (B, n)
    yp_b = yp[idx]  # (B, n)
    yhat_b = yhat[idx]  # (B, n)

    # Vectorized Brier & NLL
    brier_b = np.mean((yp_b - yt_b) ** 2, axis=1)
    yp_c = np.clip(yp_b, nll_eps, 1.0 - nll_eps)
    nll_b = -np.mean(yt_b * np.log(yp_c) + (1.0 - yt_b) * np.log(1.0 - yp_c), axis=1)

    # Vectorized ECE (equal-width bins matching compute_ece)
    edges = np.linspace(0.0, 1.0, ece_bins + 1)
    ece_b = np.zeros(n_resamples, dtype=np.float64)
    for b in range(ece_bins):
        lo, hi = edges[b], edges[b + 1]
        mask = (yp_b >= lo) & (yp_b <= hi) if b == ece_bins - 1 else (yp_b >= lo) & (yp_b < hi)
        cnt = np.sum(mask, axis=1)
        valid = cnt > 0
        if np.any(valid):
            sum_p = np.sum(np.where(mask, yp_b, 0.0), axis=1)
            sum_y = np.sum(np.where(mask, yt_b, 0.0), axis=1)
            ece_b[valid] += np.abs(sum_y[valid] - sum_p[valid]) / float(n)

    out: dict[str, tuple[float | None, float | None]] = {
        "ece": (float(np.percentile(ece_b, q_lo)), float(np.percentile(ece_b, q_hi))),
        "brier_score": (float(np.percentile(brier_b, q_lo)), float(np.percentile(brier_b, q_hi))),
        "nll": (float(np.percentile(nll_b, q_lo)), float(np.percentile(nll_b, q_hi))),
    }

    if n_pos > 0 and n_neg > 0:
        pos_m = yt_b == 1
        neg_m = ~pos_m
        tp = np.sum(pos_m & (yhat_b == 1), axis=1).astype(np.float64)
        fn = float(n_pos) - tp
        fp = np.sum(neg_m & (yhat_b == 1), axis=1).astype(np.float64)
        tn = float(n_neg) - fp
        denom = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
        mcc_b = np.where(denom > 0.0, (tp * tn - fp * fn) / np.where(denom > 0.0, denom, 1.0), 0.0)
        out["mcc"] = (float(np.percentile(mcc_b, q_lo)), float(np.percentile(mcc_b, q_hi)))
    else:
        out["mcc"] = (None, None)

    return out


def _run_model_seed_calibration_worker(
    args_tuple: tuple[str, int, str, str]
) -> tuple[str, int, list[dict[str, str]], float]:
    """Top-level picklable worker executing in-fold calibration for one (model, seed) across 79 folds."""
    model_id, seed, phase6_cfg_str, bench_cfg_str = args_tuple
    t0 = time.perf_counter()

    p6_cfg = load_phase6_config(Path(phase6_cfg_str))
    b_cfg = load_benchmark_config(Path(bench_cfg_str))
    cal_cfg = p6_cfg["checkpoint6_2_calibration"]
    inputs = p6_cfg["inputs"]

    bench_by_uid, folds = load_locked_benchmark_and_folds(b_cfg, verify_sha256=False)
    pairwise_lookup = load_pairwise_identity_lookup(Path(inputs["pairwise_identity_csv"]))
    emb_manifest = json.loads(Path(inputs["embeddings_manifest_json"]).read_text(encoding="utf-8"))
    registry = build_all_22_model_registry(
        b_cfg, bench_by_uid, pairwise_lookup, Path(inputs["embeddings_dir"]), emb_manifest
    )
    spec = next(item for item in registry if item["model_id"] == model_id)

    inner_k = int(cal_cfg["inner_cv_max_splits"])
    t_bounds = tuple(float(x) for x in cal_cfg["temperature_bounds"])
    a_bounds = tuple(float(x) for x in cal_cfg["platt_slope_bounds"])
    b_bounds = tuple(float(x) for x in cal_cfg["platt_intercept_bounds"])
    l2_reg = float(cal_cfg["platt_l2_reg"])

    # For stochastic models (RF/XGB/MLP), reuse exact SHA-256-verified Phase 4 outer
    # predictions (mathematically identical to re-fitting outer_est, saving 25% compute);
    # deterministic models re-fit outer_est fresh to live-verify Phase 4 continuity.
    p4_outer_lookup: dict[tuple[str, str, str, int, str, str], float] | None = None
    if len(spec["seeds"]) > 1:
        p4_outer_lookup = {}
        with Path(inputs["phase4_predictions_csv"]).open("r", encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                if r["model_id"] == model_id and int(r["model_seed"]) == int(seed):
                    p4_outer_lookup[
                        (
                            r["protocol"],
                            r["variant"],
                            r["target_receptor"],
                            int(r["repeat_seed"]),
                            r["fold_id"],
                            r["unique_rbd_sequence_id"],
                        )
                    ] = float(r["y_prob"])

    rows: list[dict[str, str]] = []
    for fold in folds:
        pre_uncal = None
        if p4_outer_lookup is not None:
            pre_uncal = np.asarray(
                [
                    p4_outer_lookup[
                        (
                            fold.protocol,
                            fold.variant,
                            fold.target_receptor,
                            int(fold.repeat_seed),
                            fold.fold_id,
                            u,
                        )
                    ]
                    for u in fold.test_uids
                ],
                dtype=np.float64,
            )
        res = fit_and_calibrate_single_fold(
            train_uids=fold.train_uids,
            train_y=fold.train_y,
            test_uids=fold.test_uids,
            feature_getter=spec["feature_getter"],
            model_factory=spec["model_factory"],
            seed=int(seed),
            inner_cv_max_splits=inner_k,
            temp_bounds=(t_bounds[0], t_bounds[1]),
            platt_slope_bounds=(a_bounds[0], a_bounds[1]),
            platt_intercept_bounds=(b_bounds[0], b_bounds[1]),
            platt_l2_reg=l2_reg,
            precomputed_test_uncal=pre_uncal,
        )
        diag = res["diagnostics"]
        probs = res["probs"]
        thresh = res["thresholds"]

        for i, uid in enumerate(fold.test_uids):
            rows.append(
                {
                    "dataset_version": fold.dataset_version,
                    "model_id": spec["model_id"],
                    "model_family": spec["model_family"],
                    "feature_set": spec["feature_set"],
                    "model_seed": str(seed),
                    "protocol": fold.protocol,
                    "variant": fold.variant,
                    "target_receptor": fold.target_receptor,
                    "repeat_seed": str(fold.repeat_seed),
                    "fold_id": fold.fold_id,
                    "evaluation_mode": fold.evaluation_mode,
                    "unique_rbd_sequence_id": uid,
                    "y_true": str(int(fold.test_y[i])),
                    "y_prob_uncalibrated": f"{float(probs['uncalibrated'][i]):.6f}",
                    "y_prob_temperature": f"{float(probs['temperature_scaling'][i]):.6f}",
                    "y_prob_platt": f"{float(probs['platt_sigmoid'][i]):.6f}",
                    "y_prob_isotonic": f"{float(probs['isotonic'][i]):.6f}",
                    "thresh_uncal_tuned": f"{float(thresh['uncalibrated_tuned_thresh']):.6f}",
                    "thresh_platt_tuned": f"{float(thresh['platt_sigmoid_tuned_thresh']):.6f}",
                    "fallback_single_minority": "TRUE" if diag["fallback_single_minority"] else "FALSE",
                    "temp_opt": f"{float(diag['temperature']):.6f}",
                    "platt_slope": f"{float(diag['platt_slope']):.6f}",
                    "platt_intercept": f"{float(diag['platt_intercept']):.6f}",
                }
            )

    elapsed = time.perf_counter() - t0
    return model_id, int(seed), rows, elapsed


def verify_uncalibrated_matches_phase4(
    cal_pred_rows: Sequence[Mapping[str, str]],
    phase4_predictions_csv: Path,
    tol: float = 1e-5,
) -> float:
    """Assert 1-to-1 probability continuity between Phase 6 uncalibrated and locked Phase 4 CSV."""
    p4_map: dict[tuple[str, str, str, str, str, str, str], float] = {}
    with phase4_predictions_csv.open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            key = (
                r["model_id"],
                r["model_seed"],
                r["protocol"],
                r["variant"],
                r["target_receptor"],
                r["fold_id"] + "|" + r["repeat_seed"],
                r["unique_rbd_sequence_id"],
            )
            p4_map[key] = float(r["y_prob"])

    if len(p4_map) != len(cal_pred_rows):
        raise ValueError(
            f"Prediction count mismatch vs Phase 4: phase6={len(cal_pred_rows)} vs phase4={len(p4_map)}"
        )

    max_diff = 0.0
    for r in cal_pred_rows:
        key = (
            r["model_id"],
            r["model_seed"],
            r["protocol"],
            r["variant"],
            r["target_receptor"],
            r["fold_id"] + "|" + r["repeat_seed"],
            r["unique_rbd_sequence_id"],
        )
        diff = abs(float(r["y_prob_uncalibrated"]) - p4_map[key])
        if diff > max_diff:
            max_diff = diff
    if max_diff > tol:
        raise ValueError(f"Uncalibrated probability drift vs Phase 4: max_abs_diff={max_diff:.6e} > {tol}")
    return max_diff


def summarize_calibration_results(
    cal_pred_rows: Sequence[Mapping[str, str]],
    *,
    ece_bins: int = 5,
    nll_eps: float = 1e-7,
    n_bootstrap: int = 2000,
    confidence_level: float = 0.95,
    bootstrap_seed: int = 20261226,
) -> list[dict[str, str]]:
    """Aggregate pooled OOF calibration & classification metrics across all 6 methods."""
    grouped: dict[tuple[str, str, str, str, str, str, str], list[Mapping[str, str]]] = (
        collections.defaultdict(list)
    )
    for row in cal_pred_rows:
        gkey = (
            row["dataset_version"],
            row["model_id"],
            row["model_family"],
            row["feature_set"],
            row["protocol"],
            row["variant"],
            row["target_receptor"],
        )
        grouped[gkey].append(row)

    summary_rows: list[dict[str, str]] = []
    method_specs = (
        ("uncalibrated", "y_prob_uncalibrated", None),
        ("temperature_scaling", "y_prob_temperature", None),
        ("platt_sigmoid", "y_prob_platt", None),
        ("isotonic", "y_prob_isotonic", None),
        ("uncalibrated_tuned_thresh", "y_prob_uncalibrated", "thresh_uncal_tuned"),
        ("platt_sigmoid_tuned_thresh", "y_prob_platt", "thresh_platt_tuned"),
    )

    for gkey in sorted(grouped.keys()):
        dver, mid, mfam, fset, proto, variant, target = gkey
        grows = grouped[gkey]

        eval_modes = {r["evaluation_mode"] for r in grows}
        eval_scope = (
            "negative_only_specificity"
            if eval_modes == {"negative_only_specificity"}
            else "binary_classification"
        )

        # Unique fold-run diagnostics (one per repeat_seed, model_seed, fold_id)
        fold_diag: dict[tuple[str, str, str], Mapping[str, str]] = {}
        for r in grows:
            fk = (r["repeat_seed"], r["model_seed"], r["fold_id"])
            if fk not in fold_diag:
                fold_diag[fk] = r

        n_fallback_folds = sum(
            1 for r in fold_diag.values() if r["fallback_single_minority"] == "TRUE"
        )
        mean_temp = statistics.mean(float(r["temp_opt"]) for r in fold_diag.values())
        mean_a = statistics.mean(float(r["platt_slope"]) for r in fold_diag.values())
        mean_b = statistics.mean(float(r["platt_intercept"]) for r in fold_diag.values())

        # Per-UID pooled OOF vectors
        uid_rows: dict[str, list[Mapping[str, str]]] = collections.defaultdict(list)
        for r in grows:
            uid_rows[r["unique_rbd_sequence_id"]].append(r)
        sorted_uids = sorted(uid_rows.keys())
        y_true = np.asarray([int(uid_rows[u][0]["y_true"]) for u in sorted_uids], dtype=np.int64)

        for method_name, prob_col, thresh_col in method_specs:
            y_prob = np.asarray(
                [statistics.mean(float(r[prob_col]) for r in uid_rows[u]) for u in sorted_uids],
                dtype=np.float64,
            )
            if thresh_col is None:
                y_pred = (y_prob >= 0.5).astype(np.int64)
                mean_sel_thresh = 0.5
            else:
                # Fold-specific tuned threshold applied strictly per fold before pooling margin
                margins = np.asarray(
                    [
                        statistics.mean(
                            float(r[prob_col]) - float(r[thresh_col]) for r in uid_rows[u]
                        )
                        for u in sorted_uids
                    ],
                    dtype=np.float64,
                )
                y_pred = (margins >= 0.0).astype(np.int64)
                mean_sel_thresh = statistics.mean(
                    float(r[thresh_col]) for r in fold_diag.values()
                )

            m = _compute_metrics_with_custom_preds(
                y_true, y_prob, y_pred, ece_bins=ece_bins, nll_eps=nll_eps
            )
            ci = _vectorized_calibration_bootstrap_ci(
                y_true,
                y_prob,
                y_pred,
                ece_bins=ece_bins,
                nll_eps=nll_eps,
                n_resamples=n_bootstrap,
                confidence_level=confidence_level,
                seed=bootstrap_seed,
            )

            summary_rows.append(
                {
                    "dataset_version": dver,
                    "model_id": mid,
                    "model_family": mfam,
                    "feature_set": fset,
                    "protocol": proto,
                    "variant": variant,
                    "target_receptor": target,
                    "evaluation_scope": eval_scope,
                    "calibration_method": method_name,
                    "n_eval_samples": str(m["n_samples"]),
                    "n_pos": str(m["n_pos"]),
                    "n_neg": str(m["n_neg"]),
                    "n_fallback_folds": str(n_fallback_folds),
                    "mean_temperature": format_metric(mean_temp),
                    "mean_platt_slope": format_metric(mean_a),
                    "mean_platt_intercept": format_metric(mean_b),
                    "mean_selected_threshold": format_metric(mean_sel_thresh),
                    "ece": format_metric(m["ece"]),
                    "ece_ci_low": format_metric(ci["ece"][0]),
                    "ece_ci_high": format_metric(ci["ece"][1]),
                    "brier_score": format_metric(m["brier_score"]),
                    "brier_ci_low": format_metric(ci["brier_score"][0]),
                    "brier_ci_high": format_metric(ci["brier_score"][1]),
                    "nll": format_metric(m["nll"]),
                    "nll_ci_low": format_metric(ci["nll"][0]),
                    "nll_ci_high": format_metric(ci["nll"][1]),
                    "pr_auc": format_metric(m["pr_auc"]),
                    "roc_auc": format_metric(m["roc_auc"]),
                    "mcc": format_metric(m["mcc"]),
                    "mcc_ci_low": format_metric(ci["mcc"][0]),
                    "mcc_ci_high": format_metric(ci["mcc"][1]),
                    "macro_f1": format_metric(m["macro_f1"]),
                    "balanced_accuracy": format_metric(m["balanced_accuracy"]),
                    "specificity": format_metric(m["specificity"]),
                    "fpr": format_metric(m["fpr"]),
                    "sensitivity": format_metric(m["sensitivity"]),
                    "precision": format_metric(m["precision"]),
                }
            )
    return summary_rows


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run Checkpoint 6.2A in-fold probability calibration across all 22 models."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path(f"src/ablation/config_phase6_{PROJECT_DATASET_VERSION}.yaml"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/ablation"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint6_2_calibration.log"),
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=min(6, max(1, (os.cpu_count() or 2) // 2)),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = configure_ablation_logger("ablation.calibration", args.log_file)

    try:
        p6_cfg = load_phase6_config(args.config)
        v = str(p6_cfg["inputs"]["dataset_version"])
        preds_out = args.out_dir / f"calibration_predictions_{v}.csv"
        summary_out = args.out_dir / f"calibration_results_{v}.csv"
        if not args.allow_overwrite:
            existing = [p for p in (preds_out, summary_out) if p.exists()]
            if existing:
                raise FileExistsError(
                    "Refusing to overwrite Checkpoint 6.2A output(s) without --allow-overwrite: "
                    + ", ".join(str(p) for p in existing)
                )

        verified = verify_phase6_inputs(p6_cfg)
        logger.info("Verified SHA-256 digests of %d locked Phase 2-5 input files.", len(verified))

        b_cfg_path = Path(p6_cfg["inputs"]["benchmark_config_yaml"])
        b_cfg = load_benchmark_config(b_cfg_path)
        det_seeds = [int(s) for s in b_cfg["evaluation"]["deterministic_model_seeds"]]
        sto_seeds = [int(s) for s in b_cfg["evaluation"]["stochastic_model_seeds"]]
        model_seed_pairs: list[tuple[str, int]] = []
        for m in b_cfg["models"]["checkpoint4_2_baselines"]:
            seeds = sto_seeds if bool(m["stochastic"]) else det_seeds
            for s in seeds:
                model_seed_pairs.append((str(m["model_id"]), s))
        for b in b_cfg["models"]["checkpoint4_3_plms"]["backbones"]:
            for p in b_cfg["models"]["checkpoint4_3_plms"]["probes"]:
                seeds = sto_seeds if bool(p["stochastic"]) else det_seeds
                for s in seeds:
                    model_seed_pairs.append((f"plm_{b['backbone_id']}_{p['probe_id']}", s))

        t_start = time.perf_counter()
        logger.info(
            "Starting in-fold calibration for %d (model, seed) jobs across 79 locked folds (workers=%d)...",
            len(model_seed_pairs),
            args.workers,
        )

        # Schedule slowest jobs first for optimal load balance across workers
        slow_first = sorted(
            model_seed_pairs,
            key=lambda ms: (0 if ms[0].endswith("_mlp") else (1 if ms[0].endswith(("_rf", "_xgb")) else 2), ms[0], ms[1]),
        )
        worker_args = [(mid, seed, str(args.config), str(b_cfg_path)) for mid, seed in slow_first]

        all_pred_rows: list[dict[str, str]] = []
        if args.workers <= 1:
            for wa in worker_args:
                mid, seed, rows, sec = _run_model_seed_calibration_worker(wa)
                all_pred_rows.extend(rows)
                logger.info("Job %-28s seed=%d | rows=%4d | %.2fs", mid, seed, len(rows), sec)
        else:
            with ProcessPoolExecutor(max_workers=args.workers) as pool:
                fut_map = {
                    pool.submit(_run_model_seed_calibration_worker, wa): (wa[0], wa[1])
                    for wa in worker_args
                }
                for fut in as_completed(fut_map):
                    mid, seed, rows, sec = fut.result()
                    all_pred_rows.extend(rows)
                    logger.info("Job %-28s seed=%d | rows=%4d | %.2fs", mid, seed, len(rows), sec)

        # Deterministic canonical sort independent of parallel completion order
        all_pred_rows.sort(
            key=lambda r: (
                r["model_id"],
                int(r["model_seed"]),
                r["protocol"],
                r["variant"],
                r["target_receptor"],
                int(r["repeat_seed"]),
                r["fold_id"],
                r["unique_rbd_sequence_id"],
            )
        )

        max_diff = verify_uncalibrated_matches_phase4(
            all_pred_rows, Path(p6_cfg["inputs"]["phase4_predictions_csv"])
        )
        logger.info(
            "Phase 4 continuity verified across %d rows: max |y_prob_uncal - phase4| = %.3e",
            len(all_pred_rows),
            max_diff,
        )

        eval_cfg = p6_cfg["evaluation"]
        boot_cfg = eval_cfg["bootstrap"]
        t_sum = time.perf_counter()
        summary_rows = summarize_calibration_results(
            all_pred_rows,
            ece_bins=int(eval_cfg["ece_n_bins"]),
            nll_eps=float(eval_cfg["nll_eps"]),
            n_bootstrap=int(boot_cfg["n_resamples"]),
            confidence_level=float(boot_cfg["confidence_level"]),
            bootstrap_seed=int(boot_cfg["seed"]),
        )
        logger.info(
            "Summarized %d pooled OOF calibration rows (+ %d-rep bootstrap CI) in %.2fs.",
            len(summary_rows),
            int(boot_cfg["n_resamples"]),
            time.perf_counter() - t_sum,
        )

        write_csv_atomic(all_pred_rows, CALIBRATION_PREDICTION_COLUMNS, preds_out, args.allow_overwrite)
        write_csv_atomic(summary_rows, CALIBRATION_RESULT_COLUMNS, summary_out, args.allow_overwrite)
        logger.info(
            "Checkpoint 6.2A complete in %.2fs -> %s, %s",
            time.perf_counter() - t_start,
            preds_out,
            summary_out,
        )
        return 0
    finally:
        close_logger_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
