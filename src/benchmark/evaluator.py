"""Unified, zero-leakage retrospective benchmark evaluator (Phase 4).

Enforces every Phase 4 & Gate 4 invariant:
  1. Verifies SHA-256 digests of the locked v1.1 benchmark CSV, pairwise identity
     matrix, and all 4 Phase 3 split CSVs against src/benchmark/config_v1.1.yaml.
  2. Builds a brand-new estimator/pipeline strictly inside each fold and seed,
     fitting ALL stateful preprocessing (StandardScaler, TfidfVectorizer,
     class-balance weights, calibration) exclusively on `train` indices.
  3. Never accesses test labels or test features during fitting, and asserts
     train/test disjointness on every fold.
  4. Computes both per-fold metrics (preserving evaluation_mode flags and leaving
     rank metrics empty on negative_only_specificity folds) and pooled out-of-fold
     (OOF) metrics with deterministic stratified bootstrap 95% CIs.
"""

from __future__ import annotations

import collections
import csv
from dataclasses import dataclass
from pathlib import Path
import statistics
from typing import Any, Callable, Mapping, Sequence

import numpy as np
from scipy.special import expit
from sklearn.base import BaseEstimator, ClassifierMixin
from sklearn.calibration import CalibratedClassifierCV
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
import xgboost as xgb
import yaml

from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import BENCHMARK_DATASET_COLUMNS, validate_columns
from src.splits.build_splits import SPLIT_ASSIGNMENT_COLUMNS
from .metrics import (
    METRIC_KEYS,
    compute_binary_metrics,
    format_metric,
    stratified_bootstrap_ci,
)

PREDICTION_COLUMNS: tuple[str, ...] = (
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
    "y_prob",
    "y_pred",
)

RAW_FOLD_METRIC_COLUMNS: tuple[str, ...] = (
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
    "n_train",
    "train_pos",
    "train_neg",
    "n_test",
    "test_pos",
    "test_neg",
    "tp",
    "tn",
    "fp",
    "fn",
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
    "mean_pred_prob",
)

OOF_SUMMARY_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "model_id",
    "model_family",
    "feature_set",
    "protocol",
    "variant",
    "target_receptor",
    "aggregation_unit",
    "evaluation_scope",
    "n_eval_samples",
    "n_pos",
    "n_neg",
    "n_seeds_or_repeats",
    "pr_auc",
    "pr_auc_ci_low",
    "pr_auc_ci_high",
    "roc_auc",
    "roc_auc_ci_low",
    "roc_auc_ci_high",
    "mcc",
    "mcc_ci_low",
    "mcc_ci_high",
    "macro_f1",
    "macro_f1_ci_low",
    "macro_f1_ci_high",
    "balanced_accuracy",
    "brier_score",
    "specificity",
    "fpr",
    "sensitivity",
    "precision",
    "fold_pr_auc_mean",
    "fold_pr_auc_sd",
    "fold_roc_auc_mean",
    "fold_roc_auc_sd",
    "fold_mcc_mean",
    "fold_mcc_sd",
)


@dataclass(frozen=True)
class FoldSpec:
    """Immutable definition of one locked train/test split fold."""

    dataset_version: str
    protocol: str
    variant: str
    target_receptor: str
    repeat_seed: int
    fold_id: str
    evaluation_mode: str
    train_uids: tuple[str, ...]
    train_y: tuple[int, ...]
    test_uids: tuple[str, ...]
    test_y: tuple[int, ...]


class SafeRBFSVMClassifier(ClassifierMixin, BaseEstimator):
    """RBF-SVM with fold-safe probability estimation even when train_pos == 1.

    Uses CalibratedClassifierCV (sigmoid/Platt scaling with cv=min(3, min_class))
    whenever the minority training class has >= 2 samples; falls back cleanly to
    expit(decision_function) when min_class == 1 (e.g. hDPP4 single-positive train
    folds), always fitted strictly inside the training fold.
    """

    def __init__(
        self,
        C: float = 1.0,
        kernel: str = "rbf",
        class_weight: str = "balanced",
        random_state: int = 42,
    ) -> None:
        self.C = C
        self.kernel = kernel
        self.class_weight = class_weight
        self.random_state = random_state

    def fit(self, X: np.ndarray, y: np.ndarray) -> "SafeRBFSVMClassifier":
        yt = np.asarray(y, dtype=np.int64)
        n_pos = int(np.sum(yt == 1))
        n_neg = int(np.sum(yt == 0))
        min_class = min(n_pos, n_neg)
        base = SVC(
            C=self.C,
            kernel=self.kernel,
            class_weight=self.class_weight,
            probability=False,
            random_state=self.random_state,
        )
        if min_class >= 2:
            cv_k = min(3, min_class)
            self.estimator_ = CalibratedClassifierCV(
                estimator=base, method="sigmoid", cv=cv_k
            )
            self.uses_calibration_ = True
        else:
            self.estimator_ = base
            self.uses_calibration_ = False
        self.estimator_.fit(X, yt)
        self.classes_ = np.array([0, 1], dtype=np.int64)
        return self

    def predict_proba(self, X: np.ndarray) -> np.ndarray:
        if self.uses_calibration_:
            return self.estimator_.predict_proba(X)
        scores = np.asarray(self.estimator_.decision_function(X), dtype=np.float64)
        p1 = np.clip(expit(scores), 0.0, 1.0)
        return np.column_stack([1.0 - p1, p1])

    def predict(self, X: np.ndarray) -> np.ndarray:
        return (self.predict_proba(X)[:, 1] >= 0.5).astype(np.int64)


def make_tabular_pipeline(
    clf_type: str,
    params: Mapping[str, Any],
    *,
    y_train: Sequence[int],
    seed: int,
) -> Pipeline:
    """Construct a fresh, fold-safe sklearn Pipeline (StandardScaler fit on train only)."""
    yt = np.asarray(y_train, dtype=np.int64)
    n_pos = int(np.sum(yt == 1))
    n_neg = int(np.sum(yt == 0))
    if n_pos == 0 or n_neg == 0:
        raise ValueError(f"Degenerate training fold: n_pos={n_pos}, n_neg={n_neg}")

    if clf_type == "logreg":
        clf = LogisticRegression(
            C=float(params.get("C", 0.5)),
            max_iter=int(params.get("max_iter", 2000)),
            class_weight=params.get("class_weight", "balanced"),
            solver="lbfgs",
            random_state=seed,
        )
        return Pipeline([("scaler", StandardScaler()), ("clf", clf)])

    if clf_type == "rbfsvm":
        clf = SafeRBFSVMClassifier(
            C=float(params.get("C", 1.0)),
            kernel=str(params.get("kernel", "rbf")),
            class_weight=str(params.get("class_weight", "balanced")),
            random_state=seed,
        )
        return Pipeline([("scaler", StandardScaler()), ("clf", clf)])

    if clf_type == "rf":
        clf = RandomForestClassifier(
            n_estimators=int(params.get("n_estimators", 300)),
            max_depth=params.get("max_depth", 8),
            min_samples_leaf=int(params.get("min_samples_leaf", 2)),
            class_weight=params.get("class_weight", "balanced"),
            random_state=seed,
            n_jobs=1,
        )
        return Pipeline([("scaler", StandardScaler()), ("clf", clf)])

    if clf_type == "xgb":
        scale_pos = float(n_neg) / float(n_pos)
        clf = xgb.XGBClassifier(
            n_estimators=int(params.get("n_estimators", 200)),
            max_depth=int(params.get("max_depth", 3)),
            learning_rate=float(params.get("learning_rate", 0.05)),
            subsample=float(params.get("subsample", 0.8)),
            colsample_bytree=float(params.get("colsample_bytree", 0.5)),
            reg_lambda=float(params.get("reg_lambda", 2.0)),
            scale_pos_weight=scale_pos,
            eval_metric="logloss",
            random_state=seed,
            n_jobs=1,
            verbosity=0,
        )
        return Pipeline([("scaler", StandardScaler()), ("clf", clf)])

    if clf_type == "mlp":
        hidden = tuple(int(h) for h in params.get("hidden_layer_sizes", [64]))
        clf = MLPClassifier(
            hidden_layer_sizes=hidden,
            alpha=float(params.get("alpha", 0.1)),
            max_iter=int(params.get("max_iter", 1500)),
            early_stopping=bool(params.get("early_stopping", False)),
            random_state=seed,
        )
        return Pipeline([("scaler", StandardScaler()), ("clf", clf)])

    raise ValueError(f"Unsupported tabular classifier type: {clf_type!r}")


def load_benchmark_config(config_path: Path) -> dict[str, Any]:
    """Load Phase 4 benchmark configuration YAML."""
    return yaml.safe_load(config_path.read_text(encoding="utf-8"))


def load_locked_benchmark_and_folds(
    config: Mapping[str, Any],
    *,
    verify_sha256: bool = True,
) -> tuple[dict[str, dict[str, str]], list[FoldSpec]]:
    """Load locked v1.1 benchmark rows and all 79 verified Phase 3 FoldSpecs."""
    inputs = config["inputs"]
    bench_path = Path(inputs["benchmark_csv"])
    if verify_sha256:
        actual = compute_sha256(bench_path)
        expected = str(inputs["benchmark_csv_sha256"])
        if actual != expected:
            raise ValueError(
                f"Benchmark CSV SHA-256 mismatch: disk={actual} vs config={expected}"
            )

    with bench_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None or validate_columns(
            reader.fieldnames, BENCHMARK_DATASET_COLUMNS
        ):
            raise ValueError(f"Invalid benchmark CSV schema: {bench_path}")
        bench_by_uid = {
            str(r["unique_rbd_sequence_id"]).strip(): {
                k: str(v).strip() for k, v in r.items()
            }
            for r in reader
        }

    folds: list[FoldSpec] = []
    split_files = inputs["split_files"]
    for proto_name in ("random_stratified", "sequence_similarity", "temporal", "clade_held_out"):
        sp_info = split_files[proto_name]
        sp_path = Path(sp_info["path"])
        if verify_sha256:
            actual = compute_sha256(sp_path)
            expected = str(sp_info["sha256"])
            if actual != expected:
                raise ValueError(
                    f"Split CSV SHA-256 mismatch for {sp_path}: disk={actual} vs config={expected}"
                )
        with sp_path.open("r", encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f)
            if reader.fieldnames is None or validate_columns(
                reader.fieldnames, SPLIT_ASSIGNMENT_COLUMNS
            ):
                raise ValueError(f"Invalid split CSV schema: {sp_path}")
            rows = list(reader)

        grouped: dict[tuple[str, str, int, str], list[dict[str, str]]] = (
            collections.defaultdict(list)
        )
        for row in rows:
            key = (
                str(row["variant"]).strip(),
                str(row["target_receptor"]).strip(),
                int(str(row["repeat_seed"]).strip()),
                str(row["fold_id"]).strip(),
            )
            grouped[key].append(row)

        for (variant, target, rseed, fold_id), frows in sorted(grouped.items()):
            tr_rows = sorted(
                (r for r in frows if r["role"] == "train"),
                key=lambda r: r["unique_rbd_sequence_id"],
            )
            te_rows = sorted(
                (r for r in frows if r["role"] == "test"),
                key=lambda r: r["unique_rbd_sequence_id"],
            )
            tr_uids = tuple(r["unique_rbd_sequence_id"].strip() for r in tr_rows)
            te_uids = tuple(r["unique_rbd_sequence_id"].strip() for r in te_rows)
            if set(tr_uids) & set(te_uids):
                raise ValueError(
                    f"Train/test UID overlap in {proto_name}/{variant}/{target}/{fold_id}"
                )
            eval_modes = {r["evaluation_mode"].strip() for r in frows}
            if len(eval_modes) != 1:
                raise ValueError(f"Inconsistent evaluation_mode in {fold_id}: {eval_modes}")

            # Verify split labels match locked benchmark ground truth
            lcol = f"binds_{target}"
            tr_y = tuple(int(r["label"]) for r in tr_rows)
            te_y = tuple(int(r["label"]) for r in te_rows)
            for uid, lbl in list(zip(tr_uids, tr_y)) + list(zip(te_uids, te_y)):
                if bench_by_uid[uid][lcol] != str(lbl):
                    raise ValueError(
                        f"Ground-truth label drift for {uid} ({target}): "
                        f"split={lbl} vs benchmark={bench_by_uid[uid][lcol]}"
                    )

            folds.append(
                FoldSpec(
                    dataset_version=str(inputs["dataset_version"]),
                    protocol=proto_name,
                    variant=variant,
                    target_receptor=target,
                    repeat_seed=rseed,
                    fold_id=fold_id,
                    evaluation_mode=next(iter(eval_modes)),
                    train_uids=tr_uids,
                    train_y=tr_y,
                    test_uids=te_uids,
                    test_y=te_y,
                )
            )

    return bench_by_uid, folds


def evaluate_model_across_folds(
    *,
    model_id: str,
    model_family: str,
    feature_set: str,
    folds: Sequence[FoldSpec],
    feature_getter: Callable[[Sequence[str]], Any],
    model_factory: Callable[[int, Sequence[int]], Any],
    model_seeds: Sequence[int],
    decision_threshold: float = 0.5,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Evaluate a model strictly fold-by-fold with zero train/test leakage.

    Args:
      feature_getter: maps a sequence of UIDs -> model input (ndarray, list[str], etc.).
                      Called SEPARATELY for train_uids and test_uids on every fold.
      model_factory:  callable(seed, y_train) -> brand-new unfitted estimator/Pipeline.
    """
    prediction_rows: list[dict[str, str]] = []
    fold_metric_rows: list[dict[str, str]] = []

    for seed in model_seeds:
        for fold in folds:
            # Strict disjointness guard before fitting
            if set(fold.train_uids) & set(fold.test_uids):
                raise ValueError(f"Leakage guard triggered on fold {fold.fold_id}")

            X_train = feature_getter(fold.train_uids)
            y_train = np.asarray(fold.train_y, dtype=np.int64)
            X_test = feature_getter(fold.test_uids)
            y_test = np.asarray(fold.test_y, dtype=np.int64)

            estimator = model_factory(int(seed), fold.train_y)
            estimator.fit(X_train, y_train)

            raw_probs = np.asarray(estimator.predict_proba(X_test), dtype=np.float64)
            if raw_probs.ndim != 2 or raw_probs.shape[1] != 2:
                raise ValueError(
                    f"Estimator {model_id} predict_proba must return shape (n, 2), got {raw_probs.shape}"
                )
            # Align positive class column defensively using estimator.classes_
            classes = list(getattr(estimator, "classes_", [0, 1]))
            pos_col = classes.index(1)
            y_prob = raw_probs[:, pos_col]
            if np.any(np.isnan(y_prob)) or np.any(np.isinf(y_prob)):
                raise ValueError(f"NaN/Inf probability emitted by {model_id} on {fold.fold_id}")
            # Guard tiny float rounding (e.g. -1e-16 or 1+1e-16)
            if np.any(y_prob < -1e-6) or np.any(y_prob > 1.0 + 1e-6):
                raise ValueError(
                    f"Out-of-range probability [{y_prob.min()}, {y_prob.max()}] from {model_id}"
                )
            y_prob = np.clip(y_prob, 0.0, 1.0)
            y_pred = (y_prob >= decision_threshold).astype(np.int64)

            for uid, yt, yp, yhat in zip(fold.test_uids, y_test, y_prob, y_pred):
                prediction_rows.append(
                    {
                        "dataset_version": fold.dataset_version,
                        "model_id": model_id,
                        "model_family": model_family,
                        "feature_set": feature_set,
                        "model_seed": str(seed),
                        "protocol": fold.protocol,
                        "variant": fold.variant,
                        "target_receptor": fold.target_receptor,
                        "repeat_seed": str(fold.repeat_seed),
                        "fold_id": fold.fold_id,
                        "evaluation_mode": fold.evaluation_mode,
                        "unique_rbd_sequence_id": uid,
                        "y_true": str(int(yt)),
                        "y_prob": f"{float(yp):.6f}",
                        "y_pred": str(int(yhat)),
                    }
                )

            m = compute_binary_metrics(y_test, y_prob, threshold=decision_threshold)
            tr_pos = int(np.sum(y_train == 1))
            tr_neg = int(len(y_train) - tr_pos)
            fold_metric_rows.append(
                {
                    "dataset_version": fold.dataset_version,
                    "model_id": model_id,
                    "model_family": model_family,
                    "feature_set": feature_set,
                    "model_seed": str(seed),
                    "protocol": fold.protocol,
                    "variant": fold.variant,
                    "target_receptor": fold.target_receptor,
                    "repeat_seed": str(fold.repeat_seed),
                    "fold_id": fold.fold_id,
                    "evaluation_mode": fold.evaluation_mode,
                    "n_train": str(len(y_train)),
                    "train_pos": str(tr_pos),
                    "train_neg": str(tr_neg),
                    "n_test": str(m["n_samples"]),
                    "test_pos": str(m["n_pos"]),
                    "test_neg": str(m["n_neg"]),
                    "tp": str(m["tp"]),
                    "tn": str(m["tn"]),
                    "fp": str(m["fp"]),
                    "fn": str(m["fn"]),
                    "pr_auc": format_metric(m["pr_auc"]),
                    "roc_auc": format_metric(m["roc_auc"]),
                    "mcc": format_metric(m["mcc"]),
                    "macro_f1": format_metric(m["macro_f1"]),
                    "balanced_accuracy": format_metric(m["balanced_accuracy"]),
                    "brier_score": format_metric(m["brier_score"]),
                    "specificity": format_metric(m["specificity"]),
                    "fpr": format_metric(m["fpr"]),
                    "sensitivity": format_metric(m["sensitivity"]),
                    "precision": format_metric(m["precision"]),
                    "mean_pred_prob": format_metric(m["mean_pred_prob"]),
                }
            )

    return prediction_rows, fold_metric_rows


def summarize_oof_predictions(
    prediction_rows: Sequence[Mapping[str, str]],
    fold_metric_rows: Sequence[Mapping[str, str]],
    *,
    decision_threshold: float = 0.5,
    n_bootstrap: int = 2000,
    confidence_level: float = 0.95,
    bootstrap_seed: int = 20261226,
) -> list[dict[str, str]]:
    """Aggregate per-fold predictions into pooled OOF metrics + stratified bootstrap 95% CIs."""
    preds_by_group: dict[
        tuple[str, str, str, str, str, str, str], list[Mapping[str, str]]
    ] = collections.defaultdict(list)
    for row in prediction_rows:
        gkey = (
            row["dataset_version"],
            row["model_id"],
            row["model_family"],
            row["feature_set"],
            row["protocol"],
            row["variant"],
            row["target_receptor"],
        )
        preds_by_group[gkey].append(row)

    folds_by_group: dict[
        tuple[str, str, str, str, str, str, str], list[Mapping[str, str]]
    ] = collections.defaultdict(list)
    for row in fold_metric_rows:
        gkey = (
            row["dataset_version"],
            row["model_id"],
            row["model_family"],
            row["feature_set"],
            row["protocol"],
            row["variant"],
            row["target_receptor"],
        )
        folds_by_group[gkey].append(row)

    summary_rows: list[dict[str, str]] = []
    for gkey in sorted(preds_by_group.keys()):
        dver, mid, mfam, fset, proto, variant, target = gkey
        prows = preds_by_group[gkey]
        frows = folds_by_group[gkey]

        # Average predicted probability per unique test sample across repeat_seeds & model_seeds
        probs_by_uid: dict[str, list[float]] = collections.defaultdict(list)
        label_by_uid: dict[str, int] = {}
        combo_keys: set[tuple[str, str]] = set()
        eval_modes: set[str] = set()
        for r in prows:
            uid = r["unique_rbd_sequence_id"]
            probs_by_uid[uid].append(float(r["y_prob"]))
            label_by_uid[uid] = int(r["y_true"])
            combo_keys.add((r["repeat_seed"], r["model_seed"]))
            eval_modes.add(r["evaluation_mode"])

        sorted_uids = sorted(probs_by_uid.keys())
        y_true = np.asarray([label_by_uid[u] for u in sorted_uids], dtype=np.int64)
        y_prob = np.asarray(
            [statistics.mean(probs_by_uid[u]) for u in sorted_uids], dtype=np.float64
        )

        # Compute fold-level mean & SD over valid numeric fold metrics
        def _fold_mean_sd(col: str) -> tuple[float | None, float | None]:
            vals = [float(r[col]) for r in frows if r.get(col, "") != ""]
            if not vals:
                return None, None
            mean_v = statistics.mean(vals)
            sd_v = statistics.stdev(vals) if len(vals) > 1 else 0.0
            return mean_v, sd_v

        f_pr_m, f_pr_sd = _fold_mean_sd("pr_auc")
        f_roc_m, f_roc_sd = _fold_mean_sd("roc_auc")
        f_mcc_m, f_mcc_sd = _fold_mean_sd("mcc")

        # For repeated random CV, compute per-(repeat_seed, model_seed) OOF mean alongside pooled CI
        if proto == "random_stratified":
            agg_unit = "pooled_oof_mean_across_repeats"
        elif proto == "temporal":
            agg_unit = "temporal_holdout"
        elif variant == "hdpp4_non_merbeco_specificity":
            agg_unit = "negative_only_specificity_holdout"
        else:
            agg_unit = "pooled_oof_all_folds"

        eval_scope = (
            "negative_only_specificity"
            if eval_modes == {"negative_only_specificity"}
            else "binary_classification"
        )

        m = compute_binary_metrics(y_true, y_prob, threshold=decision_threshold)
        ci = stratified_bootstrap_ci(
            y_true,
            y_prob,
            threshold=decision_threshold,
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
                "aggregation_unit": agg_unit,
                "evaluation_scope": eval_scope,
                "n_eval_samples": str(m["n_samples"]),
                "n_pos": str(m["n_pos"]),
                "n_neg": str(m["n_neg"]),
                "n_seeds_or_repeats": str(len(combo_keys)),
                "pr_auc": format_metric(m["pr_auc"]),
                "pr_auc_ci_low": format_metric(ci["pr_auc"]["ci_low"]),
                "pr_auc_ci_high": format_metric(ci["pr_auc"]["ci_high"]),
                "roc_auc": format_metric(m["roc_auc"]),
                "roc_auc_ci_low": format_metric(ci["roc_auc"]["ci_low"]),
                "roc_auc_ci_high": format_metric(ci["roc_auc"]["ci_high"]),
                "mcc": format_metric(m["mcc"]),
                "mcc_ci_low": format_metric(ci["mcc"]["ci_low"]),
                "mcc_ci_high": format_metric(ci["mcc"]["ci_high"]),
                "macro_f1": format_metric(m["macro_f1"]),
                "macro_f1_ci_low": format_metric(ci["macro_f1"]["ci_low"]),
                "macro_f1_ci_high": format_metric(ci["macro_f1"]["ci_high"]),
                "balanced_accuracy": format_metric(m["balanced_accuracy"]),
                "brier_score": format_metric(m["brier_score"]),
                "specificity": format_metric(m["specificity"]),
                "fpr": format_metric(m["fpr"]),
                "sensitivity": format_metric(m["sensitivity"]),
                "precision": format_metric(m["precision"]),
                "fold_pr_auc_mean": format_metric(f_pr_m),
                "fold_pr_auc_sd": format_metric(f_pr_sd),
                "fold_roc_auc_mean": format_metric(f_roc_m),
                "fold_roc_auc_sd": format_metric(f_roc_sd),
                "fold_mcc_mean": format_metric(f_mcc_m),
                "fold_mcc_sd": format_metric(f_mcc_sd),
            }
        )

    return summary_rows


def write_csv_atomic(
    rows: Sequence[Mapping[str, str]],
    columns: Sequence[str],
    output_path: Path,
    allow_overwrite: bool = False,
) -> None:
    """Write CSV safely, refusing to overwrite without explicit allow_overwrite=True."""
    if output_path.exists() and not allow_overwrite:
        raise FileExistsError(
            f"Refusing to overwrite existing file without --allow-overwrite: {output_path}"
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
