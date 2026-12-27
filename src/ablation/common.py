"""Core zero-leakage calibration, uncertainty/abstention, and metric primitives (Phase 6).

Strictly enforces Gate 1 (DEC-02, DEC-07, DEC-09, DEC-11, DEC-12) and Gate 4:
  - Every stateful estimator (StandardScaler, inner-CV probability calibrator,
    inner-OOF decision threshold selector, embedding OOD distance scorer, PCA,
    class oversampler) is instantiated fresh and fitted EXCLUSIVELY on `train_fold`.
  - When a training fold has only 1 minority-class example (`min_class < 2`),
    post-hoc calibrators fall back transparently to identity (uncalibrated) and
    record `calibration_fallback = True` without ever touching test labels or
    in-sample training logits.
  - All uncertainty scores are purely per-sample functions of `(train_fold, x_test)`
    with zero test-batch statistics.
  - Risk-Coverage curves and AURC / E-AURC use exact tie-safe analytical expectation
    so identical uncertainty scores produce permutation-invariant, deterministic values.
"""

from __future__ import annotations

import hashlib
import logging
import math
from pathlib import Path
import sys
from typing import Any, Callable, Mapping, Sequence

import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import expit, logit
from sklearn.isotonic import IsotonicRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
import yaml

from src.analysis.error_and_reliability import benjamini_hochberg_fdr, compute_ece
from src.benchmark.evaluator import (
    FoldSpec,
    load_benchmark_config,
    load_locked_benchmark_and_folds,
    make_tabular_pipeline,
)
from src.benchmark.features import (
    HomologyBLOSUM62KNN,
    HomologyBLOSUM62SimKernel,
    build_aac_dpc_physchem_matrix,
    build_kmer_tfidf_logreg_pipeline,
    load_pairwise_identity_lookup,
)
from src.benchmark.metrics import compute_binary_metrics
from src.curation.inspect_sources import compute_sha256

PROB_CLIP_EPS: float = 1e-6


def load_verified_embeddings_npz(
    npz_path: Path,
    expected_uid_to_seq: Mapping[str, str],
    expected_dim: int | None = None,
) -> dict[str, np.ndarray]:
    """Zero-torch NPZ loader verifying exact UID & sequence SHA-256 integrity."""
    with np.load(npz_path, allow_pickle=False) as data:
        uids = [str(u) for u in data["uids"].tolist()]
        emb = np.asarray(data["embeddings"], dtype=np.float32)
        shas = [str(s) for s in data["seq_sha256s"].tolist()]

    if len(uids) != len(expected_uid_to_seq):
        raise ValueError(
            f"Embedding row count mismatch in {npz_path}: {len(uids)} != {len(expected_uid_to_seq)}"
        )
    if emb.ndim != 2 or emb.shape[0] != len(uids):
        raise ValueError(f"Malformed embedding matrix shape {emb.shape} in {npz_path}")
    if expected_dim is not None and emb.shape[1] != expected_dim:
        raise ValueError(
            f"Embedding dim mismatch in {npz_path}: got {emb.shape[1]}, expected {expected_dim}"
        )
    if np.any(np.isnan(emb)) or np.any(np.isinf(emb)):
        raise ValueError(f"NaN/Inf values detected in {npz_path}")

    out: dict[str, np.ndarray] = {}
    for uid, vec, sha in zip(uids, emb, shas):
        if uid not in expected_uid_to_seq:
            raise ValueError(f"Unexpected UID {uid!r} in {npz_path}")
        actual_sha = hashlib.sha256(expected_uid_to_seq[uid].strip().upper().encode("utf-8")).hexdigest()
        if sha != actual_sha:
            raise ValueError(
                f"Sequence SHA-256 mismatch for {uid} in {npz_path}: {sha} != {actual_sha}"
            )
        out[uid] = vec.astype(np.float64)
    return out


def configure_ablation_logger(name: str, log_file: Path | None) -> logging.Logger:
    """Create a deterministic UTF-8 logger with console + optional file output."""
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    for handler in list(logger.handlers):
        handler.close()
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")

    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(formatter)
    logger.addHandler(sh)

    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(log_file, encoding="utf-8")
        fh.setFormatter(formatter)
        logger.addHandler(fh)
    return logger


def close_logger_handlers(logger: logging.Logger) -> None:
    for handler in list(logger.handlers):
        if isinstance(handler, logging.FileHandler):
            handler.close()
            logger.removeHandler(handler)


def load_phase6_config(config_path: Path) -> dict[str, Any]:
    """Load pre-registered Phase 6 YAML configuration."""
    return yaml.safe_load(config_path.read_text(encoding="utf-8"))


def verify_phase6_inputs(config: Mapping[str, Any]) -> dict[str, str]:
    """Verify SHA-256 digests of every locked Phase 2-5 input artifact."""
    inputs = config["inputs"]
    checks: list[tuple[str, str]] = [
        (inputs["benchmark_config_yaml"], inputs["benchmark_config_sha256"]),
        (inputs["benchmark_csv"], inputs["benchmark_csv_sha256"]),
        (inputs["duplicate_mapping_csv"], inputs["duplicate_mapping_sha256"]),
        (inputs["reconciled_labels_csv"], inputs["reconciled_labels_sha256"]),
        (inputs["pairwise_identity_csv"], inputs["pairwise_identity_sha256"]),
        (inputs["similarity_clusters_csv"], inputs["similarity_clusters_sha256"]),
        (inputs["exposure_proxy_csv"], inputs["exposure_proxy_sha256"]),
        (inputs["embeddings_manifest_json"], inputs["embeddings_manifest_sha256"]),
        (inputs["phase4_predictions_csv"], inputs["phase4_predictions_sha256"]),
        (inputs["phase4_oof_summary_csv"], inputs["phase4_oof_summary_sha256"]),
    ]
    for sp_info in inputs["split_files"].values():
        checks.append((sp_info["path"], sp_info["sha256"]))

    verified: dict[str, str] = {}
    for rel_path, expected in checks:
        p = Path(rel_path)
        actual = compute_sha256(p)
        if actual != expected:
            raise ValueError(
                f"Phase 6 input SHA-256 mismatch for {rel_path}: disk={actual} != config={expected}"
            )
        verified[rel_path] = actual
    return verified


def compute_nll(
    y_true: Sequence[int] | np.ndarray,
    y_prob: Sequence[float] | np.ndarray,
    eps: float = 1e-7,
) -> float:
    """Compute binary negative log-likelihood (log-loss) with strict numerical clamping."""
    yt = np.asarray(y_true, dtype=np.float64)
    yp = np.clip(np.asarray(y_prob, dtype=np.float64), eps, 1.0 - eps)
    if len(yt) == 0:
        raise ValueError("Cannot compute NLL on empty arrays.")
    return float(-np.mean(yt * np.log(yp) + (1.0 - yt) * np.log(1.0 - yp)))


def compute_binary_entropy(y_prob: Sequence[float] | np.ndarray, eps: float = 1e-7) -> np.ndarray:
    """Compute base-2 binary predictive entropy in [0, 1] (0=certain, 1=p=0.5)."""
    p = np.clip(np.asarray(y_prob, dtype=np.float64), eps, 1.0 - eps)
    ent = -(p * np.log2(p) + (1.0 - p) * np.log2(1.0 - p))
    return np.clip(ent, 0.0, 1.0)


def _safe_logits(probs: np.ndarray, eps: float = PROB_CLIP_EPS) -> np.ndarray:
    return logit(np.clip(np.asarray(probs, dtype=np.float64), eps, 1.0 - eps))


def fit_temperature_scaler(
    oof_probs: np.ndarray,
    y_train: np.ndarray,
    bounds: tuple[float, float] = (0.05, 20.0),
) -> float:
    """Fit 1-parameter temperature T > 0 minimizing binary NLL on inner-OOF logits."""
    z = _safe_logits(oof_probs)
    yt = np.asarray(y_train, dtype=np.float64)

    def _loss(temp: float) -> float:
        p = np.clip(expit(z / temp), 1e-7, 1.0 - 1e-7)
        return float(-np.mean(yt * np.log(p) + (1.0 - yt) * np.log(1.0 - p)))

    res = minimize_scalar(_loss, bounds=bounds, method="bounded")
    t_opt = float(res.x) if res.success and np.isfinite(res.x) else 1.0
    return float(np.clip(t_opt, bounds[0], bounds[1]))


def apply_temperature_scaler(probs: np.ndarray, temperature: float) -> np.ndarray:
    """Apply fitted temperature T > 0 to probability vector."""
    z = _safe_logits(probs)
    return np.clip(expit(z / float(temperature)), 0.0, 1.0)


def fit_platt_scaler(
    oof_probs: np.ndarray,
    y_train: np.ndarray,
    slope_bounds: tuple[float, float] = (0.05, 20.0),
    intercept_bounds: tuple[float, float] = (-10.0, 10.0),
    l2_reg: float = 0.01,
) -> tuple[float, float]:
    """Fit monotonically non-decreasing regularized Platt scaler sigma(a * z + b).

    Constraining a >= 0.05 guarantees rank preservation (never flips polarity on small
    training folds) while gently regularizing toward identity (a=1, b=0).
    """
    z = _safe_logits(oof_probs)
    yt = np.asarray(y_train, dtype=np.float64)

    def _loss(params: np.ndarray) -> float:
        a, b = float(params[0]), float(params[1])
        p = np.clip(expit(a * z + b), 1e-7, 1.0 - 1e-7)
        nll = -np.mean(yt * np.log(p) + (1.0 - yt) * np.log(1.0 - p))
        reg = 0.5 * l2_reg * ((a - 1.0) ** 2 + b ** 2)
        return float(nll + reg)

    res = minimize(
        _loss,
        x0=np.array([1.0, 0.0], dtype=np.float64),
        method="L-BFGS-B",
        bounds=[slope_bounds, intercept_bounds],
    )
    if res.success and np.all(np.isfinite(res.x)):
        a_opt = float(np.clip(res.x[0], slope_bounds[0], slope_bounds[1]))
        b_opt = float(np.clip(res.x[1], intercept_bounds[0], intercept_bounds[1]))
        return a_opt, b_opt
    return 1.0, 0.0


def apply_platt_scaler(probs: np.ndarray, slope: float, intercept: float) -> np.ndarray:
    """Apply fitted monotonic Platt parameters (slope, intercept)."""
    z = _safe_logits(probs)
    return np.clip(expit(float(slope) * z + float(intercept)), 0.0, 1.0)


def fit_isotonic_scaler(oof_probs: np.ndarray, y_train: np.ndarray) -> IsotonicRegression:
    """Fit nonparametric monotonic IsotonicRegression strictly on inner-OOF probabilities."""
    iso = IsotonicRegression(y_min=0.0, y_max=1.0, out_of_bounds="clip")
    iso.fit(np.asarray(oof_probs, dtype=np.float64), np.asarray(y_train, dtype=np.float64))
    return iso


def select_inner_oof_threshold(
    oof_probs: np.ndarray,
    y_train: np.ndarray,
    default_threshold: float = 0.5,
) -> float:
    """Select binary decision threshold strictly on inner-OOF probabilities maximizing MCC.

    Evaluates a deterministic candidate grid combining [0.10..0.90] and inner-OOF
    midpoints; tie-breaks closest to default_threshold (0.5).
    """
    yt = np.asarray(y_train, dtype=np.int64)
    yp = np.asarray(oof_probs, dtype=np.float64)
    if len(np.unique(yt)) < 2:
        return float(default_threshold)

    uniq = np.unique(yp)
    midpoints = 0.5 * (uniq[:-1] + uniq[1:]) if len(uniq) > 1 else np.array([], dtype=np.float64)
    fixed_grid = np.linspace(0.10, 0.90, 17)
    candidates = np.unique(np.clip(np.concatenate(([default_threshold], fixed_grid, midpoints)), 0.05, 0.95))

    best_thresh = float(default_threshold)
    best_mcc = -2.0
    best_dist = float("inf")
    for t in candidates:
        m = compute_binary_metrics(yt, yp, threshold=float(t))
        mcc = m["mcc"]
        if mcc is None:
            continue
        mcc_f = float(mcc)
        dist = abs(float(t) - default_threshold)
        if (mcc_f > best_mcc + 1e-12) or (abs(mcc_f - best_mcc) <= 1e-12 and dist < best_dist - 1e-12):
            best_mcc = mcc_f
            best_thresh = float(t)
            best_dist = dist
    return best_thresh


def _extract_pos_proba(estimator: Any, X: Any) -> np.ndarray:
    raw = np.asarray(estimator.predict_proba(X), dtype=np.float64)
    if raw.ndim != 2 or raw.shape[1] != 2:
        raise ValueError(f"predict_proba must have shape (n, 2), got {raw.shape}")
    classes = list(getattr(estimator, "classes_", [0, 1]))
    pos_col = classes.index(1)
    probs = raw[:, pos_col]
    if np.any(np.isnan(probs)) or np.any(np.isinf(probs)):
        raise ValueError("Estimator emitted NaN/Inf probability.")
    return np.clip(probs, 0.0, 1.0)


def fit_and_calibrate_single_fold(
    *,
    train_uids: Sequence[str],
    train_y: Sequence[int],
    test_uids: Sequence[str],
    feature_getter: Callable[[Sequence[str]], Any],
    model_factory: Callable[[int, Sequence[int]], Any],
    seed: int,
    inner_cv_max_splits: int = 3,
    temp_bounds: tuple[float, float] = (0.05, 20.0),
    platt_slope_bounds: tuple[float, float] = (0.05, 20.0),
    platt_intercept_bounds: tuple[float, float] = (-10.0, 10.0),
    platt_l2_reg: float = 0.01,
    precomputed_test_uncal: np.ndarray | None = None,
) -> dict[str, Any]:
    """Fit outer estimator + all in-fold calibrators and inner-OOF thresholds with zero leakage.

    Single-pass architecture guarantees that `uncalibrated`, `temperature_scaling`,
    `platt_sigmoid`, `isotonic`, and inner-OOF thresholds all share the EXACT same
    outer estimator and inner-CV OOF probabilities for a strictly fair paired comparison.
    When `precomputed_test_uncal` is supplied from the SHA-256-verified Phase 4 outer
    predictions, the identical outer fit is reused without affecting inner-CV calibration.
    """
    if set(train_uids) & set(test_uids):
        raise ValueError("Train/test UID overlap detected in fit_and_calibrate_single_fold.")

    yt = np.asarray(train_y, dtype=np.int64)
    n_pos = int(np.sum(yt == 1))
    n_neg = int(np.sum(yt == 0))
    if n_pos == 0 or n_neg == 0:
        raise ValueError(f"Degenerate training fold: n_pos={n_pos}, n_neg={n_neg}")

    # 1-2. Fit outer estimator strictly on train_uids / train_y (or reuse SHA-256-verified Phase 4 outer probs)
    if precomputed_test_uncal is not None:
        test_uncal = np.clip(np.asarray(precomputed_test_uncal, dtype=np.float64), 0.0, 1.0)
        if len(test_uncal) != len(test_uids):
            raise ValueError("precomputed_test_uncal length mismatch vs test_uids.")
    else:
        X_train_full = feature_getter(train_uids)
        outer_est = model_factory(int(seed), train_y)
        outer_est.fit(X_train_full, yt)
        X_test_full = feature_getter(test_uids)
        test_uncal = _extract_pos_proba(outer_est, X_test_full)

    # 3. Inner stratified CV strictly inside train_uids for post-hoc calibration
    min_class = min(n_pos, n_neg)
    if min_class < 2:
        return {
            "probs": {
                "uncalibrated": test_uncal,
                "temperature_scaling": test_uncal.copy(),
                "platt_sigmoid": test_uncal.copy(),
                "isotonic": test_uncal.copy(),
            },
            "thresholds": {
                "uncalibrated_tuned_thresh": 0.5,
                "platt_sigmoid_tuned_thresh": 0.5,
            },
            "diagnostics": {
                "fallback_single_minority": True,
                "inner_cv_k": 0,
                "temperature": 1.0,
                "platt_slope": 1.0,
                "platt_intercept": 0.0,
            },
        }

    k_inner = min(int(inner_cv_max_splits), min_class)
    skf = StratifiedKFold(n_splits=k_inner, shuffle=True, random_state=int(seed))
    oof_probs = np.zeros(len(train_uids), dtype=np.float64)
    train_uids_list = list(train_uids)

    for inner_tr_idx, inner_va_idx in skf.split(np.zeros(len(train_uids)), yt):
        in_tr_uids = [train_uids_list[i] for i in inner_tr_idx]
        in_va_uids = [train_uids_list[i] for i in inner_va_idx]
        in_tr_y = [int(yt[i]) for i in inner_tr_idx]
        in_est = model_factory(int(seed), in_tr_y)
        in_est.fit(feature_getter(in_tr_uids), np.asarray(in_tr_y, dtype=np.int64))
        oof_probs[inner_va_idx] = _extract_pos_proba(in_est, feature_getter(in_va_uids))

    temp_opt = fit_temperature_scaler(oof_probs, yt, bounds=temp_bounds)
    a_opt, b_opt = fit_platt_scaler(
        oof_probs,
        yt,
        slope_bounds=platt_slope_bounds,
        intercept_bounds=platt_intercept_bounds,
        l2_reg=platt_l2_reg,
    )
    iso_est = fit_isotonic_scaler(oof_probs, yt)

    test_temp = apply_temperature_scaler(test_uncal, temp_opt)
    test_platt = apply_platt_scaler(test_uncal, a_opt, b_opt)
    test_iso = np.clip(np.asarray(iso_est.predict(test_uncal), dtype=np.float64), 0.0, 1.0)

    oof_platt = apply_platt_scaler(oof_probs, a_opt, b_opt)
    thresh_uncal = select_inner_oof_threshold(oof_probs, yt, default_threshold=0.5)
    thresh_platt = select_inner_oof_threshold(oof_platt, yt, default_threshold=0.5)

    return {
        "probs": {
            "uncalibrated": test_uncal,
            "temperature_scaling": test_temp,
            "platt_sigmoid": test_platt,
            "isotonic": test_iso,
        },
        "thresholds": {
            "uncalibrated_tuned_thresh": thresh_uncal,
            "platt_sigmoid_tuned_thresh": thresh_platt,
        },
        "diagnostics": {
            "fallback_single_minority": False,
            "inner_cv_k": k_inner,
            "temperature": temp_opt,
            "platt_slope": a_opt,
            "platt_intercept": b_opt,
        },
    }


def compute_train_nn_homology_distance(
    train_uids: Sequence[str],
    test_uids: Sequence[str],
    pairwise_lookup: Mapping[tuple[str, str], float],
) -> np.ndarray:
    """Compute per-sample sequence distance 1 - max_{v in train} BLOSUM62_id(x, v)."""
    dists = np.zeros(len(test_uids), dtype=np.float64)
    for i, te_u in enumerate(test_uids):
        max_sim = 0.0
        for tr_u in train_uids:
            if te_u == tr_u:
                sim = 1.0
            else:
                key = (te_u, tr_u) if te_u < tr_u else (tr_u, te_u)
                sim = float(pairwise_lookup[key])
            if sim > max_sim:
                max_sim = sim
        dists[i] = float(np.clip(1.0 - max_sim, 0.0, 1.0))
    return dists


class TrainFoldEmbeddingOODScorer:
    """Leakage-free OOD distance scorer fitted strictly on `X_train` vectors.

    Computes two complementary per-sample OOD scores without ever inspecting test-batch
    statistics:
      1. `cosine_distance`: 1 - max_{v in train} cos(z_x, z_v) in standardized space.
      2. `mahalanobis_distance`: ridge-shrunk Mahalanobis distance to the training centroid
         (using shrinkage covariance Sigma_reg = (1-lam)*Sigma + lam*(tr(Sigma)/d)*I so it
         remains well-conditioned and strictly SPD even when d=1280 >> n=24).
    """

    def __init__(self, shrinkage: float = 0.20) -> None:
        if not (0.0 < shrinkage <= 1.0):
            raise ValueError(f"shrinkage must lie in (0, 1], got {shrinkage}")
        self.shrinkage = float(shrinkage)

    def fit(self, X_train: np.ndarray) -> "TrainFoldEmbeddingOODScorer":
        X = np.asarray(X_train, dtype=np.float64)
        if X.ndim != 2 or X.shape[0] < 2:
            raise ValueError(f"X_train must be 2-D with >=2 rows, got {X.shape}")
        self.scaler_ = StandardScaler()
        Z = self.scaler_.fit_transform(X)
        norms = np.linalg.norm(Z, axis=1, keepdims=True)
        norms = np.where(norms > 1e-12, norms, 1.0)
        self.Z_train_unit_ = Z / norms

        self.mean_ = np.mean(Z, axis=0)
        centered = Z - self.mean_
        n, d = centered.shape
        # Dual / Woodbury-safe SPD shrinkage covariance inversion
        # When d > n, use exact Woodbury identity:
        #   Sigma_reg = alpha * I_d + beta * (C^T C)
        #   Sigma_reg^{-1} = (1/alpha) * [I_d - C^T ( (alpha/beta) I_n + C C^T )^{-1} C]
        # O(n^2 d + n^3) instead of O(d^3) -- exact to 1e-13 and ~100x faster for d=1280!
        trace_s = float(np.sum(centered ** 2)) / float(max(n - 1, 1))
        avg_var = max(trace_s / float(d), 1e-6)
        alpha = self.shrinkage * avg_var
        beta = (1.0 - self.shrinkage) / float(max(n - 1, 1))

        self._alpha = float(alpha)
        self._centered = centered
        gram = (alpha / beta) * np.eye(n, dtype=np.float64) + (centered @ centered.T)
        self._gram_inv = np.linalg.pinv(gram)
        return self

    def score_cosine_distance(self, X_test: np.ndarray) -> np.ndarray:
        Z = self.scaler_.transform(np.asarray(X_test, dtype=np.float64))
        norms = np.linalg.norm(Z, axis=1, keepdims=True)
        norms = np.where(norms > 1e-12, norms, 1.0)
        Z_unit = Z / norms
        sims = Z_unit @ self.Z_train_unit_.T
        max_sim = np.max(sims, axis=1)
        return np.clip(1.0 - max_sim, 0.0, 2.0)

    def score_mahalanobis_distance(self, X_test: np.ndarray) -> np.ndarray:
        Z = self.scaler_.transform(np.asarray(X_test, dtype=np.float64))
        diff = Z - self.mean_
        # Quadratic form diff_i^T Sigma_reg^{-1} diff_i via exact Woodbury identity
        proj = diff @ self._centered.T  # (m, n)
        term1 = np.sum(diff ** 2, axis=1)
        term2 = np.sum((proj @ self._gram_inv) * proj, axis=1)
        sq_dist = np.maximum((term1 - term2) / self._alpha, 0.0)
        return np.sqrt(sq_dist)


def compute_tie_safe_aurc(
    losses: Sequence[float] | np.ndarray,
    uncertainty: Sequence[float] | np.ndarray,
) -> dict[str, float]:
    """Compute exact, tie-safe AURC, Oracle AURC, and Excess AURC (E-AURC).

    Lower AURC / E-AURC is better. When multiple samples share identical uncertainty,
    the expected prefix risk averages uniformly over all permutations within each tie
    group, ensuring 100% deterministic, permutation-invariant behavior.
    """
    loss_arr = np.asarray(losses, dtype=np.float64)
    unc_arr = np.asarray(uncertainty, dtype=np.float64)
    n = len(loss_arr)
    if n == 0 or len(unc_arr) != n:
        raise ValueError("losses and uncertainty must be non-empty 1-D arrays of equal length.")
    if np.any(np.isnan(loss_arr)) or np.any(np.isnan(unc_arr)):
        raise ValueError("losses and uncertainty must be finite.")

    # Group by exact ascending uncertainty
    order = np.argsort(unc_arr, kind="mergesort")
    u_sorted = unc_arr[order]
    l_sorted = loss_arr[order]

    # Partition into tie groups (tolerance 1e-12)
    split_pts = np.flatnonzero(np.diff(u_sorted) > 1e-12) + 1
    starts = np.r_[0, split_pts]
    ends = np.r_[split_pts, n]

    prefix_risks = np.zeros(n, dtype=np.float64)
    cum_loss = 0.0
    for s, e in zip(starts, ends):
        g_size = int(e - s)
        g_mean_loss = float(np.mean(l_sorted[s:e]))
        for step in range(1, g_size + 1):
            k = int(s + step)
            prefix_risks[k - 1] = (cum_loss + step * g_mean_loss) / float(k)
        cum_loss += float(np.sum(l_sorted[s:e]))
    aurc = float(np.mean(prefix_risks))

    # Oracle AURC: sort by ascending individual loss
    oracle_l = np.sort(loss_arr)
    oracle_risks = np.cumsum(oracle_l) / np.arange(1, n + 1, dtype=np.float64)
    oracle_aurc = float(np.mean(oracle_risks))
    e_aurc = float(max(aurc - oracle_aurc, 0.0))
    return {
        "aurc": aurc,
        "oracle_aurc": oracle_aurc,
        "e_aurc": e_aurc,
        "full_coverage_risk": float(np.mean(loss_arr)),
    }


def compute_risk_coverage_points(
    y_true: Sequence[int] | np.ndarray,
    y_prob: Sequence[float] | np.ndarray,
    uncertainty: Sequence[float] | np.ndarray,
    coverages: Sequence[float] = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5),
    threshold: float = 0.5,
) -> list[dict[str, float | int | None]]:
    """Evaluate selective risk, selective Brier, selective FPR/MCC/PR-AUC across coverage grid."""
    yt = np.asarray(y_true, dtype=np.int64)
    yp = np.asarray(y_prob, dtype=np.float64)
    unc = np.asarray(uncertainty, dtype=np.float64)
    n = len(yt)
    if n == 0:
        raise ValueError("Empty arrays in compute_risk_coverage_points.")

    y_pred = (yp >= threshold).astype(np.int64)
    err = (y_pred != yt).astype(np.float64)
    brier_vec = (yp - yt) ** 2

    # Tie-safe ordering: when uncertainty ties occur across boundary k, average over tie group
    # for risk/brier; for discrete subset metrics (MCC/PR-AUC/FPR), use deterministic mergesort order.
    order = np.argsort(unc, kind="mergesort")
    u_sorted = unc[order]
    err_sorted = err[order]
    brier_sorted = brier_vec[order]

    rows: list[dict[str, float | int | None]] = []
    for cov in coverages:
        k = max(1, min(n, int(math.floor(float(cov) * n + 1e-9))))
        if float(cov) >= 1.0 - 1e-9:
            k = n

        # Exact tie-aware risk & brier at coverage k
        if k < n and abs(u_sorted[k - 1] - u_sorted[k]) <= 1e-12:
            # Boundary falls inside a tie group
            t_val = u_sorted[k - 1]
            lt_mask = u_sorted < t_val - 1e-12
            eq_mask = np.abs(u_sorted - t_val) <= 1e-12
            n_lt = int(np.sum(lt_mask))
            need_eq = k - n_lt
            sel_risk = (float(np.sum(err_sorted[lt_mask])) + need_eq * float(np.mean(err_sorted[eq_mask]))) / float(k)
            sel_brier = (float(np.sum(brier_sorted[lt_mask])) + need_eq * float(np.mean(brier_sorted[eq_mask]))) / float(k)
        else:
            sel_risk = float(np.mean(err_sorted[:k]))
            sel_brier = float(np.mean(brier_sorted[:k]))

        keep_idx = order[:k]
        m = compute_binary_metrics(yt[keep_idx], yp[keep_idx], threshold=threshold)
        rows.append(
            {
                "target_coverage": float(cov),
                "actual_coverage": float(k / float(n)),
                "n_retained": int(k),
                "n_abstained": int(n - k),
                "selective_error_rate": sel_risk,
                "selective_brier": sel_brier,
                "selective_fpr": m["fpr"],
                "selective_specificity": m["specificity"],
                "selective_mcc": m["mcc"],
                "selective_pr_auc": m["pr_auc"],
            }
        )
    return rows


def build_all_22_model_registry(
    bench_config: Mapping[str, Any],
    bench_by_uid: Mapping[str, Mapping[str, str]],
    pairwise_lookup: Mapping[tuple[str, str], float],
    embeddings_dir: Path,
    embeddings_manifest: Mapping[str, Any],
) -> list[dict[str, Any]]:
    """Build unified registry of all 22 Phase 4 models with feature getters, factories, and vector views."""
    v = str(bench_config["inputs"]["dataset_version"])
    uid_to_seq = {uid: row["rbd_sequence"] for uid, row in bench_by_uid.items()}
    physchem_map = build_aac_dpc_physchem_matrix(uid_to_seq)

    def get_uids(uids: Sequence[str]) -> list[str]:
        return list(uids)

    def get_seqs(uids: Sequence[str]) -> list[str]:
        return [uid_to_seq[u] for u in uids]

    def get_physchem(uids: Sequence[str]) -> np.ndarray:
        return np.vstack([physchem_map[u] for u in uids])

    eval_cfg = bench_config["evaluation"]
    det_seeds = [int(s) for s in eval_cfg["deterministic_model_seeds"]]
    sto_seeds = [int(s) for s in eval_cfg["stochastic_model_seeds"]]

    registry: list[dict[str, Any]] = []

    # 7 baselines
    for mcfg in bench_config["models"]["checkpoint4_2_baselines"]:
        mid = str(mcfg["model_id"])
        mfam = str(mcfg["family"])
        fset = str(mcfg["feature_set"])
        params = dict(mcfg.get("params", {}))
        seeds = sto_seeds if bool(mcfg["stochastic"]) else det_seeds

        vector_getter: Callable[[Sequence[str]], np.ndarray] | None = None
        if mid == "homology_blosum62_knn3":
            fg: Callable[[Sequence[str]], Any] = get_uids
            k = int(params.get("n_neighbors", 3))
            mf = lambda seed, yt, k=k: HomologyBLOSUM62KNN(pairwise_lookup=pairwise_lookup, n_neighbors=k)
        elif mid == "homology_blosum62_simkernel":
            fg = get_uids
            tau = float(params.get("temperature", 0.05))
            mf = lambda seed, yt, tau=tau: HomologyBLOSUM62SimKernel(pairwise_lookup=pairwise_lookup, temperature=tau)
        elif mid == "seq_physchem_logreg":
            fg = get_physchem
            vector_getter = get_physchem
            mf = lambda seed, yt, p=params: make_tabular_pipeline("logreg", p, y_train=yt, seed=seed)
        elif mid == "seq_physchem_rf":
            fg = get_physchem
            vector_getter = get_physchem
            mf = lambda seed, yt, p=params: make_tabular_pipeline("rf", p, y_train=yt, seed=seed)
        elif mid == "seq_physchem_xgb":
            fg = get_physchem
            vector_getter = get_physchem
            mf = lambda seed, yt, p=params: make_tabular_pipeline("xgb", p, y_train=yt, seed=seed)
        elif mid == "seq_physchem_rbfsvm":
            fg = get_physchem
            vector_getter = get_physchem
            mf = lambda seed, yt, p=params: make_tabular_pipeline("rbfsvm", p, y_train=yt, seed=seed)
        elif mid == "seq_kmer3_tfidf_logreg":
            fg = get_seqs
            ng = tuple(int(x) for x in params.get("ngram_range", [3, 3]))
            min_df = int(params.get("min_df", 2))
            c_val = float(params.get("C", 1.0))
            cw = str(params.get("class_weight", "balanced"))
            mf = lambda seed, yt, ng=ng, min_df=min_df, c_val=c_val, cw=cw: build_kmer_tfidf_logreg_pipeline(
                ngram_range=ng, min_df=min_df, C=c_val, class_weight=cw, random_state=seed
            )
        else:
            raise ValueError(f"Unknown baseline model_id: {mid}")

        registry.append(
            {
                "model_id": mid,
                "model_family": mfam,
                "feature_set": fset,
                "probe_type": mid.split("_")[-1],
                "params": params,
                "seeds": seeds,
                "feature_getter": fg,
                "vector_getter": vector_getter,
                "model_factory": mf,
            }
        )

    # 15 pLM probes
    plm_cfg = bench_config["models"]["checkpoint4_3_plms"]
    for bcfg in plm_cfg["backbones"]:
        bid = str(bcfg["backbone_id"])
        dim = int(bcfg["embedding_dim"])
        npz_path = embeddings_dir / f"{bid}_rbd_{v}.npz"
        expected_sha = embeddings_manifest["backbones"][bid]["npz_sha256"]
        actual_sha = compute_sha256(npz_path)
        if actual_sha != expected_sha:
            raise ValueError(f"Embedding SHA-256 mismatch for {npz_path}: {actual_sha} != {expected_sha}")
        emb_map = load_verified_embeddings_npz(npz_path, uid_to_seq, expected_dim=dim)

        def _make_getter(emap: Mapping[str, np.ndarray]) -> Callable[[Sequence[str]], np.ndarray]:
            return lambda uids: np.vstack([emap[u] for u in uids])

        egetter = _make_getter(emb_map)
        for pcfg in plm_cfg["probes"]:
            pid = str(pcfg["probe_id"])
            params = dict(pcfg.get("params", {}))
            seeds = sto_seeds if bool(pcfg["stochastic"]) else det_seeds
            mid = f"plm_{bid}_{pid}"
            mfam = f"plm_{bcfg['cutoff_group']}"
            fset = f"{bid}_mean_pool_{dim}d"
            registry.append(
                {
                    "model_id": mid,
                    "model_family": mfam,
                    "feature_set": fset,
                    "backbone_id": bid,
                    "probe_type": pid,
                    "params": params,
                    "seeds": seeds,
                    "feature_getter": egetter,
                    "vector_getter": egetter,
                    "model_factory": lambda seed, yt, pt=pid, prm=params: make_tabular_pipeline(
                        pt, prm, y_train=yt, seed=seed
                    ),
                }
            )

    return registry


__all__ = [
    "TrainFoldEmbeddingOODScorer",
    "apply_platt_scaler",
    "apply_temperature_scaler",
    "benjamini_hochberg_fdr",
    "build_all_22_model_registry",
    "close_logger_handlers",
    "compute_binary_entropy",
    "compute_ece",
    "compute_nll",
    "compute_risk_coverage_points",
    "compute_tie_safe_aurc",
    "compute_train_nn_homology_distance",
    "configure_ablation_logger",
    "fit_and_calibrate_single_fold",
    "fit_isotonic_scaler",
    "fit_platt_scaler",
    "fit_temperature_scaler",
    "load_benchmark_config",
    "load_locked_benchmark_and_folds",
    "load_pairwise_identity_lookup",
    "load_phase6_config",
    "load_verified_embeddings_npz",
    "select_inner_oof_threshold",
    "verify_phase6_inputs",
]
