"""Checkpoint 6.1 unit tests: zero-leakage calibration, OOD scoring, AURC math, and SHA-256 locks."""

from __future__ import annotations

from pathlib import Path
import unittest

import numpy as np

from src.ablation.common import (
    TrainFoldEmbeddingOODScorer,
    apply_platt_scaler,
    apply_temperature_scaler,
    compute_binary_entropy,
    compute_nll,
    compute_risk_coverage_points,
    compute_tie_safe_aurc,
    compute_train_nn_homology_distance,
    fit_and_calibrate_single_fold,
    fit_platt_scaler,
    fit_temperature_scaler,
    load_phase6_config,
    select_inner_oof_threshold,
    verify_phase6_inputs,
)
from src.benchmark.evaluator import make_tabular_pipeline
from src.curation.inspect_sources import audit_against_manifest
from src.curation.schemas import PROJECT_DATASET_VERSION

V = PROJECT_DATASET_VERSION
CONFIG_PATH = Path(f"src/ablation/config_phase6_{V}.yaml")
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"


class TestCheckpoint6_1ConfigAndLocks(unittest.TestCase):
    """Verify Phase 6 pre-registered config SHA-256 digests and raw data immutability."""

    def test_phase6_config_loads_and_all_locked_inputs_verify(self) -> None:
        cfg = load_phase6_config(CONFIG_PATH)
        self.assertEqual(cfg["config_version"], V)
        verified = verify_phase6_inputs(cfg)
        self.assertGreaterEqual(len(verified), 14)

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean, f"Raw data modified: {audit}")


class TestCalibrationAndOODZeroLeakage(unittest.TestCase):
    """Adversarial leakage tests: perturbing other test rows must NEVER change a test row's output."""

    def test_infold_calibration_invariant_to_other_test_rows_and_test_scale(self) -> None:
        rng = np.random.default_rng(42)
        n_train, n_test, d = 30, 10, 12
        train_uids = [f"TR_{i:02d}" for i in range(n_train)]
        test_uids = [f"TE_{i:02d}" for i in range(n_test)]
        train_y = [1] * 10 + [0] * 20

        X_map_a: dict[str, np.ndarray] = {}
        for i, u in enumerate(train_uids):
            shift = 1.2 if train_y[i] == 1 else -1.2
            X_map_a[u] = rng.normal(shift, 1.0, size=d)
        for u in test_uids:
            X_map_a[u] = rng.normal(0.0, 1.0, size=d)

        # Create adversarial perturbation on ALL test rows EXCEPT TE_00 (+1e6)
        X_map_b = {u: arr.copy() for u, arr in X_map_a.items()}
        for u in test_uids[1:]:
            X_map_b[u] = X_map_b[u] + 1e6

        res_a = fit_and_calibrate_single_fold(
            train_uids=train_uids,
            train_y=train_y,
            test_uids=test_uids,
            feature_getter=lambda uids: np.vstack([X_map_a[u] for u in uids]),
            model_factory=lambda seed, yt: make_tabular_pipeline("logreg", {"C": 0.5}, y_train=yt, seed=seed),
            seed=42,
        )
        res_b = fit_and_calibrate_single_fold(
            train_uids=train_uids,
            train_y=train_y,
            test_uids=test_uids,
            feature_getter=lambda uids: np.vstack([X_map_b[u] for u in uids]),
            model_factory=lambda seed, yt: make_tabular_pipeline("logreg", {"C": 0.5}, y_train=yt, seed=seed),
            seed=42,
        )

        # Calibrator parameters and thresholds must be bit-for-bit identical (zero test leakage)
        self.assertEqual(res_a["diagnostics"], res_b["diagnostics"])
        self.assertEqual(res_a["thresholds"], res_b["thresholds"])
        # Prediction for unperturbed test row TE_00 must be bit-for-bit identical
        for method in ("uncalibrated", "temperature_scaling", "platt_sigmoid", "isotonic"):
            self.assertAlmostEqual(
                float(res_a["probs"][method][0]),
                float(res_b["probs"][method][0]),
                places=12,
                msg=f"Leakage detected for {method}",
            )

    def test_single_positive_training_fold_falls_back_cleanly(self) -> None:
        rng = np.random.default_rng(7)
        train_uids = [f"TR_{i:02d}" for i in range(15)]
        test_uids = [f"TE_{i:02d}" for i in range(5)]
        train_y = [1] + [0] * 14
        X_map = {u: rng.normal(0.0, 1.0, size=8) for u in train_uids + test_uids}

        res = fit_and_calibrate_single_fold(
            train_uids=train_uids,
            train_y=train_y,
            test_uids=test_uids,
            feature_getter=lambda uids: np.vstack([X_map[u] for u in uids]),
            model_factory=lambda seed, yt: make_tabular_pipeline("logreg", {"C": 0.5}, y_train=yt, seed=seed),
            seed=42,
        )
        self.assertTrue(res["diagnostics"]["fallback_single_minority"])
        for m in ("temperature_scaling", "platt_sigmoid", "isotonic"):
            np.testing.assert_allclose(res["probs"][m], res["probs"]["uncalibrated"])

    def test_temperature_and_platt_reduce_nll_on_overconfident_logits(self) -> None:
        # Synthetic overconfident predictions (probs pushed to 0.99/0.01 despite 20% noise)
        rng = np.random.default_rng(99)
        y = np.array([1] * 25 + [0] * 25, dtype=np.int64)
        raw_p = np.where(y == 1, 0.995, 0.005)
        # Flip 20% of predictions to simulate severe overconfident miscalibration
        flip_idx = rng.choice(len(y), size=10, replace=False)
        raw_p[flip_idx] = 1.0 - raw_p[flip_idx]

        nll_before = compute_nll(y, raw_p)
        t_opt = fit_temperature_scaler(raw_p, y)
        self.assertGreater(t_opt, 1.5)
        p_temp = apply_temperature_scaler(raw_p, t_opt)
        self.assertLess(compute_nll(y, p_temp), nll_before)

        a_opt, b_opt = fit_platt_scaler(raw_p, y)
        self.assertGreaterEqual(a_opt, 0.05)
        p_platt = apply_platt_scaler(raw_p, a_opt, b_opt)
        self.assertLess(compute_nll(y, p_platt), nll_before)

    def test_ood_scorer_woodbury_matches_exact_inverse_and_is_leakage_free(self) -> None:
        rng = np.random.default_rng(123)
        # High-dim small-n setting (d=80 > n=12) mirroring 1280-D pLM embeddings
        X_train = rng.normal(0.0, 1.0, size=(12, 80))
        X_in = rng.normal(0.0, 1.0, size=(5, 80))
        X_far = rng.normal(8.0, 1.0, size=(5, 80))

        scorer = TrainFoldEmbeddingOODScorer(shrinkage=0.20).fit(X_train)
        d_in = scorer.score_mahalanobis_distance(X_in)
        d_far = scorer.score_mahalanobis_distance(X_far)
        self.assertGreater(float(np.mean(d_far)), float(np.mean(d_in)))

        # Verify Woodbury matches direct explicit (d x d) matrix inversion to <1e-10
        Z = scorer.scaler_.transform(X_train)
        C = Z - np.mean(Z, axis=0)
        n, d = C.shape
        cov = (C.T @ C) / (n - 1)
        avg_var = np.trace(cov) / d
        cov_reg = 0.80 * cov + 0.20 * avg_var * np.eye(d)
        cov_inv = np.linalg.inv(cov_reg)
        Z_far = scorer.scaler_.transform(X_far) - np.mean(Z, axis=0)
        exact = np.sqrt(np.sum((Z_far @ cov_inv) * Z_far, axis=1))
        np.testing.assert_allclose(d_far, exact, rtol=1e-9, atol=1e-9)

        # Perturbing row 1 of X_test must NOT affect row 0 score
        X_mix = np.vstack([X_in[:1], X_far * 1e4])
        self.assertAlmostEqual(
            float(scorer.score_mahalanobis_distance(X_mix)[0]),
            float(d_in[0]),
            places=12,
        )
        self.assertAlmostEqual(
            float(scorer.score_cosine_distance(X_mix)[0]),
            float(scorer.score_cosine_distance(X_in)[0]),
            places=12,
        )

    def test_tie_safe_aurc_and_risk_coverage_exact_properties(self) -> None:
        # 1. Constant uncertainty -> AURC == overall risk, permutation-invariant
        losses = [0.0, 1.0, 0.0, 1.0]
        const_u = [0.5, 0.5, 0.5, 0.5]
        res_const = compute_tie_safe_aurc(losses, const_u)
        self.assertAlmostEqual(res_const["aurc"], 0.5, places=12)
        # Oracle has 2 zeros then 2 ones -> risks [0, 0, 1/3, 2/4] -> mean = (1/3 + 0.5)/4 = 5/24
        self.assertAlmostEqual(res_const["oracle_aurc"], (1.0 / 3.0 + 0.5) / 4.0, places=12)
        self.assertAlmostEqual(res_const["e_aurc"], 0.5 - (1.0 / 3.0 + 0.5) / 4.0, places=12)

        # 2. Perfect uncertainty ordering -> E-AURC == 0
        perfect_u = [0.1, 0.9, 0.2, 0.8]
        res_perf = compute_tie_safe_aurc(losses, perfect_u)
        self.assertAlmostEqual(res_perf["e_aurc"], 0.0, places=12)

        # 3. Risk-coverage curve monotonicity for perfect ordering
        y_true = [0, 1, 0, 1]
        y_prob = [0.1, 0.2, 0.2, 0.3]  # 0 and 2 correct; 1 and 3 wrong
        pts = compute_risk_coverage_points(y_true, y_prob, perfect_u, coverages=(1.0, 0.5))
        self.assertAlmostEqual(pts[0]["selective_error_rate"], 0.5, places=12)
        self.assertAlmostEqual(pts[1]["selective_error_rate"], 0.0, places=12)

        # 4. Homology distance & entropy bounds
        h_dist = compute_train_nn_homology_distance(["A", "B"], ["C"], {("A", "C"): 0.75, ("B", "C"): 0.40})
        self.assertAlmostEqual(float(h_dist[0]), 0.25, places=12)
        ent = compute_binary_entropy([0.0, 0.5, 1.0])
        self.assertAlmostEqual(float(ent[1]), 1.0, places=6)
        self.assertLess(float(ent[0]), 1e-4)

        # 5. Inner-OOF threshold selector picks shifted threshold cleanly
        yt = np.array([0, 0, 0, 0, 1, 1, 1, 1])
        yp = np.array([0.05, 0.10, 0.12, 0.15, 0.25, 0.30, 0.35, 0.40])
        t_sel = select_inner_oof_threshold(yp, yt)
        self.assertGreater(t_sel, 0.15)
        self.assertLessEqual(t_sel, 0.25)


if __name__ == "__main__":
    unittest.main()
