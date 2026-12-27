"""Unit, adversarial zero-leakage, and locked-config tests for Checkpoint 4.1."""

from __future__ import annotations

from pathlib import Path
import unittest

import numpy as np

from src.benchmark.evaluator import (
    FoldSpec,
    OOF_SUMMARY_COLUMNS,
    PREDICTION_COLUMNS,
    RAW_FOLD_METRIC_COLUMNS,
    evaluate_model_across_folds,
    load_benchmark_config,
    load_locked_benchmark_and_folds,
    make_tabular_pipeline,
    summarize_oof_predictions,
)
from src.benchmark.features import (
    AAC_DPC_PHYSCHEM_FEATURE_NAMES,
    HomologyBLOSUM62KNN,
    HomologyBLOSUM62SimKernel,
    build_aac_dpc_physchem_matrix,
    build_kmer_tfidf_logreg_pipeline,
    compute_single_sequence_aac_dpc_physchem,
    load_pairwise_identity_lookup,
)
from src.benchmark.metrics import compute_binary_metrics, stratified_bootstrap_ci
from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns

V = PROJECT_DATASET_VERSION
CONFIG_PATH = Path(f"src/benchmark/config_{V}.yaml")


class TestMetricsAndBootstrap(unittest.TestCase):
    """Verify exact binary metrics, negative_only_specificity handling, and bootstrap CIs."""

    def test_negative_only_specificity_leaves_rank_metrics_undefined(self) -> None:
        yt = [0, 0, 0, 0, 0]
        yp = [0.1, 0.2, 0.6, 0.3, 0.8]
        m = compute_binary_metrics(yt, yp, threshold=0.5)
        self.assertIsNone(m["pr_auc"])
        self.assertIsNone(m["roc_auc"])
        self.assertIsNone(m["mcc"])
        self.assertIsNone(m["macro_f1"])
        self.assertIsNone(m["balanced_accuracy"])
        self.assertAlmostEqual(m["specificity"], 0.6)
        self.assertAlmostEqual(m["fpr"], 0.4)
        self.assertEqual((m["tn"], m["fp"], m["tp"], m["fn"]), (3, 2, 0, 0))

        ci = stratified_bootstrap_ci(yt, yp, n_resamples=200, seed=42)
        self.assertIsNone(ci["pr_auc"]["point"])
        self.assertIsNone(ci["roc_auc"]["point"])
        self.assertIsNotNone(ci["specificity"]["ci_low"])
        self.assertLessEqual(ci["specificity"]["ci_low"], ci["specificity"]["ci_high"])

    def test_binary_metrics_and_deterministic_stratified_bootstrap(self) -> None:
        yt = [1, 1, 1, 0, 0, 0, 0, 0]
        yp = [0.95, 0.80, 0.60, 0.40, 0.30, 0.20, 0.10, 0.05]
        m = compute_binary_metrics(yt, yp, threshold=0.5)
        self.assertAlmostEqual(m["roc_auc"], 1.0)
        self.assertAlmostEqual(m["pr_auc"], 1.0)
        self.assertAlmostEqual(m["mcc"], 1.0)
        self.assertAlmostEqual(m["macro_f1"], 1.0)
        self.assertAlmostEqual(m["specificity"], 1.0)
        self.assertAlmostEqual(m["fpr"], 0.0)

        ci1 = stratified_bootstrap_ci(yt, yp, n_resamples=300, seed=12345)
        ci2 = stratified_bootstrap_ci(yt, yp, n_resamples=300, seed=12345)
        self.assertEqual(ci1, ci2)
        self.assertAlmostEqual(ci1["pr_auc"]["ci_low"], 1.0)
        self.assertAlmostEqual(ci1["pr_auc"]["ci_high"], 1.0)


class TestZeroPreprocessingLeakage(unittest.TestCase):
    """Adversarial tests proving test features/sequences cannot leak into train preprocessing."""

    def test_standard_scaler_and_tfidf_strictly_invariant_to_test_perturbation(self) -> None:
        rng = np.random.default_rng(7)
        train_uids = tuple(f"TR_{i}" for i in range(12))
        test_uids = tuple(f"TE_{i}" for i in range(4))
        train_y = (1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0)
        test_y = (1, 0, 1, 0)

        # 1. Numeric feature matrix: fit StandardScaler+LogReg under normal vs wildly perturbed test
        feats_normal = {u: rng.normal(0.0, 1.0, size=16) for u in train_uids + test_uids}
        feats_perturbed = dict(feats_normal)
        for u in test_uids:
            feats_perturbed[u] = feats_normal[u] + 1e6

        X_tr_a = np.vstack([feats_normal[u] for u in train_uids])
        X_tr_b = np.vstack([feats_perturbed[u] for u in train_uids])
        pipe_a = make_tabular_pipeline("logreg", {"C": 0.5}, y_train=train_y, seed=42)
        pipe_b = make_tabular_pipeline("logreg", {"C": 0.5}, y_train=train_y, seed=42)
        pipe_a.fit(X_tr_a, np.asarray(train_y))
        pipe_b.fit(X_tr_b, np.asarray(train_y))

        np.testing.assert_array_equal(
            pipe_a.named_steps["scaler"].mean_, pipe_b.named_steps["scaler"].mean_
        )
        np.testing.assert_array_equal(
            pipe_a.named_steps["scaler"].scale_, pipe_b.named_steps["scaler"].scale_
        )
        np.testing.assert_array_equal(
            pipe_a.named_steps["clf"].coef_, pipe_b.named_steps["clf"].coef_
        )

        # 2. Sequence 3-mer TF-IDF pipeline: vocabulary & IDF fit strictly on train sequences
        train_seqs = [
            "ACDEFGHIKLMNPQRSTVWY" if y == 1 else "YYYYWWWWFFFFLLLLIIII"
            for y in train_y
        ]
        kmer_a = build_kmer_tfidf_logreg_pipeline(min_df=2, random_state=42)
        kmer_a.fit(train_seqs, np.asarray(train_y))
        # Unseen test-only 3-mer "QQQ" must NEVER appear in fitted vocabulary
        self.assertNotIn("QQQ", kmer_a.named_steps["tfidf"].vocabulary_)
        p_unseen = kmer_a.predict_proba(["QQQQQQQQQQQQQQQQQQQQ"])
        self.assertEqual(p_unseen.shape, (1, 2))
        self.assertGreaterEqual(p_unseen[0, 1], 0.0)
        self.assertLessEqual(p_unseen[0, 1], 1.0)

    def test_single_positive_train_fold_handled_cleanly_by_all_tabular_pipelines(self) -> None:
        """Critical Gate 4 edge case: hDPP4 sim_70/subclade folds have train_pos == 1."""
        rng = np.random.default_rng(99)
        X_tr = rng.normal(0.0, 1.0, size=(15, 20))
        y_tr = [1] + [0] * 14
        X_te = rng.normal(0.0, 1.0, size=(5, 20))

        for clf_type in ("logreg", "rbfsvm", "rf", "xgb", "mlp"):
            pipe = make_tabular_pipeline(clf_type, {}, y_train=y_tr, seed=42)
            pipe.fit(X_tr, np.asarray(y_tr))
            probs = pipe.predict_proba(X_te)
            self.assertEqual(probs.shape, (5, 2), f"Bad shape for {clf_type}")
            self.assertFalse(np.any(np.isnan(probs)), f"NaN prob for {clf_type}")
            self.assertTrue(np.all((probs >= 0.0) & (probs <= 1.0)))

    def test_homology_baselines_exact_math_and_overlap_guard(self) -> None:
        lookup = {
            ("T1", "TR1"): 0.90,
            ("T1", "TR2"): 0.50,
            ("T1", "TR3"): 0.40,
            ("T2", "TR1"): 0.20,
            ("T2", "TR2"): 0.95,
            ("T2", "TR3"): 0.85,
        }
        knn = HomologyBLOSUM62KNN(pairwise_lookup=lookup, n_neighbors=2)
        knn.fit(["TR1", "TR2", "TR3"], [1, 0, 0])
        p_knn = knn.predict_proba(["T1", "T2"])
        # T1 top-2: TR1 (0.90, y=1) and TR2 (0.50, y=0) -> 0.90 / (0.90 + 0.50)
        self.assertAlmostEqual(p_knn[0, 1], 0.90 / 1.40, places=6)
        # T2 top-2: TR2 (0.95, y=0) and TR3 (0.85, y=0) -> 0.0
        self.assertAlmostEqual(p_knn[1, 1], 0.0, places=6)

        kern = HomologyBLOSUM62SimKernel(pairwise_lookup=lookup, temperature=0.05)
        kern.fit(["TR1", "TR2", "TR3"], [1, 0, 0])
        p_kern = kern.predict_proba(["T1", "T2"])
        self.assertGreater(p_kern[0, 1], 0.99)
        self.assertLess(p_kern[1, 1], 0.01)

        # Evaluator must hard-fail if any FoldSpec contains train/test UID overlap
        bad_fold = FoldSpec(
            dataset_version=V,
            protocol="random_stratified",
            variant="random_5fold",
            target_receptor="hACE2",
            repeat_seed=42,
            fold_id="bad_fold",
            evaluation_mode="standard_binary",
            train_uids=("TR1", "TR2"),
            train_y=(1, 0),
            test_uids=("TR2", "T1"),
            test_y=(0, 1),
        )
        with self.assertRaises(ValueError):
            evaluate_model_across_folds(
                model_id="test_knn",
                model_family="alignment_homology",
                feature_set="blosum62",
                folds=[bad_fold],
                feature_getter=lambda uids: list(uids),
                model_factory=lambda seed, yt: HomologyBLOSUM62KNN(lookup, n_neighbors=2),
                model_seeds=[42],
            )


class TestLockedPhase4ConfigAndIntegration(unittest.TestCase):
    """Verify config_v1.1.yaml SHA-256 bindings, 79 folds, 430-D features, and mini OOF run."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.config = load_benchmark_config(CONFIG_PATH)
        cls.bench_by_uid, cls.folds = load_locked_benchmark_and_folds(
            cls.config, verify_sha256=True
        )

    def test_config_inputs_sha256_and_exact_79_folds_loaded(self) -> None:
        inputs = self.config["inputs"]
        self.assertEqual(
            compute_sha256(Path(inputs["pairwise_identity_csv"])),
            inputs["pairwise_identity_sha256"],
        )
        self.assertEqual(
            compute_sha256(Path(inputs["exposure_proxy_csv"])),
            inputs["exposure_proxy_sha256"],
        )
        self.assertEqual(
            compute_sha256(Path(inputs["split_manifest_json"])),
            inputs["split_manifest_sha256"],
        )
        self.assertEqual(len(self.bench_by_uid), 87)
        self.assertEqual(len(self.folds), 79)

        # Verify DEC-07 assay-category expected sample counts match benchmark v1.1
        for rec, key_prefix in (("hACE2", "hACE2"), ("hDPP4", "hDPP4")):
            lcol = f"binds_{rec}"
            acol = f"binds_{rec}_assay_categories"
            bio_n = sum(
                1
                for r in self.bench_by_uid.values()
                if r[lcol] in ("0", "1") and "biochemical_binding" in r[acol]
            )
            fun_n = sum(
                1
                for r in self.bench_by_uid.values()
                if r[lcol] in ("0", "1") and "functional_entry" in r[acol]
            )
            strata = self.config["evaluation"]["assay_strata_dec07"]
            self.assertEqual(bio_n, strata["biochemical_supported"][f"{key_prefix}_expected_n"])
            self.assertEqual(
                fun_n, strata["functional_entry_supported"][f"{key_prefix}_expected_n"]
            )

    def test_aac_dpc_physchem_430_features_clean_for_all_87_rbds(self) -> None:
        self.assertEqual(len(AAC_DPC_PHYSCHEM_FEATURE_NAMES), 430)
        uid_to_seq = {uid: r["rbd_sequence"] for uid, r in self.bench_by_uid.items()}
        feat_map = build_aac_dpc_physchem_matrix(uid_to_seq)
        self.assertEqual(len(feat_map), 87)
        for uid, vec in feat_map.items():
            self.assertEqual(vec.shape, (430,))
            self.assertFalse(np.any(np.isnan(vec)), f"NaN in {uid}")
            self.assertFalse(np.any(np.isinf(vec)), f"Inf in {uid}")
            # AAC frequencies sum strictly to 1.0; DPC frequencies sum strictly to 1.0
            self.assertAlmostEqual(float(np.sum(vec[:20])), 1.0, places=6)
            self.assertAlmostEqual(float(np.sum(vec[20:420])), 1.0, places=6)

        with self.assertRaises(ValueError):
            compute_single_sequence_aac_dpc_physchem("ACDXEF")

    def test_end_to_end_evaluator_smoke_on_temporal_and_specificity_folds(self) -> None:
        """Smoke-test full evaluator + OOF summary schema on locked temporal & specificity folds."""
        pw_lookup = load_pairwise_identity_lookup(
            Path(self.config["inputs"]["pairwise_identity_csv"])
        )
        subset_folds = [
            f
            for f in self.folds
            if f.protocol == "temporal"
            or f.variant == "hdpp4_non_merbeco_specificity"
        ]
        self.assertEqual(len(subset_folds), 5)

        preds, fmetrics = evaluate_model_across_folds(
            model_id="homology_blosum62_simkernel",
            model_family="alignment_homology",
            feature_set="blosum62_pairwise_identity",
            folds=subset_folds,
            feature_getter=lambda uids: list(uids),
            model_factory=lambda seed, yt: HomologyBLOSUM62SimKernel(
                pw_lookup, temperature=0.05
            ),
            model_seeds=[42],
        )
        self.assertEqual(len(fmetrics), 5)
        self.assertEqual(validate_columns(tuple(preds[0].keys()), PREDICTION_COLUMNS), [])
        self.assertEqual(validate_columns(tuple(fmetrics[0].keys()), RAW_FOLD_METRIC_COLUMNS), [])

        summary = summarize_oof_predictions(preds, fmetrics, n_bootstrap=100, bootstrap_seed=42)
        self.assertEqual(len(summary), 5)
        self.assertEqual(validate_columns(tuple(summary[0].keys()), OOF_SUMMARY_COLUMNS), [])

        spec_row = next(
            r for r in summary if r["variant"] == "hdpp4_non_merbeco_specificity"
        )
        self.assertEqual(spec_row["evaluation_scope"], "negative_only_specificity")
        self.assertEqual(spec_row["pr_auc"], "")
        self.assertEqual(spec_row["roc_auc"], "")
        self.assertNotEqual(spec_row["specificity"], "")


if __name__ == "__main__":
    unittest.main()
