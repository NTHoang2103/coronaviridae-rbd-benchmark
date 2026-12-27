"""Unit and integration tests for Checkpoint 4.2 classical & homology baselines."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    f1_score,
    matthews_corrcoef,
    precision_score,
    recall_score,
    roc_auc_score,
)

from src.benchmark.evaluator import (
    OOF_SUMMARY_COLUMNS,
    PREDICTION_COLUMNS,
    RAW_FOLD_METRIC_COLUMNS,
    evaluate_model_across_folds,
    load_benchmark_config,
    load_locked_benchmark_and_folds,
)
from src.benchmark.features import HomologyBLOSUM62SimKernel, load_pairwise_identity_lookup
from src.benchmark.metrics import compute_binary_metrics
from src.benchmark.run_baselines import main as baselines_main
from src.curation.inspect_sources import audit_against_manifest, compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns

V = PROJECT_DATASET_VERSION
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"
CONFIG_PATH = Path(f"src/benchmark/config_{V}.yaml")
PREDS_CSV = Path(f"results/benchmark_predictions_baselines_{V}.csv")
RAW_METRICS_CSV = Path(f"results/benchmark_raw_metrics_baselines_{V}.csv")
OOF_SUMMARY_CSV = Path(f"results/benchmark_oof_summary_baselines_{V}.csv")
RUN_MANIFEST_JSON = Path(f"results/baselines_run_manifest_{V}.json")


class TestFastMetricsSklearnParityAndGuards(unittest.TestCase):
    """Verify fast NumPy/SciPy metrics match sklearn to <1e-12 and CLI guards hold."""

    def test_exact_parity_with_sklearn_including_heavy_ties(self) -> None:
        rng = np.random.default_rng(2026)
        cases = [
            # Continuous random probabilities
            (rng.integers(0, 2, size=50), rng.uniform(0.0, 1.0, size=50)),
            # Heavy tie probabilities (like k-NN outputs: 0.0, 0.33, 0.67, 1.0)
            (
                np.array([1, 1, 0, 1, 0, 0, 1, 0, 0, 0, 1, 0]),
                np.array([1.0, 0.5, 0.5, 0.5, 0.5, 0.0, 0.0, 0.0, 0.0, 0.25, 0.75, 0.75]),
            ),
            # All predictions negative (zero precision/recall edge case)
            (np.array([1, 1, 0, 0, 0, 0]), np.array([0.4, 0.3, 0.2, 0.1, 0.1, 0.05])),
        ]
        for yt, yp in cases:
            m = compute_binary_metrics(yt, yp, threshold=0.5)
            yhat = (yp >= 0.5).astype(int)
            self.assertAlmostEqual(m["roc_auc"], roc_auc_score(yt, yp), places=12)
            self.assertAlmostEqual(m["pr_auc"], average_precision_score(yt, yp), places=12)
            self.assertAlmostEqual(m["mcc"], matthews_corrcoef(yt, yhat), places=12)
            self.assertAlmostEqual(
                m["macro_f1"], f1_score(yt, yhat, average="macro", zero_division=0), places=12
            )
            self.assertAlmostEqual(
                m["balanced_accuracy"], balanced_accuracy_score(yt, yhat), places=12
            )
            self.assertAlmostEqual(m["brier_score"], brier_score_loss(yt, yp), places=12)
            self.assertAlmostEqual(
                m["precision"], precision_score(yt, yhat, zero_division=0), places=12
            )
            self.assertAlmostEqual(
                m["sensitivity"], recall_score(yt, yhat, zero_division=0), places=12
            )

    def test_run_baselines_cli_refuses_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            existing = tmp / f"benchmark_oof_summary_baselines_{V}.csv"
            existing.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                baselines_main(
                    [
                        "--config",
                        str(CONFIG_PATH),
                        "--out-dir",
                        str(tmp),
                        "--log-file",
                        str(tmp / "run.log"),
                    ]
                )


class TestCheckpoint4_2BaselinesOutputs(unittest.TestCase):
    """Exhaustive integrity, schema, SHA-256, and reproducibility audit of Checkpoint 4.2."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.config = load_benchmark_config(CONFIG_PATH)
        cls.manifest = json.loads(RUN_MANIFEST_JSON.read_text(encoding="utf-8"))
        with PREDS_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.pred_cols = tuple(r.fieldnames or ())
            cls.pred_rows = list(r)
        with RAW_METRICS_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.raw_cols = tuple(r.fieldnames or ())
            cls.raw_rows = list(r)
        with OOF_SUMMARY_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.oof_cols = tuple(r.fieldnames or ())
            cls.oof_rows = list(r)

    def test_schemas_counts_and_sha256_digests(self) -> None:
        self.assertEqual(validate_columns(self.pred_cols, PREDICTION_COLUMNS), [])
        self.assertEqual(validate_columns(self.raw_cols, RAW_FOLD_METRIC_COLUMNS), [])
        self.assertEqual(validate_columns(self.oof_cols, OOF_SUMMARY_COLUMNS), [])

        # 5 det models (1 seed) + 2 sto models (3 seeds) = 11 model-seed runs x 79 folds = 869
        self.assertEqual(self.manifest["total_models"], 7)
        self.assertEqual(self.manifest["total_folds_per_seed"], 79)
        self.assertEqual(self.manifest["total_fold_runs"], 869)
        self.assertEqual(len(self.raw_rows), 869)
        self.assertEqual(len(self.pred_rows), 12617)
        # 7 models x 14 (protocol, variant, target_receptor) groups = 98
        self.assertEqual(len(self.oof_rows), 98)

        # Verify SHA-256 bindings for config and all 3 CSV outputs
        self.assertEqual(compute_sha256(CONFIG_PATH), self.manifest["config_sha256"])
        for rel_path, expected_sha in self.manifest["output_artifact_sha256"].items():
            self.assertEqual(compute_sha256(Path(rel_path)), expected_sha)

    def test_predictions_valid_probabilities_and_negative_only_handling(self) -> None:
        for row in self.pred_rows:
            p = float(row["y_prob"])
            self.assertGreaterEqual(p, 0.0)
            self.assertLessEqual(p, 1.0)
            self.assertIn(row["y_true"], ("0", "1"))
            self.assertIn(row["y_pred"], ("0", "1"))

        spec_rows = [
            r for r in self.oof_rows if r["variant"] == "hdpp4_non_merbeco_specificity"
        ]
        self.assertEqual(len(spec_rows), 7)
        for r in spec_rows:
            self.assertEqual(r["evaluation_scope"], "negative_only_specificity")
            self.assertEqual(r["n_eval_samples"], "33")
            self.assertEqual(r["n_pos"], "0")
            self.assertEqual(r["pr_auc"], "")
            self.assertEqual(r["roc_auc"], "")
            self.assertNotEqual(r["specificity"], "")
            self.assertNotEqual(r["fpr"], "")

        binary_rows = [
            r for r in self.oof_rows if r["evaluation_scope"] == "binary_classification"
        ]
        self.assertEqual(len(binary_rows), 91)
        for r in binary_rows:
            for col in ("pr_auc", "roc_auc", "mcc", "macro_f1", "brier_score"):
                self.assertNotEqual(r[col], "", f"Missing {col} on {r['model_id']}/{r['variant']}")
            # Verify CI ordering: low <= high
            self.assertLessEqual(float(r["pr_auc_ci_low"]), float(r["pr_auc_ci_high"]))
            self.assertLessEqual(float(r["roc_auc_ci_low"]), float(r["roc_auc_ci_high"]))

    def test_live_rerun_matches_saved_deterministic_baseline_predictions(self) -> None:
        """Independently rerun homology_blosum62_simkernel across all 79 folds and match disk."""
        _, folds = load_locked_benchmark_and_folds(self.config, verify_sha256=True)
        pw_lookup = load_pairwise_identity_lookup(
            Path(self.config["inputs"]["pairwise_identity_csv"])
        )
        live_preds, live_raw = evaluate_model_across_folds(
            model_id="homology_blosum62_simkernel",
            model_family="alignment_homology",
            feature_set="blosum62_pairwise_identity",
            folds=folds,
            feature_getter=lambda uids: list(uids),
            model_factory=lambda seed, yt: HomologyBLOSUM62SimKernel(
                pw_lookup, temperature=0.05
            ),
            model_seeds=[42],
        )
        saved_preds = [
            r for r in self.pred_rows if r["model_id"] == "homology_blosum62_simkernel"
        ]
        saved_raw = [
            r for r in self.raw_rows if r["model_id"] == "homology_blosum62_simkernel"
        ]
        self.assertEqual(live_preds, saved_preds)
        self.assertEqual(live_raw, saved_raw)

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean, f"Raw data immutability violated: {audit}")


if __name__ == "__main__":
    unittest.main()
