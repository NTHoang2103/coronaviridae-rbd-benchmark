"""Unit and integration tests for Checkpoint 5.1 statistical & error analysis."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import tempfile
import unittest

from src.analysis.error_and_reliability import (
    ERROR_STRATIFICATION_COLUMNS,
    EXPOSURE_CORRELATION_COLUMNS,
    HARD_CASES_COLUMNS,
    PROTOCOL_SHIFT_TEST_COLUMNS,
    benjamini_hochberg_fdr,
    compute_ece,
    main as analysis_main,
)
from src.curation.inspect_sources import audit_against_manifest, compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns

V = PROJECT_DATASET_VERSION
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"
CONFIG_PATH = Path(f"src/benchmark/config_{V}.yaml")
ANALYSIS_DIR = Path("results/analysis")
SHIFT_CSV = ANALYSIS_DIR / f"protocol_shift_tests_{V}.csv"
CORR_CSV = ANALYSIS_DIR / f"exposure_similarity_correlations_{V}.csv"
STRAT_CSV = ANALYSIS_DIR / f"error_stratification_{V}.csv"
HARD_CSV = ANALYSIS_DIR / f"hard_cases_retrospective_{V}.csv"
SUMMARY_JSON = ANALYSIS_DIR / f"analysis_summary_{V}.json"


class TestPhase5StatisticalPrimitives(unittest.TestCase):
    """Offline unit tests for BH-FDR, ECE, and CLI overwrite refusal."""

    def test_benjamini_hochberg_fdr_exact_values_and_none_handling(self) -> None:
        raw = [0.001, None, 0.04, 0.02, 0.50]
        adj = benjamini_hochberg_fdr(raw)
        self.assertIsNone(adj[1])
        # m=4 valid p-values sorted: [0.001, 0.02, 0.04, 0.50] -> [0.004, 0.04, 0.053333, 0.50]
        self.assertAlmostEqual(adj[0], 0.004, places=6)
        self.assertAlmostEqual(adj[3], 0.04, places=6)
        self.assertAlmostEqual(adj[2], 0.04 * 4 / 3, places=6)
        self.assertAlmostEqual(adj[4], 0.50, places=6)
        for p, q in zip(raw, adj):
            if p is not None and q is not None:
                self.assertGreaterEqual(q, p)
                self.assertLessEqual(q, 1.0)

    def test_compute_ece_perfect_vs_miscalibrated(self) -> None:
        # Perfectly calibrated: bin [0.8, 1.0] has prob 1.0 & label 1; bin [0.0, 0.2) has prob 0.0 & label 0
        self.assertAlmostEqual(compute_ece([0, 0, 1, 1], [0.0, 0.0, 1.0, 1.0], n_bins=5), 0.0)
        # All 4 samples predicted 0.90 but only 1 is positive -> |0.25 - 0.90| = 0.65
        self.assertAlmostEqual(compute_ece([1, 0, 0, 0], [0.9, 0.9, 0.9, 0.9], n_bins=5), 0.65)

    def test_cli_refuses_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            existing = tmp / f"protocol_shift_tests_{V}.csv"
            existing.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                analysis_main(
                    [
                        "--config",
                        str(CONFIG_PATH),
                        "--results-dir",
                        "results",
                        "--analysis-dir",
                        str(tmp),
                        "--log-file",
                        str(tmp / "run.log"),
                    ]
                )


class TestCheckpoint5_1AnalysisDeliverables(unittest.TestCase):
    """Exhaustive audit of Checkpoint 5.1 statistical tables, SHA-256, and DEC-02/DEC-12 flags."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))
        with SHIFT_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.shift_cols = tuple(r.fieldnames or ())
            cls.shift_rows = list(r)
        with CORR_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.corr_cols = tuple(r.fieldnames or ())
            cls.corr_rows = list(r)
        with STRAT_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.strat_cols = tuple(r.fieldnames or ())
            cls.strat_rows = list(r)
        with HARD_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.hard_cols = tuple(r.fieldnames or ())
            cls.hard_rows = list(r)

    def test_schemas_counts_and_sha256_digests(self) -> None:
        self.assertEqual(validate_columns(self.shift_cols, PROTOCOL_SHIFT_TEST_COLUMNS), [])
        self.assertEqual(validate_columns(self.corr_cols, EXPOSURE_CORRELATION_COLUMNS), [])
        self.assertEqual(validate_columns(self.strat_cols, ERROR_STRATIFICATION_COLUMNS), [])
        self.assertEqual(validate_columns(self.hard_cols, HARD_CASES_COLUMNS), [])

        self.assertEqual(len(self.shift_rows), self.summary["row_counts"]["protocol_shift_tests"])
        self.assertEqual(len(self.corr_rows), self.summary["row_counts"]["exposure_similarity_correlations"])
        self.assertEqual(len(self.strat_rows), self.summary["row_counts"]["error_stratification"])
        self.assertEqual(len(self.hard_rows), self.summary["row_counts"]["hard_cases_retrospective"])
        self.assertEqual(len(self.shift_rows), 192)
        self.assertEqual(len(self.corr_rows), 333)
        self.assertEqual(len(self.strat_rows), 1278)
        self.assertEqual(len(self.hard_rows), 484)

        for rel_path, expected_sha in self.summary["output_artifact_sha256"].items():
            self.assertEqual(compute_sha256(Path(rel_path)), expected_sha)

    def test_dec02_dec12_compliance_and_key_empirical_invariants(self) -> None:
        comp = self.summary["compliance"]
        self.assertTrue(comp["dec02_retrospective_only_no_hotspot_or_mutation_inference"])
        self.assertTrue(comp["dec12_observational_correlation_only_no_causal_pretraining_claim"])

        # Every single correlation row must carry strict non-causal observational label
        for r in self.corr_rows:
            self.assertEqual(r["causal_interpretation"], "observational_correlation_non_causal")
            if r["spearman_rho_vs_brier"]:
                rho = float(r["spearman_rho_vs_brier"])
                self.assertGreaterEqual(rho, -1.0 - 1e-6)
                self.assertLessEqual(rho, 1.0 + 1e-6)

        # Verify all 11 significant PR-AUC protocol shifts match protocol_shift_tests CSV
        sig_ids = {x["comparison_id"] for x in self.summary["significant_all22_pr_auc_shifts_fdr_lt_005"]}
        self.assertEqual(len(sig_ids), 11)
        self.assertIn("hACE2_random_vs_sim80", sig_ids)
        self.assertIn("hACE2_temporal2020_vs_sim80", sig_ids)
        self.assertIn("hDPP4_random_vs_subclade", sig_ids)

        # Verify all 6 stratification axes are represented
        axes = {r["stratification_axis"] for r in self.strat_rows}
        self.assertEqual(
            axes,
            {
                "clade_anchor",
                "assay_modality_DEC07",
                "label_measurement_support",
                "wetlab_publication_era",
                "sequence_vs_wetlab_lag_DEC12",
                "esm2_exposure_proxy_tier",
            },
        )

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean, f"Raw data immutability violated: {audit}")


if __name__ == "__main__":
    unittest.main()
