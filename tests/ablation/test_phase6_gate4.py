"""Checkpoint 6.4 & Gate 4 audit tests: canonical CSV, stat tests, figures, SHA-256, and report compliance."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import re
import tempfile
import unittest

from src.ablation.consolidate_and_plot import (
    CANONICAL_ABLATION_COLUMNS,
    STAT_TEST_COLUMNS,
    main as consolidate_main,
)
from src.curation.inspect_sources import audit_against_manifest, compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns

V = PROJECT_DATASET_VERSION
CONFIG_PATH = Path(f"src/ablation/config_phase6_{V}.yaml")
RESULTS_DIR = Path("results")
ABLAT_DIR = RESULTS_DIR / "ablation"
FIG_DIR = RESULTS_DIR / "figures"
CANONICAL_CSV = RESULTS_DIR / "ablation_results.csv"
STAT_CSV = ABLAT_DIR / f"ablation_statistical_tests_{V}.csv"
MANIFEST_JSON = ABLAT_DIR / f"phase6_ablation_manifest_{V}.json"
REPORT_MD = RESULTS_DIR / f"phase6_ablation_report_{V}.md"
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"


class TestCheckpoint6_4OverwriteGuard(unittest.TestCase):
    """CLI refuses overwrite without explicit --allow-overwrite flag."""

    def test_consolidate_refuses_overwrite(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            (p / "ablation_results.csv").write_text("x", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                consolidate_main(
                    [
                        "--config",
                        str(CONFIG_PATH),
                        "--results-dir",
                        str(p),
                        "--ablation-dir",
                        str(p),
                        "--figures-dir",
                        str(p),
                        "--log-file",
                        str(p / "c.log"),
                    ]
                )


class TestCheckpoint6_4AndGate4Deliverables(unittest.TestCase):
    """Exhaustive verification of Gate 4 artifacts, SHA-256 hashes, figures, and compliance."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.manifest = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))

    def test_canonical_ablation_results_csv_complete_and_valid(self) -> None:
        self.assertTrue(CANONICAL_CSV.exists(), f"Missing {CANONICAL_CSV}")
        with CANONICAL_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            self.assertEqual(validate_columns(r.fieldnames or [], CANONICAL_ABLATION_COLUMNS), [])
            rows = list(r)
        self.assertEqual(len(rows), self.manifest["row_counts"]["ablation_results_csv"])
        modules = {row["experiment_module"] for row in rows}
        self.assertEqual(
            modules,
            {
                "calibration",
                "abstention",
                "A1_identity_and_linkage",
                "A2_qc_and_label_policy",
                "A3_duplicate_handling",
                "A4a_class_imbalance",
                "A4b_high_dim_pca",
                "A4c_logreg_l2_sweep",
            },
        )

    def test_statistical_tests_csv_valid_fdr_bounds(self) -> None:
        self.assertTrue(STAT_CSV.exists(), f"Missing {STAT_CSV}")
        with STAT_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            self.assertEqual(validate_columns(r.fieldnames or [], STAT_TEST_COLUMNS), [])
            rows = list(r)
        self.assertEqual(len(rows), self.manifest["row_counts"]["ablation_statistical_tests_csv"])
        self.assertGreater(len(rows), 100)
        for row in rows:
            if row["p_value_raw"] != "":
                p = float(row["p_value_raw"])
                qf = float(row["p_value_bh_fdr_family"])
                qg = float(row["p_value_bh_fdr_global"])
                self.assertGreaterEqual(p, 0.0)
                self.assertLessEqual(p, 1.0)
                self.assertGreaterEqual(qf, p - 1e-6)
                self.assertLessEqual(qf, 1.0 + 1e-9)
                self.assertGreaterEqual(qg, p - 1e-6)
                self.assertLessEqual(qg, 1.0 + 1e-9)

    def test_manifest_sha256_and_figures_integrity(self) -> None:
        for rel_path, expected_sha in self.manifest["output_artifact_sha256"].items():
            p = Path(rel_path)
            self.assertTrue(p.exists(), f"Missing artifact in manifest: {rel_path}")
            self.assertEqual(compute_sha256(p), expected_sha, f"SHA-256 mismatch: {rel_path}")

        for rel_path, expected_sha in self.manifest["code_sha256"].items():
            p = Path(rel_path)
            self.assertTrue(p.exists(), f"Missing code file in manifest: {rel_path}")
            self.assertEqual(compute_sha256(p), expected_sha, f"Code SHA-256 mismatch: {rel_path}")

        for fig_base in (
            f"fig5_calibration_and_abstention_{V}",
            f"fig6_sensitivity_and_ablations_{V}",
        ):
            png = FIG_DIR / f"{fig_base}.png"
            pdf = FIG_DIR / f"{fig_base}.pdf"
            self.assertGreater(png.stat().st_size, 50_000)
            self.assertGreater(pdf.stat().st_size, 25_000)
            self.assertEqual(png.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")
            self.assertEqual(pdf.read_bytes()[:5], b"%PDF-")

        comp = self.manifest["compliance"]
        self.assertTrue(comp["dec02_retrospective_methodology_only_no_sequence_optimization_or_screening"])
        self.assertTrue(comp["dec07_strict_consensus_preserved_conflicts_diagnostic_only"])
        self.assertTrue(comp["dec09_deduplication_preserved_naive_simulation_only"])
        self.assertTrue(comp["dec12_neutral_observational_terminology_no_causal_leakage_claim"])
        self.assertTrue(comp["zero_preprocessing_and_calibration_leakage"])

    def test_phase6_report_links_hashes_and_biosafety_compliance(self) -> None:
        self.assertTrue(REPORT_MD.exists(), f"Missing {REPORT_MD}")
        text = REPORT_MD.read_text(encoding="utf-8")
        text_lower = text.lower()
        self.assertGreater(len(text), 5_000)
        for marker in ("Gate 4", "DEC-02", "DEC-07", "DEC-09", "DEC-12", "ablation_results.csv"):
            self.assertIn(marker, text, f"Missing marker {marker!r} in {REPORT_MD}")

        # Verify all relative markdown links resolve
        links = re.findall(r"\[[^\]]+\]\(([^)]+)\)", text)
        self.assertGreaterEqual(len(links), 10)
        for raw_target in links:
            if raw_target.startswith(("http://", "https://", "mailto:", "#")):
                continue
            target_no_anchor = raw_target.split("#", 1)[0]
            resolved = (RESULTS_DIR / target_no_anchor).resolve()
            self.assertTrue(resolved.exists(), f"Broken link in {REPORT_MD}: {raw_target!r} -> {resolved}")

        # Verify SHA-256 prefixes of key outputs appear in report
        for key in (
            "results/ablation_results.csv",
            f"results/ablation/ablation_statistical_tests_{V}.csv",
            f"results/figures/fig5_calibration_and_abstention_{V}.png",
            f"results/figures/fig6_sensitivity_and_ablations_{V}.png",
        ):
            prefix = self.manifest["output_artifact_sha256"][key][:16]
            self.assertIn(f"`{prefix}`", text, f"Missing/mismatched SHA-256 prefix for {key}")

        # Zero prohibited affirmative claims (DEC-02 / DEC-12)
        for bad in (
            "confirmed pretraining leakage",
            "proves pretraining leakage",
            "recommended mutation",
            "gain-of-function",
            "hotspot for enhancing",
        ):
            self.assertNotIn(bad, text_lower, f"Prohibited phrase {bad!r} found in {REPORT_MD}")

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean)


if __name__ == "__main__":
    unittest.main()
