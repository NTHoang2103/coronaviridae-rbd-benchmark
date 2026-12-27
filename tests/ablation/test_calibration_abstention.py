"""Unit and deliverable tests for Checkpoint 6.2 calibration and selective abstention."""

from __future__ import annotations

import csv
from pathlib import Path
import tempfile
import unittest

from src.ablation.calibration import (
    CALIBRATION_PREDICTION_COLUMNS,
    CALIBRATION_RESULT_COLUMNS,
    main as cal_main,
)
from src.ablation.uncertainty_abstention import (
    ABSTENTION_COLUMNS,
    main as abs_main,
)
from src.curation.inspect_sources import audit_against_manifest
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns

V = PROJECT_DATASET_VERSION
CONFIG_PATH = Path(f"src/ablation/config_phase6_{V}.yaml")
ABLAT_DIR = Path("results/ablation")
CAL_PREDS = ABLAT_DIR / f"calibration_predictions_{V}.csv"
CAL_RESULTS = ABLAT_DIR / f"calibration_results_{V}.csv"
ABS_RESULTS = ABLAT_DIR / f"abstention_risk_coverage_{V}.csv"
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"


class TestCheckpoint6_2OverwriteGuards(unittest.TestCase):
    """CLI scripts refuse to overwrite existing files without --allow-overwrite."""

    def test_calibration_cli_refuses_overwrite(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            (p / f"calibration_results_{V}.csv").write_text("x", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                cal_main(["--config", str(CONFIG_PATH), "--out-dir", str(p), "--log-file", str(p / "c.log")])

    def test_abstention_cli_refuses_overwrite(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            (p / f"abstention_risk_coverage_{V}.csv").write_text("x", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                abs_main(["--config", str(CONFIG_PATH), "--ablation-dir", str(p), "--log-file", str(p / "a.log")])


class TestCheckpoint6_2Deliverables(unittest.TestCase):
    """Verify full schema, completeness, bounds, and Phase 4 continuity of Checkpoint 6.2."""

    def test_calibration_predictions_and_results_complete_and_valid(self) -> None:
        self.assertTrue(CAL_PREDS.exists(), f"Missing {CAL_PREDS}")
        self.assertTrue(CAL_RESULTS.exists(), f"Missing {CAL_RESULTS}")

        with CAL_PREDS.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            self.assertEqual(validate_columns(r.fieldnames or [], CALIBRATION_PREDICTION_COLUMNS), [])
            pred_rows = list(r)
        # Exact 1-to-1 alignment with Phase 4 benchmark_predictions_v1.1.csv (41,292 rows)
        self.assertEqual(len(pred_rows), 41_292)

        with CAL_RESULTS.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            self.assertEqual(validate_columns(r.fieldnames or [], CALIBRATION_RESULT_COLUMNS), [])
            res_rows = list(r)
        # 22 models x 14 protocol-target variants x 6 calibration methods = 1,848 rows
        self.assertEqual(len(res_rows), 22 * 14 * 6)
        self.assertEqual(len({row["model_id"] for row in res_rows}), 22)
        self.assertEqual(
            {row["calibration_method"] for row in res_rows},
            {
                "uncalibrated",
                "temperature_scaling",
                "platt_sigmoid",
                "isotonic",
                "uncalibrated_tuned_thresh",
                "platt_sigmoid_tuned_thresh",
            },
        )
        for row in res_rows:
            ece = float(row["ece"])
            brier = float(row["brier_score"])
            nll = float(row["nll"])
            self.assertGreaterEqual(ece, 0.0)
            self.assertLessEqual(ece, 1.0 + 1e-6)
            self.assertGreaterEqual(brier, 0.0)
            self.assertLessEqual(brier, 1.0 + 1e-6)
            self.assertGreaterEqual(nll, 0.0)
            if row["evaluation_scope"] == "negative_only_specificity":
                self.assertEqual(row["pr_auc"], "")
                self.assertEqual(row["roc_auc"], "")
                self.assertEqual(row["mcc"], "")

    def test_abstention_risk_coverage_complete_and_bounded(self) -> None:
        self.assertTrue(ABS_RESULTS.exists(), f"Missing {ABS_RESULTS}")
        with ABS_RESULTS.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            self.assertEqual(validate_columns(r.fieldnames or [], ABSTENTION_COLUMNS), [])
            rows = list(r)
        # (3 non-vector models x 4 methods + 19 vector models x 6 methods) x 14 variants x 6 coverages
        expected_rows = (3 * 4 + 19 * 6) * 14 * 6
        self.assertEqual(len(rows), expected_rows)
        for row in rows:
            aurc = float(row["aurc_error"])
            o_aurc = float(row["oracle_aurc_error"])
            e_aurc = float(row["e_aurc_error"])
            self.assertGreaterEqual(aurc, o_aurc - 1e-6)
            self.assertGreaterEqual(e_aurc, -1e-9)
            self.assertLessEqual(float(row["selective_error_rate"]), 1.0 + 1e-6)
            self.assertGreaterEqual(float(row["selective_error_rate"]), 0.0)

    def test_raw_data_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean)


if __name__ == "__main__":
    unittest.main()
