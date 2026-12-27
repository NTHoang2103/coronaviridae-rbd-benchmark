"""Unit and Gate 4 integration reproducibility tests for Checkpoint 4.4."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import tempfile
import unittest

from src.benchmark.consolidate_results import (
    ASSAY_STRATIFIED_COLUMNS,
    build_protocol_shift_highlights,
    compute_dec07_assay_stratified_metrics,
    main as consolidate_main,
)
from src.benchmark.evaluator import (
    OOF_SUMMARY_COLUMNS,
    PREDICTION_COLUMNS,
    RAW_FOLD_METRIC_COLUMNS,
    load_benchmark_config,
)
from src.curation.inspect_sources import audit_against_manifest, compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns

V = PROJECT_DATASET_VERSION
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"
CONFIG_PATH = Path(f"src/benchmark/config_{V}.yaml")
CANONICAL_RAW_CSV = Path("results/benchmark_raw_metrics.csv")
UNIFIED_PREDS_CSV = Path(f"results/benchmark_predictions_{V}.csv")
UNIFIED_OOF_CSV = Path(f"results/benchmark_oof_summary_{V}.csv")
ASSAY_CSV = Path(f"results/benchmark_assay_stratified_{V}.csv")
MASTER_MANIFEST_JSON = Path(f"results/benchmark_run_manifest_{V}.json")
GATE4_REPORT_MD = Path(f"results/phase4_benchmark_report_{V}.md")


class TestConsolidationLogicOffline(unittest.TestCase):
    """Offline unit tests for DEC-07 assay stratification and CLI overwrite refusal."""

    def test_assay_stratified_skips_single_class_and_computes_valid_binary_strata(self) -> None:
        bench = {
            "U1": {"binds_hACE2_assay_categories": "biochemical_binding;functional_entry"},
            "U2": {"binds_hACE2_assay_categories": "biochemical_binding;functional_entry"},
            "U3": {"binds_hACE2_assay_categories": "functional_entry"},
            "U4": {"binds_hACE2_assay_categories": "biochemical_binding"},
        }
        preds = [
            {
                "dataset_version": V,
                "model_id": "toy",
                "model_family": "classical_tabular",
                "protocol": "sequence_similarity",
                "variant": "sim_80",
                "target_receptor": "hACE2",
                "unique_rbd_sequence_id": "U1",
                "y_true": "1",
                "y_prob": "0.90",
            },
            {
                "dataset_version": V,
                "model_id": "toy",
                "model_family": "classical_tabular",
                "protocol": "sequence_similarity",
                "variant": "sim_80",
                "target_receptor": "hACE2",
                "unique_rbd_sequence_id": "U2",
                "y_true": "0",
                "y_prob": "0.10",
            },
            {
                "dataset_version": V,
                "model_id": "toy",
                "model_family": "classical_tabular",
                "protocol": "sequence_similarity",
                "variant": "sim_80",
                "target_receptor": "hACE2",
                "unique_rbd_sequence_id": "U3",
                "y_true": "0",
                "y_prob": "0.20",
            },
            {
                "dataset_version": V,
                "model_id": "toy",
                "model_family": "classical_tabular",
                "protocol": "sequence_similarity",
                "variant": "sim_80",
                "target_receptor": "hACE2",
                "unique_rbd_sequence_id": "U4",
                "y_true": "0",
                "y_prob": "0.30",
            },
        ]
        out = compute_dec07_assay_stratified_metrics(preds, bench, n_bootstrap=100, bootstrap_seed=42)
        by_s = {r["assay_stratum"]: r for r in out}
        self.assertEqual(
            set(by_s.keys()),
            {"biochemical_supported", "functional_entry_supported", "dual_evidenced"},
        )
        self.assertEqual(by_s["biochemical_supported"]["n_eval_samples"], "3")
        self.assertEqual(by_s["functional_entry_supported"]["n_eval_samples"], "3")
        self.assertEqual(by_s["dual_evidenced"]["n_eval_samples"], "2")
        self.assertAlmostEqual(float(by_s["dual_evidenced"]["pr_auc"]), 1.0)

    def test_consolidate_cli_refuses_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            existing = tmp / "benchmark_raw_metrics.csv"
            existing.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                consolidate_main(
                    [
                        "--config",
                        str(CONFIG_PATH),
                        "--results-dir",
                        str(tmp),
                        "--log-file",
                        str(tmp / "run.log"),
                    ]
                )


class TestPhase4GateDeliverables(unittest.TestCase):
    """Exhaustive Gate 4 audit across all canonical Phase 4 deliverables on disk."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.config = load_benchmark_config(CONFIG_PATH)
        cls.manifest = json.loads(MASTER_MANIFEST_JSON.read_text(encoding="utf-8"))
        cls.report = GATE4_REPORT_MD.read_text(encoding="utf-8")
        with CANONICAL_RAW_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.raw_cols = tuple(r.fieldnames or ())
            cls.raw_rows = list(r)
        with UNIFIED_PREDS_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.pred_cols = tuple(r.fieldnames or ())
            cls.pred_rows = list(r)
        with UNIFIED_OOF_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.oof_cols = tuple(r.fieldnames or ())
            cls.oof_rows = list(r)
        with ASSAY_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.assay_cols = tuple(r.fieldnames or ())
            cls.assay_rows = list(r)

    def test_schemas_exact_counts_zero_duplicate_runs_and_all_22_models_present(self) -> None:
        self.assertEqual(validate_columns(self.raw_cols, RAW_FOLD_METRIC_COLUMNS), [])
        self.assertEqual(validate_columns(self.pred_cols, PREDICTION_COLUMNS), [])
        self.assertEqual(validate_columns(self.oof_cols, OOF_SUMMARY_COLUMNS), [])
        self.assertEqual(validate_columns(self.assay_cols, ASSAY_STRATIFIED_COLUMNS), [])

        self.assertTrue(self.manifest["phase4_gate_ready_for_review"])
        self.assertTrue(self.manifest["all_pre_registered_models_accounted_for"])
        self.assertEqual(self.manifest["failed_or_omitted_runs_count"], 0)
        self.assertEqual(self.manifest["total_models"], 22)
        self.assertEqual(len(self.raw_rows), 2844)
        self.assertEqual(len(self.pred_rows), 41292)
        self.assertEqual(len(self.oof_rows), 308)
        self.assertEqual(len(self.assay_rows), 682)

        # Zero duplicate fold-run keys in canonical benchmark_raw_metrics.csv
        run_keys = {
            (
                r["model_id"],
                r["model_seed"],
                r["protocol"],
                r["variant"],
                r["target_receptor"],
                r["repeat_seed"],
                r["fold_id"],
            )
            for r in self.raw_rows
        }
        self.assertEqual(len(run_keys), len(self.raw_rows))

        # Every pre-registered model appears across all 14 protocol/variant/target groups
        expected_models = {
            m["model_id"] for m in self.config["models"]["checkpoint4_2_baselines"]
        } | {
            f"plm_{b['backbone_id']}_{p['probe_id']}"
            for b in self.config["models"]["checkpoint4_3_plms"]["backbones"]
            for p in self.config["models"]["checkpoint4_3_plms"]["probes"]
        }
        self.assertEqual(len(expected_models), 22)
        self.assertEqual({r["model_id"] for r in self.oof_rows}, expected_models)

    def test_all_manifest_sha256_digests_and_highlights_match_disk(self) -> None:
        self.assertEqual(compute_sha256(CONFIG_PATH), self.manifest["config_sha256"])
        for info in self.manifest["component_manifests"].values():
            p = Path(info["path"])
            self.assertTrue(p.exists(), f"Missing component manifest: {p}")
            self.assertEqual(compute_sha256(p), info["sha256"])

        for rel_path, expected_sha in self.manifest["canonical_output_sha256"].items():
            p = Path(rel_path)
            self.assertTrue(p.exists(), f"Missing canonical Phase 4 output: {p}")
            self.assertEqual(compute_sha256(p), expected_sha)

        # Live rebuild of protocol highlights matches master manifest exactly
        self.assertEqual(
            build_protocol_shift_highlights(self.oof_rows), self.manifest["highlights"]
        )

    def test_gate4_report_completeness_and_dec02_dec12_compliance(self) -> None:
        for phrase in (
            "DEC-02",
            "DEC-07",
            "DEC-12",
            "ĐÃ PHÊ DUYỆT GATE GĐ 4",
            "benchmark_raw_metrics.csv",
            "benchmark_assay_stratified_v1.1.csv",
            "reference-database similarity",
            "potential exposure proxy",
            "plm_esm2_150m_logreg",
            "homology_blosum62_simkernel",
        ):
            self.assertIn(phrase, self.report)
        # Never claim confirmed pretraining leakage without an official snapshot manifest
        self.assertNotIn("là bằng chứng pretraining leakage", self.report.lower())

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean, f"Raw data immutability violated: {audit}")


if __name__ == "__main__":
    unittest.main()
