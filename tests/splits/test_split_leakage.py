"""Unit and integration leakage tests for Checkpoint 3.2 locked split indices."""

from __future__ import annotations

import copy
import csv
import json
from pathlib import Path
import tempfile
import unittest

import yaml

from src.curation.inspect_sources import audit_against_manifest, compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns
from src.splits.audit_splits import audit_split_tables, main as audit_splits_main
from src.splits.build_splits import (
    SPLIT_ASSIGNMENT_COLUMNS,
    build_all_splits,
    main as build_splits_main,
)

V = PROJECT_DATASET_VERSION
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"
BENCHMARK_CSV = Path(f"data/processed/coronaviridae_rbd_benchmark_{V}.csv")
DUP_MAPPING_CSV = Path("data/processed/duplicate_mapping.csv")
PAIRWISE_CSV = Path(f"data/splits/pairwise_identity_{V}.csv")
CLUSTERS_CSV = Path(f"data/splits/similarity_clusters_{V}.csv")
SPLIT_CONFIG_YAML = Path(f"data/splits/split_config_{V}.yaml")
SPLIT_MANIFEST_JSON = Path(f"data/splits/split_index_manifest_{V}.json")
LEAKAGE_AUDIT_JSON = Path(f"data/splits/split_leakage_audit_{V}.json")
PROTOCOLS = (
    "random_stratified",
    "sequence_similarity",
    "temporal",
    "clade_held_out",
)


def _load_all_inputs() -> tuple[
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    dict,
    dict[str, list[dict[str, str]]],
]:
    with BENCHMARK_CSV.open("r", encoding="utf-8", newline="") as f:
        bench_rows = list(csv.DictReader(f))
    with DUP_MAPPING_CSV.open("r", encoding="utf-8", newline="") as f:
        dup_rows = list(csv.DictReader(f))
    with PAIRWISE_CSV.open("r", encoding="utf-8", newline="") as f:
        pw_rows = list(csv.DictReader(f))
    with CLUSTERS_CSV.open("r", encoding="utf-8", newline="") as f:
        cl_rows = list(csv.DictReader(f))
    config = yaml.safe_load(SPLIT_CONFIG_YAML.read_text(encoding="utf-8"))
    tables: dict[str, list[dict[str, str]]] = {}
    for proto in PROTOCOLS:
        with Path(f"data/splits/splits_{proto}_{V}.csv").open(
            "r", encoding="utf-8", newline=""
        ) as f:
            tables[proto] = list(csv.DictReader(f))
    return bench_rows, dup_rows, pw_rows, cl_rows, config, tables


class TestSplitLeakageAuditorDetection(unittest.TestCase):
    """Adversarial unit tests proving audit_split_tables catches every leakage class."""

    @classmethod
    def setUpClass(cls) -> None:
        (
            cls.bench_rows,
            cls.dup_rows,
            cls.pw_rows,
            cls.cl_rows,
            cls.config,
            cls.clean_tables,
        ) = _load_all_inputs()
        cls.bench_by_uid = {
            r["unique_rbd_sequence_id"]: r for r in cls.bench_rows
        }

    def _run_audit(self, mutated_tables: dict[str, list[dict[str, str]]]) -> dict:
        return audit_split_tables(
            mutated_tables,
            self.bench_rows,
            self.dup_rows,
            self.pw_rows,
            self.cl_rows,
            self.config,
        )

    def test_detects_train_test_uid_overlap_and_duplicate_leakage(self) -> None:
        tables = copy.deepcopy(self.clean_tables)
        # Copy a train row into test for random_stratified fold_0
        target_row = next(
            r
            for r in tables["random_stratified"]
            if r["target_receptor"] == "hACE2"
            and r["repeat_seed"] == "42"
            and r["fold_id"] == "fold_0"
            and r["role"] == "train"
        )
        leaked = dict(target_row)
        leaked["role"] = "test"
        tables["random_stratified"].append(leaked)

        report = self._run_audit(tables)
        self.assertFalse(report["all_leakage_checks_passed"])
        joined = "\n".join(report["violations"])
        self.assertIn("train/test UID overlap", joined)
        self.assertIn("identical rbd_sequence leaked", joined)

    def test_detects_sequence_similarity_cluster_and_threshold_violation(self) -> None:
        tables = copy.deepcopy(self.clean_tables)
        # Find a cluster_80 containing >=2 hACE2 samples inside train of sim_80 fold_0,
        # move one of them into test -> splits the cluster across train/test & >=0.80 pid.
        f0 = [
            r
            for r in tables["sequence_similarity"]
            if r["variant"] == "sim_80"
            and r["target_receptor"] == "hACE2"
            and r["fold_id"] == "fold_0"
        ]
        by_group: dict[str, list[dict[str, str]]] = {}
        for r in f0:
            if r["role"] == "train":
                by_group.setdefault(r["group_key"], []).append(r)
        multi_group = next(rows for rows in by_group.values() if len(rows) >= 2)
        multi_group[0]["role"] = "test"

        report = self._run_audit(tables)
        self.assertFalse(report["all_leakage_checks_passed"])
        joined = "\n".join(report["violations"])
        self.assertIn("shared cluster_80", joined)
        self.assertIn("similarity threshold violated", joined)

    def test_detects_temporal_future_year_leakage(self) -> None:
        tables = copy.deepcopy(self.clean_tables)
        future_row = next(
            r
            for r in tables["temporal"]
            if r["variant"] == "temporal_cutoff_2020"
            and r["target_receptor"] == "hACE2"
            and r["role"] == "test"
        )
        future_row["role"] = "train"

        report = self._run_audit(tables)
        self.assertFalse(report["all_leakage_checks_passed"])
        self.assertIn("temporal leakage", "\n".join(report["violations"]))

    def test_detects_clade_held_out_anchor_and_subclade_leakage(self) -> None:
        tables = copy.deepcopy(self.clean_tables)
        # Swap one held-out MERBECO_MERS hACE2 sample into train
        anchor_row = next(
            r
            for r in tables["clade_held_out"]
            if r["variant"] == "clade_anchor_loco"
            and r["fold_id"] == "clade_MERBECO_MERS"
            and r["role"] == "test"
        )
        anchor_row["role"] = "train"

        # Swap one held-out hDPP4 Merbeco subclade sample into train
        subclade_row = next(
            r
            for r in tables["clade_held_out"]
            if r["variant"] == "hdpp4_merbeco_subclade"
            and r["fold_id"] == "hdpp4_merbeco_HKU4_lineage"
            and r["role"] == "test"
        )
        subclade_row["role"] = "train"

        report = self._run_audit(tables)
        self.assertFalse(report["all_leakage_checks_passed"])
        joined = "\n".join(report["violations"])
        self.assertIn("shared reference_anchor_id", joined)
        self.assertIn("shared subgenus_or_clade", joined)

    def test_detects_conflict_uid_and_mutated_label(self) -> None:
        tables = copy.deepcopy(self.clean_tables)
        conflict_uid = next(
            r["unique_rbd_sequence_id"]
            for r in self.bench_rows
            if r["binds_hACE2"] == "CONFLICT"
        )
        sample_row = next(
            r
            for r in tables["temporal"]
            if r["variant"] == "temporal_cutoff_2020"
            and r["target_receptor"] == "hACE2"
            and r["role"] == "train"
        )
        # Inject mutated label on one row and add a CONFLICT UID row
        sample_row["label"] = "0" if sample_row["label"] == "1" else "1"
        bad_row = dict(sample_row)
        bad_row["unique_rbd_sequence_id"] = conflict_uid
        bad_row["label"] = "0"
        tables["temporal"].append(bad_row)

        report = self._run_audit(tables)
        self.assertFalse(report["all_leakage_checks_passed"])
        joined = "\n".join(report["violations"])
        self.assertIn("label mismatch", joined)
        self.assertIn("is not a strict binary sample", joined)

    def test_clis_refuse_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            existing_split = tmp / f"splits_random_stratified_{V}.csv"
            existing_split.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                build_splits_main(
                    [
                        "--config",
                        str(SPLIT_CONFIG_YAML),
                        "--out-dir",
                        str(tmp),
                        "--log-file",
                        str(tmp / "build.log"),
                    ]
                )

            existing_audit = tmp / "audit.json"
            existing_audit.write_text("{}", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                audit_splits_main(
                    [
                        "--config",
                        str(SPLIT_CONFIG_YAML),
                        "--splits-dir",
                        "data/splits",
                        "--audit-out",
                        str(existing_audit),
                        "--log-file",
                        str(tmp / "audit.log"),
                    ]
                )


class TestCheckpoint3_2LockedSplits(unittest.TestCase):
    """Exhaustive integration tests on the actual locked Checkpoint 3.2 split files."""

    @classmethod
    def setUpClass(cls) -> None:
        (
            cls.bench_rows,
            cls.dup_rows,
            cls.pw_rows,
            cls.cl_rows,
            cls.config,
            cls.tables,
        ) = _load_all_inputs()
        cls.manifest = json.loads(SPLIT_MANIFEST_JSON.read_text(encoding="utf-8"))
        cls.saved_audit = json.loads(LEAKAGE_AUDIT_JSON.read_text(encoding="utf-8"))

    def test_split_csv_schemas_counts_and_sha256_digests(self) -> None:
        self.assertEqual(self.manifest["dataset_version"], V)
        self.assertEqual(self.manifest["total_folds_generated"], 79)
        self.assertEqual(
            self.manifest["folds_by_protocol"],
            {
                "random_stratified": 50,
                "sequence_similarity": 18,
                "temporal": 4,
                "clade_held_out": 7,
            },
        )
        self.assertEqual(
            self.manifest["rows_by_protocol"],
            {
                "random_stratified": 3075,
                "sequence_similarity": 1020,
                "temporal": 246,
                "clade_held_out": 416,
            },
        )

        # Verify split_config and benchmark SHA-256 bindings
        self.assertEqual(
            compute_sha256(SPLIT_CONFIG_YAML), self.manifest["split_config_sha256"]
        )
        self.assertEqual(
            compute_sha256(BENCHMARK_CSV), self.manifest["benchmark_csv_sha256"]
        )

        for proto in PROTOCOLS:
            path = Path(f"data/splits/splits_{proto}_{V}.csv")
            with path.open("r", encoding="utf-8", newline="") as f:
                reader = csv.DictReader(f)
                self.assertEqual(
                    validate_columns(reader.fieldnames or (), SPLIT_ASSIGNMENT_COLUMNS),
                    [],
                )
            self.assertEqual(
                compute_sha256(path),
                self.manifest["split_file_sha256"][path.as_posix()],
            )

    def test_infeasible_protocols_explicitly_documented(self) -> None:
        infeasible_keys = {
            (x["protocol"], x["variant"], x["target_receptor"])
            for x in self.manifest["infeasible_protocols"]
        }
        self.assertEqual(
            infeasible_keys,
            {
                ("sequence_similarity", "sim_50", "hDPP4"),
                ("clade_held_out", "clade_anchor_loco", "hDPP4"),
            },
        )

    def test_live_audit_zero_violations_reproducible_and_matches_saved_json(self) -> None:
        live = audit_split_tables(
            self.tables,
            self.bench_rows,
            self.dup_rows,
            self.pw_rows,
            self.cl_rows,
            self.config,
        )
        self.assertEqual(live["total_folds_audited"], 79)
        self.assertEqual(live["violations_count"], 0, msg=str(live["violations"]))
        self.assertTrue(live["reproducibility_verified"])
        self.assertTrue(live["all_leakage_checks_passed"])
        self.assertEqual(live, self.saved_audit)

        # Rebuilding twice produces identical tables
        rebuilt_1, _ = build_all_splits(self.bench_rows, self.cl_rows, self.config)
        rebuilt_2, _ = build_all_splits(self.bench_rows, self.cl_rows, self.config)
        self.assertEqual(rebuilt_1, rebuilt_2)

    def test_homology_exposure_contrast_between_random_and_homology_disjoint_protocols(
        self,
    ) -> None:
        summary = self.saved_audit["protocol_homology_exposure_summary"]
        # Random stratified retains heavy >=80% near-homolog overlap despite exact dedup
        self.assertGreater(
            summary["random_stratified/random_5fold/hACE2"]["mean_frac_test_ge_80pct"],
            0.60,
        )
        self.assertGreater(
            summary["random_stratified/random_5fold/hDPP4"]["mean_frac_test_ge_80pct"],
            0.80,
        )
        # All sequence-similarity and clade-held-out protocols have strictly 0.0% >=80% overlap
        for key, stats in summary.items():
            if key.startswith(("sequence_similarity/", "clade_held_out/")):
                self.assertEqual(
                    stats["mean_frac_test_ge_80pct"],
                    0.0,
                    f"Unexpected >=80% homology exposure in {key}",
                )
                self.assertEqual(
                    stats["mean_frac_test_ge_90pct"],
                    0.0,
                    f"Unexpected >=90% homology exposure in {key}",
                )

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean, f"Raw data immutability violated: {audit}")


if __name__ == "__main__":
    unittest.main()
