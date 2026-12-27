"""Unit and integration tests for Checkpoint 3.3 exposure proxy & Gate 3 audit."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import re
import tempfile
import unittest

import yaml

from src.curation.inspect_sources import audit_against_manifest, compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns
from src.splits.audit_exposure_proxy import (
    EXPOSURE_PROXY_COLUMNS,
    PLM_REFERENCE_CUTOFFS,
    aggregate_gate3_summary,
    build_exposure_proxy_table,
    classify_accession_family,
    classify_exposure_tier,
    main as exposure_main,
    normalize_iso_date,
    parse_ncbi_feature_table_spike_proteins,
)

V = PROJECT_DATASET_VERSION
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"
BENCHMARK_CSV = Path(f"data/processed/coronaviridae_rbd_benchmark_{V}.csv")
SPLIT_CONFIG_YAML = Path(f"data/splits/split_config_{V}.yaml")
SIMILARITY_SUMMARY_JSON = Path(f"data/splits/similarity_summary_{V}.json")
SPLIT_MANIFEST_JSON = Path(f"data/splits/split_index_manifest_{V}.json")
LEAKAGE_AUDIT_JSON = Path(f"data/splits/split_leakage_audit_{V}.json")
EXPOSURE_CSV = Path(f"data/splits/exposure_proxy_{V}.csv")
GATE3_SUMMARY_JSON = Path(f"data/splits/split_audit_summary_{V}.json")
GATE3_REPORT_MD = Path(f"data/splits/split_audit_report_{V}.md")
ISO_DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")


class TestExposureProxyLogic(unittest.TestCase):
    """Offline unit tests for date parsing, FT parsing, DEC-12 tiers, and CLI guards."""

    def test_normalize_iso_date_and_accession_classification(self) -> None:
        self.assertEqual(normalize_iso_date("2021/04/06"), "2021-04-06")
        self.assertEqual(normalize_iso_date("2021-05-21 16:55:40.0"), "2021-05-21")
        self.assertEqual(normalize_iso_date("2013-07-08"), "2013-07-08")
        self.assertEqual(normalize_iso_date("not-a-date"), "")
        self.assertEqual(normalize_iso_date(None), "")

        self.assertEqual(classify_accession_family("MT726045"), "NCBI_NUCCORE")
        self.assertEqual(classify_accession_family("NC_014470.1"), "NCBI_NUCCORE")
        self.assertEqual(classify_accession_family("AGP04933.1"), "NCBI_PROTEIN")
        self.assertEqual(classify_accession_family("YP_009724390.1"), "NCBI_PROTEIN")
        self.assertEqual(classify_accession_family("GWHBAUP01000000"), "NGDC_GWH")
        self.assertEqual(classify_accession_family("C_AA085194.1"), "CNCB_GENBASE")
        self.assertEqual(classify_accession_family(""), "EMPTY")

    def test_parse_ncbi_feature_table_spike_proteins(self) -> None:
        sample_ft = "\n".join(
            [
                ">Feature gb|MT726045.1|",
                "1\t1000\tCDS",
                "\t\t\tgene\torf1ab",
                "\t\t\tproduct\torf1ab polyprotein",
                "\t\t\tprotein_id\tgb|QTJ30152.1|",
                "21000\t24800\tCDS",
                "\t\t\tgene\tS",
                "\t\t\tproduct\tspike protein",
                "\t\t\tprotein_id\tgb|QTJ30153.1|",
                ">Feature gb|MZ937000.1|",
                "21500\t25300\tCDS",
                "\t\t\tproduct\tspike glycoprotein",
                "\t\t\tprotein_id\tgb|UAY13217.1|",
            ]
        )
        parsed = parse_ncbi_feature_table_spike_proteins(sample_ft)
        self.assertEqual(parsed, {"MT726045": "QTJ30153.1", "MZ937000": "UAY13217.1"})

    def test_classify_exposure_tier_dec12_boundaries(self) -> None:
        self.assertEqual(
            classify_exposure_tier("2021-04-30", "2021-04-30", 1.0),
            (True, "exact_pre_cutoff_public"),
        )
        self.assertEqual(
            classify_exposure_tier("2021-05-01", "2021-04-30", 0.80),
            (False, "post_cutoff_high_ref_similarity_ge80"),
        )
        self.assertEqual(
            classify_exposure_tier("2022-01-01", "2021-04-30", 0.7999),
            (False, "post_cutoff_moderate_ref_similarity_50_80"),
        )
        self.assertEqual(
            classify_exposure_tier("2022-06-27", "2021-04-30", 0.4093),
            (False, "post_cutoff_low_ref_similarity_lt50"),
        )

    def test_build_exposure_proxy_table_offline_synthetic(self) -> None:
        bench = [
            {
                "unique_rbd_sequence_id": "RBD_OLD",
                "virus_name": "OldCoV",
                "reference_anchor_id": "MERBECO_MERS",
                "binds_hACE2": "0",
                "binds_hDPP4": "1",
                "earliest_publication_year": "2025",
                "representative_accession_id": "AGP00001.1",
            },
            {
                "unique_rbd_sequence_id": "RBD_NEW",
                "virus_name": "NewCoV",
                "reference_anchor_id": "MERBECO_MERS",
                "binds_hACE2": "1",
                "binds_hDPP4": "0",
                "earliest_publication_year": "2025",
                "representative_accession_id": "C_AA085194.1",
            },
        ]
        dups = [
            {"unique_rbd_sequence_id": "RBD_OLD", "accession_id": "AGP00001.1"},
            {"unique_rbd_sequence_id": "RBD_NEW", "accession_id": "C_AA085194.1"},
        ]
        pw = [{"uid_a": "RBD_NEW", "uid_b": "RBD_OLD", "identity_max_len": "0.625000"}]
        ncbi = {
            "AGP00001.1": {
                "accessionversion": "AGP00001.1",
                "createdate": "2013-07-08",
                "updatedate": "2013-07-15",
            }
        }
        up = {
            "AGP00001.1": {
                "uniprot_accession": "S4X000",
                "uniprot_first_public_date": "2013-10-16",
                "uniparc_id": "",
                "uniparc_first_seen_date": "",
                "uniref100_id": "UniRef100_S4X000",
                "uniref90_id": "UniRef90_A3EXD0",
                "uniref50_id": "UniRef50_K9N5Q8",
                "uniref50_member_count": "211",
            }
        }
        rows = build_exposure_proxy_table(bench, dups, pw, ncbi, {}, up, {})
        by_uid = {r["unique_rbd_sequence_id"]: r for r in rows}

        # RBD_OLD: wetlab=2025 but GenBank=2013 -> flagged wetlab_post_2020_but_seq_pre_esm2
        self.assertEqual(by_uid["RBD_OLD"]["earliest_public_db_date"], "2013-07-08")
        self.assertEqual(by_uid["RBD_OLD"]["wetlab_post_2020_but_seq_pre_esm2"], "True")
        self.assertEqual(by_uid["RBD_OLD"]["exposure_proxy_tier_esm2"], "exact_pre_cutoff_public")

        # RBD_NEW: curated CNCB GenBase 2025-02-18, 62.5% to pre-cutoff RBD_OLD
        self.assertEqual(by_uid["RBD_NEW"]["earliest_public_db_date"], "2025-02-18")
        self.assertEqual(by_uid["RBD_NEW"]["wetlab_post_2020_but_seq_pre_esm2"], "False")
        self.assertEqual(
            by_uid["RBD_NEW"]["exposure_proxy_tier_esm2"],
            "post_cutoff_moderate_ref_similarity_50_80",
        )

    def test_cli_refuses_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            existing = tmp / "summary.json"
            existing.write_text("{}", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                exposure_main(
                    [
                        "--config",
                        str(SPLIT_CONFIG_YAML),
                        "--splits-dir",
                        "data/splits",
                        "--exposure-out",
                        str(EXPOSURE_CSV),
                        "--summary-out",
                        str(existing),
                        "--log-file",
                        str(tmp / "run.log"),
                        "--reuse-exposure-csv",
                    ]
                )


class TestCheckpoint3_3Gate3Artifacts(unittest.TestCase):
    """Integration audit of actual Checkpoint 3.3 & Gate 3 outputs on disk."""

    @classmethod
    def setUpClass(cls) -> None:
        with BENCHMARK_CSV.open("r", encoding="utf-8", newline="") as f:
            cls.bench_rows = list(csv.DictReader(f))
        with EXPOSURE_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.exp_cols = tuple(r.fieldnames or ())
            cls.exp_rows = list(r)
        cls.config = yaml.safe_load(SPLIT_CONFIG_YAML.read_text(encoding="utf-8"))
        cls.sim_summary = json.loads(SIMILARITY_SUMMARY_JSON.read_text(encoding="utf-8"))
        cls.split_manifest = json.loads(SPLIT_MANIFEST_JSON.read_text(encoding="utf-8"))
        cls.leakage_audit = json.loads(LEAKAGE_AUDIT_JSON.read_text(encoding="utf-8"))
        cls.gate3_summary = json.loads(GATE3_SUMMARY_JSON.read_text(encoding="utf-8"))
        cls.gate3_report = GATE3_REPORT_MD.read_text(encoding="utf-8")
        cls.split_tables: dict[str, list[dict[str, str]]] = {}
        for proto in ("random_stratified", "sequence_similarity", "temporal", "clade_held_out"):
            with Path(f"data/splits/splits_{proto}_{V}.csv").open(
                "r", encoding="utf-8", newline=""
            ) as f:
                cls.split_tables[proto] = list(csv.DictReader(f))

    def test_exposure_proxy_csv_schema_complete_dates_and_monotonic_cutoffs(self) -> None:
        self.assertEqual(validate_columns(self.exp_cols, EXPOSURE_PROXY_COLUMNS), [])
        self.assertEqual(len(self.exp_rows), len(self.bench_rows))
        self.assertEqual(len(self.exp_rows), 87)
        self.assertEqual(
            {r["unique_rbd_sequence_id"] for r in self.exp_rows},
            {r["unique_rbd_sequence_id"] for r in self.bench_rows},
        )

        # Every single RBD must have a verified ISO date and consistent tier assignments
        for row in self.exp_rows:
            dt = row["earliest_public_db_date"]
            self.assertRegex(dt, ISO_DATE_RE, f"Invalid date for {row['unique_rbd_sequence_id']}")
            self.assertEqual(row["earliest_public_db_year"], dt[:4])
            self.assertNotEqual(row["earliest_public_db_source"], "unresolved")

            for mkey, mcfg in PLM_REFERENCE_CUTOFFS.items():
                max_id = float(row[f"max_id_to_pre_{mkey}_rbd"])
                self.assertGreaterEqual(max_id, 0.0)
                self.assertLessEqual(max_id, 1.0)
                expected_pre, expected_tier = classify_exposure_tier(
                    dt, mcfg["cutoff_date"], max_id
                )
                self.assertEqual(
                    row[f"exact_public_before_{mkey}"],
                    "True" if expected_pre else "False",
                )
                self.assertEqual(row[f"exposure_proxy_tier_{mkey}"], expected_tier)

        # Monotonicity across chronologically ordered pLM cutoffs: ESM-1b <= ProtT5 <= ESM-2
        n_esm1b = sum(1 for r in self.exp_rows if r["exact_public_before_esm1b"] == "True")
        n_prott5 = sum(1 for r in self.exp_rows if r["exact_public_before_prott5"] == "True")
        n_esm2 = sum(1 for r in self.exp_rows if r["exact_public_before_esm2"] == "True")
        self.assertLessEqual(n_esm1b, n_prott5)
        self.assertLessEqual(n_prott5, n_esm2)
        self.assertEqual((n_esm1b, n_prott5, n_esm2), (55, 58, 72))

    def test_gate3_summary_reproducible_and_all_phase3_sha256_match_disk(self) -> None:
        self.assertTrue(self.gate3_summary["gate3_ready_for_review"])
        rebuilt = aggregate_gate3_summary(
            self.exp_rows,
            self.sim_summary,
            self.split_manifest,
            self.leakage_audit,
            self.split_tables,
            self.config,
        )
        saved_without_sha = {
            k: v for k, v in self.gate3_summary.items() if k != "phase3_artifact_sha256"
        }
        self.assertEqual(rebuilt, saved_without_sha)

        sha_map = self.gate3_summary["phase3_artifact_sha256"]
        self.assertEqual(len(sha_map), 11)
        for rel_path, expected_sha in sha_map.items():
            p = Path(rel_path)
            self.assertTrue(p.exists(), f"Missing Phase 3 artifact: {rel_path}")
            self.assertEqual(compute_sha256(p), expected_sha, f"SHA-256 drift in {rel_path}")

    def test_dec12_neutral_terminology_and_gate3_report_completeness(self) -> None:
        tc = self.gate3_summary["terminology_compliance"]
        self.assertEqual(tc["rule"], "DEC-12")
        self.assertFalse(tc["confirmed_pretraining_leakage_claimed"])
        self.assertIn("reference-database similarity", tc["allowed_descriptors"])
        self.assertIn("potential exposure proxy", tc["allowed_descriptors"])

        # Report must include required neutral descriptors, Gate 3 approved status, and all 4 protocols
        for required_phrase in (
            "DEC-12",
            "reference-database similarity",
            "potential exposure proxy",
            "ĐÃ PHÊ DUYỆT GATE 3",
            "random_stratified",
            "sequence_similarity",
            "temporal",
            "clade_held_out",
            "negative_only_specificity",
        ):
            self.assertIn(required_phrase, self.gate3_report)

        # Ensure report does not make prohibited confirmed-pretraining-leakage claims
        self.assertNotIn("confirmed pretraining leakage", self.gate3_report.lower())

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean, f"Raw data immutability violated: {audit}")


if __name__ == "__main__":
    unittest.main()
