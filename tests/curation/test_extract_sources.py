"""Tests for Checkpoint 2.3 source extraction, DEC-04/05/06/07/10 guards, and intermediate outputs."""

from __future__ import annotations

import csv
from pathlib import Path
import unittest

from src.curation.extract_sources import extract_spike_orf_from_nt
from src.curation.inspect_sources import audit_against_manifest
from src.curation.schemas import (
    ALLOWED_ASSAY_CATEGORIES,
    ALLOWED_ASSAY_METHODS,
    ALLOWED_CONSTRUCT_TYPES,
    ALLOWED_MAPPING_STATUSES,
    ALLOWED_RECORD_STATUSES,
    ALLOWED_REPORTED_CALLS,
    ALLOWED_TARGET_RECEPTORS,
    EXCLUDED_RECORDS_COLUMNS,
    PROJECT_DATASET_VERSION,
    REQUIRED_HUMAN_SPECIES,
    SEQUENCE_METADATA_COLUMNS,
    TARGET_RECEPTOR_UNIPROT,
    WETLAB_MEASUREMENTS_COLUMNS,
    validate_columns,
)
from src.curation.validate_coordinates import COORDINATE_REPORT_COLUMNS

RAW_DIR = Path("data/raw")
INTERMEDIATE_DIR = Path("data/intermediate")
V = PROJECT_DATASET_VERSION


class TestSpikeOrfTranslation(unittest.TestCase):
    """Verify IUPAC-aware Spike ORF translation on real nucleotide raw genomes."""

    def test_translates_standard_and_iupac_ambiguous_genomes(self) -> None:
        from Bio import SeqIO

        for rel in (
            "SRC-W10_20261225/C_AA085194.1.fasta",
            "SRC-W11_20261225/KC869678.1.fasta",
            "SRC-W11_20261225/MW246796.1.fasta",
        ):
            with (RAW_DIR / rel).open("r", encoding="utf-8") as handle:
                rec = next(SeqIO.parse(handle, "fasta"))
            orf = extract_spike_orf_from_nt(str(rec.seq))
            self.assertIsNotNone(orf, f"Failed to find Spike ORF in {rel}")
            assert orf is not None
            self.assertTrue(orf.startswith("M"))
            self.assertGreaterEqual(len(orf), 1200)
            self.assertLessEqual(len(orf), 1500)


class TestCheckpoint2_3IntermediateArtifacts(unittest.TestCase):
    """Audit actual Checkpoint 2.3 intermediate CSV outputs against all Phase 1 locks."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.val_path = INTERMEDIATE_DIR / f"validated_coordinates_{V}.csv"
        cls.rep_path = INTERMEDIATE_DIR / f"coordinate_validation_report_{V}.csv"
        cls.meas_path = INTERMEDIATE_DIR / f"extracted_measurements_{V}.csv"
        cls.excl_path = INTERMEDIATE_DIR / f"excluded_records_stage1_{V}.csv"

        with cls.val_path.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.val_cols = tuple(r.fieldnames or ())
            cls.seqs = list(r)
        with cls.rep_path.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.rep_cols = tuple(r.fieldnames or ())
            cls.reports = list(r)
        with cls.meas_path.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.meas_cols = tuple(r.fieldnames or ())
            cls.meas = list(r)
        with cls.excl_path.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.excl_cols = tuple(r.fieldnames or ())
            cls.excluded = list(r)

    def test_all_intermediate_schemas_match_locked_columns(self) -> None:
        self.assertEqual(validate_columns(self.val_cols, SEQUENCE_METADATA_COLUMNS), [])
        self.assertEqual(validate_columns(self.rep_cols, COORDINATE_REPORT_COLUMNS), [])
        self.assertEqual(validate_columns(self.meas_cols, WETLAB_MEASUREMENTS_COLUMNS), [])
        self.assertEqual(validate_columns(self.excl_cols, EXCLUDED_RECORDS_COLUMNS), [])
        self.assertEqual(len(self.seqs), len(self.reports))

    def test_referential_integrity_and_zero_failed_mappings(self) -> None:
        rec_ids = [r["record_id"] for r in self.seqs]
        self.assertEqual(len(rec_ids), len(set(rec_ids)), "Duplicate record_id found")
        rec_id_set = set(rec_ids)

        for r in self.seqs:
            self.assertIn(r["mapping_status"], ALLOWED_MAPPING_STATUSES)
            self.assertNotEqual(r["mapping_status"], "FAILED")
            self.assertIn(r["record_status"], ALLOWED_RECORD_STATUSES)
            self.assertEqual(r["sequence_origin_type"], "natural_wildtype")

        for m in self.meas:
            self.assertIn(m["record_id"], rec_id_set)
            self.assertIn(m["target_receptor"], ALLOWED_TARGET_RECEPTORS)
            self.assertEqual(m["target_receptor_species"], REQUIRED_HUMAN_SPECIES)
            self.assertEqual(
                m["target_receptor_uniprot"],
                TARGET_RECEPTOR_UNIPROT[m["target_receptor"]],
            )
            self.assertIn(m["assay_category"], ALLOWED_ASSAY_CATEGORIES)
            self.assertIn(m["assay_method"], ALLOWED_ASSAY_METHODS)
            self.assertIn(m["construct_type"], ALLOWED_CONSTRUCT_TYPES)
            self.assertIn(m["reported_call"], ALLOWED_REPORTED_CALLS)

    def test_dec04_ancestral_and_engineered_excluded(self) -> None:
        for r in self.seqs:
            self.assertFalse(r["virus_name"].startswith("Anc"))
            self.assertNotIn("T510F", r["virus_name"])

        dec04_excl = [e for e in self.excluded if e["exclusion_rule_id"] == "DEC-04"]
        self.assertGreaterEqual(len(dec04_excl), 80)
        self.assertTrue(any("T510F" in e["virus_name"] for e in dec04_excl))
        self.assertTrue(any(e["source_id"] == "SRC-W01" for e in dec04_excl))
        self.assertTrue(any(e["source_id"] == "SRC-W09" for e in dec04_excl))

    def test_dec05_src_w16_excluded_and_logged(self) -> None:
        self.assertFalse(any(r["source_id"] == "SRC-W16" for r in self.seqs))
        self.assertFalse(any(m["source_id"] == "SRC-W16" for m in self.meas))
        w16_excl = [
            e
            for e in self.excluded
            if e["source_id"] == "SRC-W16" and e["exclusion_rule_id"] == "DEC-05"
        ]
        self.assertEqual(len(w16_excl), 1)

    def test_dec10_gisaid_accessions_quarantined(self) -> None:
        gisaid_rows = [r for r in self.seqs if r["accession_id"].startswith("EPI_ISL_")]
        self.assertGreaterEqual(len(gisaid_rows), 2)
        for r in gisaid_rows:
            self.assertEqual(r["accession_repository"], "GISAID")
            self.assertEqual(r["record_status"], "QUARANTINED")

    def test_dec06_and_dec07_edge_cases_preserved(self) -> None:
        # HKU3-8 in W01 has NA huACE2 -> must remain NA, never 0
        hku3_8_w01 = [
            m
            for m in self.meas
            if m["source_id"] == "SRC-W01" and "HKU3_8" in m["record_id"]
        ]
        self.assertEqual(len(hku3_8_w01), 1)
        self.assertEqual(hku3_8_w01[0]["reported_call"], "NA")

        # RmYN02 in W01 must resolve its real 5.1030 non-binding measurement (0)
        rmyn02_w01 = [
            m
            for m in self.meas
            if m["source_id"] == "SRC-W01" and "RmYN02" in m["record_id"]
        ]
        self.assertEqual(len(rmyn02_w01), 1)
        self.assertEqual(rmyn02_w01[0]["reported_call"], "0")
        self.assertEqual(rmyn02_w01[0]["quantitative_value"], "5.1030")

        # SRC-W11 Catanzaro 293T+trypsin endogenous-receptor controls guarded as NA
        w11_mers_ace2_tryp = [
            m
            for m in self.meas
            if m["record_id"] == "W11-MERS_CoV"
            and m["target_receptor"] == "hACE2"
            and "trypsin" in m["experimental_conditions"].lower()
        ]
        self.assertEqual(len(w11_mers_ace2_tryp), 1)
        self.assertEqual(w11_mers_ace2_tryp[0]["reported_call"], "NA")

        # Covers all 15 approved primary sources (SRC-W01..SRC-W15)
        self.assertEqual(
            {r["source_id"] for r in self.seqs},
            {f"SRC-W{i:02d}" for i in range(1, 16)},
        )

    def test_raw_data_remains_immutable_and_manifest_clean(self) -> None:
        _, audit = audit_against_manifest(
            RAW_DIR, Path("data/processed/source_manifest.csv")
        )
        self.assertTrue(audit.is_clean)


if __name__ == "__main__":
    unittest.main()
