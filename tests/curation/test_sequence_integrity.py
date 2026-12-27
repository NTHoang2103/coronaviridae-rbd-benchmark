"""Unit and integration tests for DEC-04/08/09/10 sequence integrity QC (Checkpoint 2.4)."""

from __future__ import annotations

import csv
from pathlib import Path
import unittest

from src.curation.schemas import (
    ALLOWED_RECORD_STATUSES,
    DOI_PATTERN,
    REFERENCE_ANCHORS,
    SEQUENCE_METADATA_COLUMNS,
    STANDARD_AMINO_ACIDS,
    validate_columns,
)
from src.curation.validate_records import (
    compute_sequence_sha256,
    detect_sars2_variant,
    evaluate_record_qc,
    make_unique_rbd_id,
)

PROCESSED_METADATA = Path("data/processed/sequence_metadata.csv")


def _sample_clean_row(**overrides: str) -> dict[str, str]:
    seq = "A" * 223
    row = {
        "record_id": "TEST-REC-001",
        "unique_rbd_sequence_id": "",
        "source_id": "SRC-W01",
        "virus_name": "SARS-CoV-2_MN908947",
        "accession_id": "MN908947",
        "accession_repository": "GenBank",
        "taxonomy_genus": "Betacoronavirus",
        "subgenus_or_clade": "Sarbecovirus (Clade 1b)",
        "host_source_as_reported": "Homo sapiens",
        "collection_year": "2019",
        "publication_year": "2022",
        "sequence_origin_type": "natural_wildtype",
        "is_sars2_variant": "FALSE",
        "full_spike_or_fragment": "full_spike",
        "reference_anchor_id": "SARBECO_CLADE1B_SARS2",
        "rbd_start": "319",
        "rbd_end": "541",
        "numbering_convention": "native_spike_aligned_to_SARS2_YP_009724390.1",
        "annotation_source": "test_anchor",
        "mapping_status": "EXACT",
        "rbd_sequence": seq,
        "rbd_length": str(len(seq)),
        "record_status": "ACCEPTED",
        "status_reason": "exact_match",
        "source_doi": "10.1038/s41586-022-04464-z",
        "source_url": "https://doi.org/10.1038/s41586-022-04464-z",
        "retrieval_date": "2026-12-25",
        "record_version": "v1.0",
    }
    row.update(overrides)
    return row


class TestSequenceQCRules(unittest.TestCase):
    """Verify DEC-04, DEC-08, DEC-09, and DEC-10 QC guards on synthetic records."""

    def test_clean_record_passes_as_accepted(self) -> None:
        audit = evaluate_record_qc(_sample_clean_row())
        self.assertEqual(audit.final_status, "ACCEPTED")
        self.assertEqual(audit.qc_flags, ())
        self.assertFalse(audit.is_sars2_variant)
        self.assertTrue(audit.unique_rbd_sequence_id.startswith("RBD_"))
        self.assertEqual(len(audit.rbd_sequence_sha256), 64)

    def test_non_natural_origin_quarantined_per_dec04(self) -> None:
        for origin in ("dms_variant", "ancestral_reconstructed", "engineered_mutant"):
            audit = evaluate_record_qc(_sample_clean_row(sequence_origin_type=origin))
            self.assertEqual(audit.final_status, "QUARANTINED")
            self.assertTrue(any("DEC-04" in f for f in audit.qc_flags))

    def test_gisaid_accession_quarantined_per_dec10(self) -> None:
        audit = evaluate_record_qc(
            _sample_clean_row(
                accession_id="EPI_ISL_412977",
                accession_repository="GISAID",
                record_status="ACCEPTED",
            )
        )
        self.assertEqual(audit.final_status, "QUARANTINED")
        self.assertTrue(any("DEC-10" in f for f in audit.qc_flags))

    def test_ambiguous_stop_and_empty_sequences_blocked_from_accepted(self) -> None:
        seq_x = "A" * 100 + "X" + "A" * 122
        audit_x = evaluate_record_qc(_sample_clean_row(rbd_sequence=seq_x, rbd_length="223"))
        self.assertEqual(audit_x.final_status, "REVIEW")
        self.assertTrue(any("ambiguous" in f for f in audit_x.qc_flags))

        seq_stop = "A" * 100 + "*" + "A" * 122
        audit_stop = evaluate_record_qc(_sample_clean_row(rbd_sequence=seq_stop, rbd_length="223"))
        self.assertEqual(audit_stop.final_status, "QUARANTINED")
        self.assertTrue(any("stop_codon" in f for f in audit_stop.qc_flags))

        audit_empty = evaluate_record_qc(
            _sample_clean_row(rbd_sequence="", rbd_length="0", mapping_status="REVIEW")
        )
        self.assertEqual(audit_empty.final_status, "REVIEW")
        self.assertEqual(audit_empty.unique_rbd_sequence_id, "")

    def test_clade_specific_length_envelope_is_not_universal(self) -> None:
        """136-aa RBD is valid for ALPHA_NL63 (beta-sandwich) but flagged REVIEW for SARBECO."""
        seq_136 = "A" * 136
        alpha_audit = evaluate_record_qc(
            _sample_clean_row(
                taxonomy_genus="Alphacoronavirus",
                reference_anchor_id="ALPHA_NL63",
                rbd_start="481",
                rbd_end="616",
                rbd_sequence=seq_136,
                rbd_length="136",
            )
        )
        self.assertEqual(alpha_audit.final_status, "ACCEPTED")

        sarbeco_audit = evaluate_record_qc(
            _sample_clean_row(
                reference_anchor_id="SARBECO_CLADE1B_SARS2",
                rbd_sequence=seq_136,
                rbd_length="136",
            )
        )
        self.assertEqual(sarbeco_audit.final_status, "REVIEW")
        self.assertTrue(any("outside_clade_envelope" in f for f in sarbeco_audit.qc_flags))

    def test_sars2_intraspecies_variant_detector(self) -> None:
        self.assertFalse(detect_sars2_variant("SARS-CoV-2 Wuhan-Hu-1", "YP_009724390.1"))
        self.assertFalse(detect_sars2_variant("SARS-CoV-2_MN908947", "MN908947"))
        self.assertFalse(detect_sars2_variant("HCoV-NL63", "YP_003767.1"))
        self.assertTrue(detect_sars2_variant("SARS-CoV-2 / B.1.1.529", "OM212472"))
        self.assertTrue(detect_sars2_variant("SARS-CoV-2 Omicron BA.2", "OP000001"))
        self.assertTrue(detect_sars2_variant("SARS-CoV-2 Delta", "OK000001"))


class TestProcessedSequenceMetadataIntegrity(unittest.TestCase):
    """Audit actual data/processed/sequence_metadata.csv produced in Checkpoint 2.4."""

    @classmethod
    def setUpClass(cls) -> None:
        with PROCESSED_METADATA.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            cls.columns = tuple(reader.fieldnames or ())
            cls.rows = list(reader)

    def test_schema_matches_locked_sequence_metadata_columns(self) -> None:
        self.assertEqual(validate_columns(self.columns, SEQUENCE_METADATA_COLUMNS), [])
        self.assertEqual(len(self.rows), 177)

    def test_every_accepted_row_satisfies_gate2_sequence_invariants(self) -> None:
        accepted = [r for r in self.rows if r["record_status"] == "ACCEPTED"]
        self.assertGreater(len(accepted), 0)
        for row in accepted:
            self.assertEqual(row["sequence_origin_type"], "natural_wildtype")
            self.assertNotEqual(row["accession_repository"].upper(), "GISAID")
            self.assertFalse(row["accession_id"].upper().startswith("EPI_ISL_"))
            self.assertRegex(row["source_doi"], DOI_PATTERN)
            self.assertIn(row["reference_anchor_id"], REFERENCE_ANCHORS)
            self.assertIn(row["mapping_status"], ("EXACT", "ALIGNED_VERIFIED"))
            self.assertTrue(row["rbd_start"].isdigit() and row["rbd_end"].isdigit())
            self.assertLessEqual(int(row["rbd_start"]), int(row["rbd_end"]))
            self.assertTrue(row["numbering_convention"])

            seq = row["rbd_sequence"]
            self.assertTrue(seq)
            self.assertEqual(int(row["rbd_length"]), len(seq))
            self.assertTrue(
                set(seq) <= STANDARD_AMINO_ACIDS,
                f"Non-standard AA in ACCEPTED record {row['record_id']}",
            )
            self.assertEqual(row["unique_rbd_sequence_id"], make_unique_rbd_id(seq))
            self.assertEqual(len(compute_sequence_sha256(seq)), 64)

    def test_empty_sequences_are_never_accepted_or_hashed(self) -> None:
        empty_rows = [r for r in self.rows if not r["rbd_sequence"]]
        self.assertEqual(len(empty_rows), 0)
        for row in empty_rows:
            self.assertEqual(row["record_status"], "REVIEW")
            self.assertEqual(row["unique_rbd_sequence_id"], "")
            self.assertEqual(row["rbd_length"], "0")

    def test_v1_1_public_fastas_and_ambiguous_x_guard(self) -> None:
        by_id = {r["record_id"]: r for r in self.rows}
        for rid in (
            "W05-BANAL_52",
            "W05-BANAL_103",
            "W05-BANAL_236",
            "W06-GUO-Pangolin_CoV_GD",
            "W06-GUO-RaTG15",
        ):
            self.assertEqual(by_id[rid]["record_status"], "ACCEPTED", rid)
        self.assertEqual(by_id["W06-GUO-RaTG15"]["accession_id"], "GWHBAUP01000000")
        # MT072864.1 contains 1 ambiguous residue 'X' inside RBD -> must remain REVIEW per DEC-09
        gx = by_id["W06-GUO-Pangolin_CoV_GX"]
        self.assertEqual(gx["record_status"], "REVIEW")
        self.assertIn("X", gx["rbd_sequence"])

    def test_all_statuses_valid_and_gisaid_quarantined(self) -> None:
        for row in self.rows:
            self.assertIn(row["record_status"], ALLOWED_RECORD_STATUSES)
            if row["accession_id"].upper().startswith("EPI_ISL_"):
                self.assertEqual(row["record_status"], "QUARANTINED")


if __name__ == "__main__":
    unittest.main()
