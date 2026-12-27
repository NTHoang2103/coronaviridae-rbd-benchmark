"""Unit and integration tests for exact duplicate RBD mapping (Checkpoint 2.4)."""

from __future__ import annotations

import collections
import csv
from pathlib import Path
import tempfile
import unittest

from src.curation.inspect_sources import audit_against_manifest
from src.curation.schemas import (
    DUPLICATE_MAPPING_COLUMNS,
    SEQUENCE_METADATA_COLUMNS,
    validate_columns,
)
from src.curation.validate_records import (
    compute_sequence_sha256,
    main as validate_records_main,
    validate_and_deduplicate_records,
)

PROCESSED_METADATA = Path("data/processed/sequence_metadata.csv")
PROCESSED_DUPLICATES = Path("data/processed/duplicate_mapping.csv")


def _make_row(
    record_id: str,
    source_id: str,
    virus_name: str,
    accession_id: str,
    repo: str,
    pub_year: str,
    rbd_seq: str,
    mapping_status: str = "ALIGNED_VERIFIED",
    record_status: str = "ACCEPTED",
) -> dict[str, str]:
    return {
        "record_id": record_id,
        "unique_rbd_sequence_id": "",
        "source_id": source_id,
        "virus_name": virus_name,
        "accession_id": accession_id,
        "accession_repository": repo,
        "taxonomy_genus": "Betacoronavirus",
        "subgenus_or_clade": "Sarbecovirus (Clade 1b)",
        "host_source_as_reported": "Homo sapiens",
        "collection_year": "UNKNOWN",
        "publication_year": pub_year,
        "sequence_origin_type": "natural_wildtype",
        "is_sars2_variant": "FALSE",
        "full_spike_or_fragment": "full_spike",
        "reference_anchor_id": "SARBECO_CLADE1B_SARS2",
        "rbd_start": "319",
        "rbd_end": "541",
        "numbering_convention": "native_spike_aligned_to_SARS2_YP_009724390.1",
        "annotation_source": "test",
        "mapping_status": mapping_status,
        "rbd_sequence": rbd_seq,
        "rbd_length": str(len(rbd_seq)),
        "record_status": record_status,
        "status_reason": "",
        "source_doi": "10.1038/s41586-022-04464-z",
        "source_url": "https://doi.org/10.1038/s41586-022-04464-z",
        "retrieval_date": "2026-12-25",
        "record_version": "v1.0",
    }


class TestDuplicateMappingLogic(unittest.TestCase):
    """Verify deterministic hashing, permutation invariance, and representative rules."""

    def test_permutation_invariance_and_representative_priority(self) -> None:
        seq_a = "M" * 223
        r_gb_2022 = _make_row("REC-GB-2022", "SRC-W01", "SARS2_GB", "MN908947", "GenBank", "2022", seq_a)
        r_ref_2020 = _make_row("REC-REF-2020", "SRC-W07", "SARS2_RefSeq", "YP_009724390.1", "RefSeq", "2020", seq_a, mapping_status="EXACT")
        r_gisaid = _make_row("REC-GISAID", "SRC-W01", "SARS2_GISAID", "EPI_ISL_123456", "GISAID", "2020", seq_a)

        _, dups_fwd, _ = validate_and_deduplicate_records([r_gb_2022, r_ref_2020, r_gisaid])
        _, dups_rev, _ = validate_and_deduplicate_records([r_gisaid, r_ref_2020, r_gb_2022])

        self.assertEqual(dups_fwd, dups_rev)
        self.assertEqual(len(dups_fwd), 3)
        self.assertEqual(len({d["unique_rbd_sequence_id"] for d in dups_fwd}), 1)

        reps = [d for d in dups_fwd if d["is_representative"] == "TRUE"]
        self.assertEqual(len(reps), 1)
        self.assertEqual(reps[0]["record_id"], "REC-REF-2020")

    def test_duplicate_record_id_raises_value_error(self) -> None:
        seq_a = "M" * 223
        r1 = _make_row("DUP-ID", "SRC-W01", "V1", "MN1", "GenBank", "2022", seq_a)
        r2 = _make_row("DUP-ID", "SRC-W02", "V2", "MN2", "GenBank", "2020", seq_a)
        with self.assertRaises(ValueError):
            validate_and_deduplicate_records([r1, r2])

    def test_cli_refuses_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            inp = tmp / "in.csv"
            meta_out = tmp / "meta.csv"
            dup_out = tmp / "dup.csv"
            sum_out = tmp / "sum.json"
            with inp.open("w", encoding="utf-8", newline="") as handle:
                w = csv.DictWriter(handle, fieldnames=SEQUENCE_METADATA_COLUMNS)
                w.writeheader()
            meta_out.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                validate_records_main(
                    [
                        "--input",
                        str(inp),
                        "--metadata-out",
                        str(meta_out),
                        "--duplicates-out",
                        str(dup_out),
                        "--summary-out",
                        str(sum_out),
                    ]
                )


class TestProcessedDuplicateMappingIntegrity(unittest.TestCase):
    """Audit actual data/processed/duplicate_mapping.csv against Gate 2 #4."""

    @classmethod
    def setUpClass(cls) -> None:
        with PROCESSED_METADATA.open("r", encoding="utf-8", newline="") as handle:
            cls.meta_rows = list(csv.DictReader(handle))
        with PROCESSED_DUPLICATES.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            cls.dup_cols = tuple(reader.fieldnames or ())
            cls.dup_rows = list(reader)

    def test_schema_and_exact_bijection_with_nonempty_metadata(self) -> None:
        self.assertEqual(validate_columns(self.dup_cols, DUPLICATE_MAPPING_COLUMNS), [])
        nonempty_meta = [r for r in self.meta_rows if r["rbd_sequence"]]
        self.assertEqual(len(self.dup_rows), len(nonempty_meta))
        self.assertEqual(
            {d["record_id"] for d in self.dup_rows},
            {r["record_id"] for r in nonempty_meta},
        )

    def test_every_cluster_has_unique_rep_and_exact_identical_sequence(self) -> None:
        meta_by_id = {r["record_id"]: r for r in self.meta_rows}
        by_uid: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
        for d in self.dup_rows:
            by_uid[d["unique_rbd_sequence_id"]].append(d)

        self.assertEqual(len(by_uid), 104)
        for uid, members in by_uid.items():
            reps = [m for m in members if m["is_representative"] == "TRUE"]
            self.assertEqual(len(reps), 1, f"{uid} must have exactly 1 representative")

            shas = {m["rbd_sequence_sha256"] for m in members}
            self.assertEqual(len(shas), 1)
            sha = next(iter(shas))
            self.assertEqual(len(sha), 64)
            self.assertEqual(uid, f"RBD_{sha[:12]}")

            seqs = {meta_by_id[m["record_id"]]["rbd_sequence"] for m in members}
            self.assertEqual(len(seqs), 1, f"Sequence mismatch inside {uid}")
            self.assertEqual(compute_sequence_sha256(next(iter(seqs))), sha)

            anchors = {meta_by_id[m["record_id"]]["reference_anchor_id"] for m in members}
            self.assertEqual(len(anchors), 1, f"Mixed anchors inside {uid}")

            statuses = {meta_by_id[m["record_id"]]["record_status"] for m in members}
            self.assertEqual(len(statuses), 1, f"Mixed record_status inside {uid}")

    def test_known_cross_source_duplicates_are_grouped(self) -> None:
        uid_by_rec = {d["record_id"]: d["unique_rbd_sequence_id"] for d in self.dup_rows}

        # WIV1 (SRC-W01/W02/W04/W07) and Rs4874 (SRC-W04) share identical canonical RBD
        self.assertEqual(uid_by_rec["W07-GE2013-WIV1"], uid_by_rec["W04-Rs4874"])
        self.assertEqual(uid_by_rec["W07-GE2013-WIV1"], uid_by_rec["W02-WIV1"])

        # NeoCoV (SRC-W13) and PML-PHE1-2011 (SRC-W11) are the same virus/RBD
        self.assertEqual(uid_by_rec["W13-NeoCoV"], uid_by_rec["W11-PML_PHE1_2011"])

        # PDF-2180 across SRC-W11 and SRC-W13
        self.assertEqual(uid_by_rec["W13-PDF_2180"], uid_by_rec["W11-PDF2180"])

        # HsItaly2011 (SRC-W12) and HSavi-2011 (SRC-W11)
        self.assertEqual(uid_by_rec["W12-HsItaly2011"], uid_by_rec["W11-HSavi_2011"])

        # BtCoV/Ii/GD/2014-422 (SRC-W14) and Bt-CoV 422 (SRC-W11)
        self.assertEqual(uid_by_rec["W14-LUO2018-422"], uid_by_rec["W11-Bt_CoV_422"])

        # HKU3-1 (SRC-W01) and HKU3-13 (SRC-W02)
        self.assertEqual(uid_by_rec["W01-69-HKU3_1_DQ022305"], uid_by_rec["W02-HKU3_13"])

        # SARS-CoV-2 across 6 independent sources
        sars2_uid = uid_by_rec["W07-LAN2020-SARS2"]
        for rid in ("W01-28-SARS_CoV_2_MN908947", "W02-Wuhan", "W03-SARS_CoV_2_Wuhan_Hu_1", "W06-GUO-SARS_CoV_2", "W11-SARS2"):
            self.assertEqual(uid_by_rec[rid], sars2_uid)

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(
            Path("data/raw"), Path("data/processed/source_manifest.csv")
        )
        self.assertTrue(audit.is_clean)


if __name__ == "__main__":
    unittest.main()
