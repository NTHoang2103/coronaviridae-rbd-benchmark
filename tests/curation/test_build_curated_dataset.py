"""Unit and Gate 2 integration tests for curated dataset assembly (Checkpoint 2.6)."""

from __future__ import annotations

import csv
import io
import json
from pathlib import Path
import tempfile
import unittest

from Bio import SeqIO

from src.curation.build_curated_dataset import (
    CURATION_LOG_COLUMNS,
    build_benchmark_tables,
    format_fasta_record,
    main as build_main,
)
from src.curation.inspect_sources import audit_against_manifest, compute_sha256
from src.curation.reconcile_measurements import RECONCILED_LABELS_COLUMNS
from src.curation.schemas import (
    ALLOWED_CONSENSUS_LABELS,
    BENCHMARK_DATASET_COLUMNS,
    DOI_PATTERN,
    PROJECT_DATASET_VERSION,
    REFERENCE_ANCHORS,
    REQUIRED_HUMAN_SPECIES,
    SEQUENCE_METADATA_COLUMNS,
    STANDARD_AMINO_ACIDS,
    validate_columns,
)

V = PROJECT_DATASET_VERSION
BENCHMARK_CSV = Path(f"data/processed/coronaviridae_rbd_benchmark_{V}.csv")
BENCHMARK_FASTA = Path(f"data/processed/coronaviridae_rbd_benchmark_{V}.fasta")
CURATION_LOG = Path("data/processed/curation_log.csv")
SUMMARY_JSON = Path(f"data/intermediate/checkpoint2_6_build_summary_{V}.json")
SEQUENCE_METADATA = Path("data/processed/sequence_metadata.csv")
DUPLICATE_MAPPING = Path("data/processed/duplicate_mapping.csv")
WETLAB_MEASUREMENTS = Path("data/processed/wetlab_measurements.csv")
REVIEW_RECORDS = Path("data/processed/review_records.csv")
EXCLUDED_RECORDS = Path("data/processed/excluded_records.csv")
SOURCE_MANIFEST = Path("data/processed/source_manifest.csv")
DATASET_CARD = Path("data/processed/dataset_card.md")
DATA_DICTIONARY = Path("data/processed/data_dictionary.md")
QUALITY_REPORT = Path("data/processed/quality_report.md")


def _synthetic_bundle(
    *,
    ace2_lbl: str = "1",
    dpp4_lbl: str = "0",
    origin: str = "natural_wildtype",
    repo: str = "GenBank",
    acc: str = "MN000001",
    mapping_status: str = "EXACT",
    include_human_meas: bool = True,
) -> tuple[
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
]:
    seq = "A" * 223
    uid = "RBD_0123456789ab"
    meta = {col: "" for col in SEQUENCE_METADATA_COLUMNS}
    meta.update(
        {
            "record_id": "REC-01",
            "unique_rbd_sequence_id": uid,
            "source_id": "SRC-W01",
            "virus_name": "TestCoV",
            "accession_id": acc,
            "accession_repository": repo,
            "taxonomy_genus": "Betacoronavirus",
            "subgenus_or_clade": "Sarbecovirus (Clade 1b)",
            "publication_year": "2022",
            "sequence_origin_type": origin,
            "is_sars2_variant": "FALSE",
            "reference_anchor_id": "SARBECO_CLADE1B_SARS2",
            "rbd_start": "319",
            "rbd_end": "541",
            "numbering_convention": "SARS2_YP_009724390.1",
            "mapping_status": mapping_status,
            "rbd_sequence": seq,
            "rbd_length": str(len(seq)),
            "record_status": "ACCEPTED",
            "source_doi": "10.1038/s41586-022-04464-z",
        }
    )
    dup = {
        "unique_rbd_sequence_id": uid,
        "rbd_sequence_sha256": "a" * 64,
        "record_id": "REC-01",
        "source_id": "SRC-W01",
        "accession_id": acc,
        "virus_name": "TestCoV",
        "is_representative": "TRUE",
    }
    rec = {col: "" for col in RECONCILED_LABELS_COLUMNS}
    rec.update(
        {
            "unique_rbd_sequence_id": uid,
            "representative_record_id": "REC-01",
            "virus_name": "TestCoV",
            "representative_accession_id": acc,
            "taxonomy_genus": "Betacoronavirus",
            "subgenus_or_clade": "Sarbecovirus (Clade 1b)",
            "is_sars2_variant": "FALSE",
            "reference_anchor_id": "SARBECO_CLADE1B_SARS2",
            "numbering_convention": "SARS2_YP_009724390.1",
            "rbd_length": str(len(seq)),
            "sequence_record_status": "ACCEPTED",
            "n_sequence_records": "1",
            "contributing_source_ids": "SRC-W01",
            "earliest_publication_year": "2022",
            "binds_hACE2": ace2_lbl,
            "binds_hACE2_assay_categories": "biochemical_binding" if ace2_lbl != "NA" else "",
            "binds_hACE2_n_measurements": "1" if ace2_lbl != "NA" else "0",
            "binds_hDPP4": dpp4_lbl,
            "binds_hDPP4_assay_categories": "functional_entry" if dpp4_lbl != "NA" else "",
            "binds_hDPP4_n_measurements": "1" if dpp4_lbl != "NA" else "0",
        }
    )
    meas: list[dict[str, str]] = []
    if include_human_meas:
        if ace2_lbl in {"0", "1"}:
            meas.append(
                {
                    "measurement_id": "MEAS-1",
                    "record_id": "REC-01",
                    "unique_rbd_sequence_id": uid,
                    "source_id": "SRC-W01",
                    "source_doi": "10.1038/s41586-022-04464-z",
                    "target_receptor": "hACE2",
                    "target_receptor_species": REQUIRED_HUMAN_SPECIES,
                    "target_receptor_uniprot": "Q9BYF1",
                    "assay_category": "biochemical_binding",
                    "assay_method": "yeast_display",
                    "construct_type": "soluble_RBD",
                    "experimental_conditions": "untreated",
                    "quantitative_value": "10.0",
                    "unit": "-log10(KD)",
                    "reported_call": ace2_lbl,
                    "threshold_as_reported": ">=6",
                    "notes": "",
                }
            )
        if dpp4_lbl in {"0", "1"}:
            meas.append(
                {
                    "measurement_id": "MEAS-2",
                    "record_id": "REC-01",
                    "unique_rbd_sequence_id": uid,
                    "source_id": "SRC-W01",
                    "source_doi": "10.1038/s41586-022-04464-z",
                    "target_receptor": "hDPP4",
                    "target_receptor_species": REQUIRED_HUMAN_SPECIES,
                    "target_receptor_uniprot": "P27487",
                    "assay_category": "functional_entry",
                    "assay_method": "VSV_pseudotype",
                    "construct_type": "full_length_spike",
                    "experimental_conditions": "untreated",
                    "quantitative_value": "0.5",
                    "unit": "fold",
                    "reported_call": dpp4_lbl,
                    "threshold_as_reported": "<3x",
                    "notes": "",
                }
            )
    excl = [
        {
            "record_id": "EX-1",
            "source_id": "SRC-W01",
            "virus_name": "Anc1",
            "exclusion_rule_id": "DEC-04",
            "exclusion_reason": "ancestral",
            "source_doi": "10.1038/s41586-022-04464-z",
        }
    ]
    return ([meta], [dup], meas, [rec], [], excl, [])


class TestBuildCuratedDatasetGuards(unittest.TestCase):
    """Verify Gate 2 enforcement guards and FASTA serialization on synthetic inputs."""

    def test_fasta_round_trip_preserves_id_and_exact_sequence(self) -> None:
        seq = "ACDEFGHIKLMNPQRSTVWY" * 12
        row = {
            "unique_rbd_sequence_id": "RBD_0123456789ab",
            "representative_accession_id": "YP_009724390.1",
            "reference_anchor_id": "SARBECO_CLADE1B_SARS2",
            "binds_hACE2": "1",
            "binds_hDPP4": "CONFLICT",
            "virus_name": "Wuhan",
            "rbd_sequence": seq,
        }
        fasta = format_fasta_record(row)
        parsed = list(SeqIO.parse(io.StringIO(fasta), "fasta"))
        self.assertEqual(len(parsed), 1)
        self.assertEqual(parsed[0].id, "RBD_0123456789ab")
        self.assertEqual(str(parsed[0].seq), seq)

    def test_holds_out_accepted_rbd_with_conflict_on_both_receptors(self) -> None:
        bundle = _synthetic_bundle(ace2_lbl="CONFLICT", dpp4_lbl="CONFLICT")
        rows, fasta, _, summary = build_benchmark_tables(*bundle)
        self.assertEqual(rows, [])
        self.assertEqual(fasta, "")
        self.assertEqual(len(summary["held_out_accepted_no_strict_binary_label"]), 1)

    def test_blocks_gisaid_non_natural_unverified_and_ungrounded_labels(self) -> None:
        with self.assertRaises(ValueError):
            build_benchmark_tables(*_synthetic_bundle(repo="GISAID", acc="EPI_ISL_999"))
        with self.assertRaises(ValueError):
            build_benchmark_tables(*_synthetic_bundle(origin="engineered_mutant"))
        with self.assertRaises(ValueError):
            build_benchmark_tables(*_synthetic_bundle(mapping_status="REVIEW"))
        with self.assertRaises(ValueError):
            build_benchmark_tables(*_synthetic_bundle(include_human_meas=False))

    def test_cli_refuses_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            existing = tmp / "bench.csv"
            existing.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                build_main(
                    [
                        "--benchmark-csv-out",
                        str(existing),
                        "--benchmark-fasta-out",
                        str(tmp / "bench.fasta"),
                        "--curation-log-out",
                        str(tmp / "log.csv"),
                        "--summary-out",
                        str(tmp / "sum.json"),
                        "--log-file",
                        str(tmp / "run.log"),
                    ]
                )


class TestGate2ProcessedDeliverables(unittest.TestCase):
    """End-to-end Gate 2 acceptance audit on actual v1.0 Phase 2 deliverables."""

    @classmethod
    def setUpClass(cls) -> None:
        with BENCHMARK_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.bench_cols = tuple(r.fieldnames or ())
            cls.bench_rows = list(r)
        with BENCHMARK_FASTA.open("r", encoding="utf-8") as f:
            cls.fasta_records = list(SeqIO.parse(f, "fasta"))
        with CURATION_LOG.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.log_cols = tuple(r.fieldnames or ())
            cls.log_rows = list(r)
        with SEQUENCE_METADATA.open("r", encoding="utf-8", newline="") as f:
            cls.meta_rows = list(csv.DictReader(f))
        with WETLAB_MEASUREMENTS.open("r", encoding="utf-8", newline="") as f:
            cls.wetlab_rows = list(csv.DictReader(f))
        with REVIEW_RECORDS.open("r", encoding="utf-8", newline="") as f:
            cls.review_rows = list(csv.DictReader(f))
        cls.summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))

    def test_schemas_and_exact_csv_fasta_bijection(self) -> None:
        self.assertEqual(validate_columns(self.bench_cols, BENCHMARK_DATASET_COLUMNS), [])
        self.assertEqual(validate_columns(self.log_cols, CURATION_LOG_COLUMNS), [])
        self.assertEqual(len(self.bench_rows), 87)
        self.assertEqual(len(self.fasta_records), 87)
        self.assertEqual(len(self.log_rows), 7)
        for lrow in self.log_rows:
            self.assertEqual(lrow["status"], "COMPLETED")

        for brow, frec in zip(self.bench_rows, self.fasta_records):
            self.assertEqual(frec.id, brow["unique_rbd_sequence_id"])
            self.assertEqual(str(frec.seq), brow["rbd_sequence"])

    def test_all_six_gate2_invariants_on_benchmark_v1_0(self) -> None:
        meta_by_rec = {r["record_id"]: r for r in self.meta_rows}
        wetlab_by_uid_rec: dict[tuple[str, str], list[dict[str, str]]] = {}
        for m in self.wetlab_rows:
            if (
                m["unique_rbd_sequence_id"]
                and m["target_receptor_species"] == REQUIRED_HUMAN_SPECIES
                and m["reported_call"] != "NA"
            ):
                wetlab_by_uid_rec.setdefault(
                    (m["unique_rbd_sequence_id"], m["target_receptor"]), []
                ).append(m)

        seen_uids: set[str] = set()
        seen_seqs: set[str] = set()
        hace2_bin = 0
        hdpp4_bin = 0

        for row in self.bench_rows:
            uid = row["unique_rbd_sequence_id"]
            seq = row["rbd_sequence"]
            self.assertNotIn(uid, seen_uids)
            self.assertNotIn(seq, seen_seqs)
            seen_uids.add(uid)
            seen_seqs.add(seq)

            self.assertEqual(row["record_status"], "ACCEPTED")
            self.assertEqual(row["dataset_version"], V)
            self.assertIn(row["reference_anchor_id"], REFERENCE_ANCHORS)
            self.assertTrue(row["numbering_convention"])
            self.assertEqual(int(row["rbd_length"]), len(seq))
            self.assertTrue(set(seq) <= STANDARD_AMINO_ACIDS)

            rep = meta_by_rec[row["representative_record_id"]]
            self.assertEqual(rep["record_status"], "ACCEPTED")
            self.assertEqual(rep["sequence_origin_type"], "natural_wildtype")
            self.assertNotEqual(rep["accession_repository"].upper(), "GISAID")
            self.assertFalse(row["representative_accession_id"].upper().startswith("EPI_ISL_"))
            self.assertRegex(rep["source_doi"], DOI_PATTERN)
            self.assertIn(rep["mapping_status"], ("EXACT", "ALIGNED_VERIFIED"))

            self.assertIn(row["binds_hACE2"], ALLOWED_CONSENSUS_LABELS)
            self.assertIn(row["binds_hDPP4"], ALLOWED_CONSENSUS_LABELS)
            self.assertTrue(
                row["binds_hACE2"] in {"0", "1"} or row["binds_hDPP4"] in {"0", "1"},
                f"Benchmark row {uid} has no strict binary label",
            )

            for receptor, col in (("hACE2", "binds_hACE2"), ("hDPP4", "binds_hDPP4")):
                if row[col] in {"0", "1"}:
                    ev = wetlab_by_uid_rec.get((uid, receptor), [])
                    self.assertGreaterEqual(len(ev), 1)
                    self.assertEqual(int(row[f"{col}_n_measurements"]), len(ev))
                    if receptor == "hACE2":
                        hace2_bin += 1
                    else:
                        hdpp4_bin += 1

        self.assertEqual(hace2_bin, 47)
        self.assertEqual(hdpp4_bin, 76)
        # Rf1 (CONFLICT/CONFLICT) is held out of benchmark and logged in review_records.csv
        self.assertNotIn("RBD_5c2db269903f", seen_uids)
        rf1_reviews = [
            r for r in self.review_rows if r["unique_rbd_sequence_id"] == "RBD_5c2db269903f"
        ]
        self.assertEqual(
            {r["review_category"] for r in rf1_reviews},
            {"label_conflict_hACE2", "label_conflict_hDPP4"},
        )

    def test_processed_artifact_sha256_digests_and_gate2_docs_verified(self) -> None:
        self.assertTrue(self.summary["gate2_all_passed"])
        digests = self.summary["processed_artifact_sha256"]
        self.assertEqual(len(digests), 9)
        for rel_path, expected_sha in digests.items():
            actual_sha = compute_sha256(Path(rel_path))
            self.assertEqual(actual_sha, expected_sha, f"SHA-256 drift in {rel_path}")

        for doc_path in (DATASET_CARD, DATA_DICTIONARY, QUALITY_REPORT):
            self.assertTrue(doc_path.exists(), f"Missing Gate 2 doc: {doc_path}")
            content = doc_path.read_text(encoding="utf-8")
            self.assertGreater(len(content), 1500)
            self.assertIn(V, content)
            self.assertIn("87", content)

        # Verify dataset_card.md records exact benchmark CSV & FASTA SHA-256
        card_text = DATASET_CARD.read_text(encoding="utf-8")
        self.assertIn(digests[BENCHMARK_CSV.as_posix()], card_text)
        self.assertIn(digests[BENCHMARK_FASTA.as_posix()], card_text)

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(Path("data/raw"), SOURCE_MANIFEST)
        self.assertTrue(audit.is_clean)


if __name__ == "__main__":
    unittest.main()
