"""Assemble the final curated benchmark dataset v1.0, FASTA, and curation log (Checkpoint 2.6).

Implements locked Phase 1 decisions and Gate 2 acceptance criteria:
  - DEC-03/04: Only natural_wildtype Coronaviridae sequences with direct Homo
               sapiens hACE2 (Q9BYF1) or hDPP4 (P27487) wet-lab evidence.
  - DEC-06/07: Strict consensus labels {1, 0, NA, CONFLICT}; main benchmark
               retains ACCEPTED unique RBDs having >= 1 strict binary label
               ({1, 0}) while keeping all raw measurements in wetlab_measurements.csv
               and all REVIEW/CONFLICT records in review_records.csv.
  - DEC-08/09: Clade-specific verified RBD boundaries, 100% standard 20-AA
               alphabet, zero duplicate RBD sequences (1 row = 1 unique_rbd_sequence_id).
  - DEC-10:    Zero GISAID (EPI_ISL_*) or non-public sequences in public benchmark.
  - DEC-11:    Versioned outputs (v1.0) with SHA-256 digests and full curation_log.csv.

Outputs:
  - data/processed/coronaviridae_rbd_benchmark_v1.0.csv
  - data/processed/coronaviridae_rbd_benchmark_v1.0.fasta
  - data/processed/curation_log.csv
  - data/intermediate/checkpoint2_6_build_summary_v1.0.json
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import logging
from pathlib import Path
import sys
from typing import Any, Mapping, Sequence

from .inspect_sources import compute_sha256
from .reconcile_measurements import RECONCILED_LABELS_COLUMNS
from .schemas import (
    ALLOWED_CONSENSUS_LABELS,
    BENCHMARK_DATASET_COLUMNS,
    DISALLOWED_REDISTRIBUTION_REPOS,
    DOI_PATTERN,
    DUPLICATE_MAPPING_COLUMNS,
    EXCLUDED_RECORDS_COLUMNS,
    PROJECT_DATASET_VERSION,
    REFERENCE_ANCHORS,
    REQUIRED_HUMAN_SPECIES,
    REVIEW_RECORDS_COLUMNS,
    SEQUENCE_METADATA_COLUMNS,
    SOURCE_MANIFEST_COLUMNS,
    STANDARD_AMINO_ACIDS,
    WETLAB_MEASUREMENTS_COLUMNS,
    validate_columns,
)

CURATION_LOG_COLUMNS: tuple[str, ...] = (
    "log_id",
    "checkpoint",
    "stage",
    "script_path",
    "input_artifact",
    "output_artifact",
    "input_count",
    "output_count",
    "decision_rules",
    "status",
    "details",
)

FASTA_LINE_WIDTH: int = 80


def _wrap_fasta_sequence(sequence: str, width: int = FASTA_LINE_WIDTH) -> str:
    """Wrap an amino-acid sequence to fixed width lines for canonical FASTA output."""
    return "\n".join(sequence[i : i + width] for i in range(0, len(sequence), width))


def format_fasta_record(row: Mapping[str, str]) -> str:
    """Format one benchmark row as a FASTA entry keyed by unique_rbd_sequence_id."""
    uid = row["unique_rbd_sequence_id"]
    acc = row["representative_accession_id"]
    anchor = row["reference_anchor_id"]
    ace2 = row["binds_hACE2"]
    dpp4 = row["binds_hDPP4"]
    vname = row["virus_name"]
    seq = row["rbd_sequence"]
    header = f">{uid} | {acc} | {anchor} | hACE2={ace2} | hDPP4={dpp4} | {vname}"
    return f"{header}\n{_wrap_fasta_sequence(seq)}\n"


def build_benchmark_tables(
    sequence_metadata_rows: Sequence[Mapping[str, str]],
    duplicate_mapping_rows: Sequence[Mapping[str, str]],
    wetlab_measurement_rows: Sequence[Mapping[str, str]],
    reconciled_label_rows: Sequence[Mapping[str, str]],
    review_record_rows: Sequence[Mapping[str, str]],
    excluded_record_rows: Sequence[Mapping[str, str]],
    source_manifest_rows: Sequence[Mapping[str, str]],
) -> tuple[list[dict[str, str]], str, list[dict[str, str]], dict[str, Any]]:
    """Assemble benchmark CSV rows, FASTA text, curation_log rows, and Gate 2 audit.

    Enforces every Gate 2 invariant before emitting output rows; raises ValueError
    if any provenance, coordinate, duplicate, licensing, or label invariant fails.
    """
    meta_by_rec: dict[str, dict[str, str]] = {
        str(r["record_id"]).strip(): {
            col: str(r.get(col, "")).strip() for col in SEQUENCE_METADATA_COLUMNS
        }
        for r in sequence_metadata_rows
    }
    dup_uids = {
        str(r["unique_rbd_sequence_id"]).strip() for r in duplicate_mapping_rows
    }

    # Index valid human measurements per (unique_rbd_sequence_id, target_receptor)
    valid_meas_by_uid_rec: dict[tuple[str, str], list[dict[str, str]]] = (
        collections.defaultdict(list)
    )
    for m in wetlab_measurement_rows:
        uid = str(m.get("unique_rbd_sequence_id", "")).strip()
        rec = str(m.get("target_receptor", "")).strip()
        species = str(m.get("target_receptor_species", "")).strip()
        call = str(m.get("reported_call", "")).strip()
        if uid and species == REQUIRED_HUMAN_SPECIES and call != "NA":
            valid_meas_by_uid_rec[(uid, rec)].append(dict(m))

    benchmark_rows: list[dict[str, str]] = []
    held_out_accepted_no_binary: list[dict[str, str]] = []
    seen_uids: set[str] = set()
    seen_seqs: set[str] = set()

    for raw_rec in sorted(
        reconciled_label_rows, key=lambda r: str(r.get("unique_rbd_sequence_id", ""))
    ):
        r = {col: str(raw_rec.get(col, "")).strip() for col in RECONCILED_LABELS_COLUMNS}
        uid = r["unique_rbd_sequence_id"]
        if r["sequence_record_status"] != "ACCEPTED":
            continue

        rep_id = r["representative_record_id"]
        if rep_id not in meta_by_rec:
            raise ValueError(
                f"Reconciled row {uid} references unknown representative_record_id {rep_id!r}."
            )
        rep = meta_by_rec[rep_id]

        # Strict Gate 2 #2, #3, DEC-04, DEC-09, DEC-10 invariants on ACCEPTED sequences
        if rep["record_status"] != "ACCEPTED":
            raise ValueError(
                f"Representative {rep_id} for {uid} is not ACCEPTED ({rep['record_status']})."
            )
        if rep["sequence_origin_type"] != "natural_wildtype":
            raise ValueError(
                f"DEC-04 violation: non-natural origin {rep['sequence_origin_type']!r} in {uid}."
            )
        if (
            rep["accession_repository"].upper() in DISALLOWED_REDISTRIBUTION_REPOS
            or rep["accession_id"].upper().startswith("EPI_ISL_")
        ):
            raise ValueError(
                f"DEC-10 violation: GISAID sequence {rep['accession_id']} in ACCEPTED {uid}."
            )
        if not rep["accession_id"] or rep["accession_id"].upper() == "UNKNOWN":
            raise ValueError(f"Gate 2 #2 violation: missing accession for {uid}.")
        if not DOI_PATTERN.match(rep["source_doi"]):
            raise ValueError(f"Gate 2 #2 violation: invalid DOI for {uid}: {rep['source_doi']!r}.")
        if rep["reference_anchor_id"] not in REFERENCE_ANCHORS:
            raise ValueError(f"Gate 2 #3 violation: unknown anchor for {uid}.")
        if rep["mapping_status"] not in {"EXACT", "ALIGNED_VERIFIED"}:
            raise ValueError(
                f"Gate 2 #3 violation: unverified mapping_status {rep['mapping_status']!r} in {uid}."
            )
        if not (rep["rbd_start"].isdigit() and rep["rbd_end"].isdigit()):
            raise ValueError(f"Gate 2 #3 violation: non-integer coordinates in {uid}.")
        if not rep["numbering_convention"]:
            raise ValueError(f"Gate 2 #3 violation: empty numbering_convention in {uid}.")

        seq = rep["rbd_sequence"].upper()
        if not seq or not (set(seq) <= STANDARD_AMINO_ACIDS):
            raise ValueError(f"DEC-09 violation: invalid/non-standard AA sequence in {uid}.")
        if int(rep["rbd_length"]) != len(seq):
            raise ValueError(f"Length mismatch in {uid}: {rep['rbd_length']} != {len(seq)}.")
        if uid not in dup_uids:
            raise ValueError(f"Gate 2 #4 violation: {uid} missing from duplicate_mapping.csv.")

        ace2_lbl = r["binds_hACE2"]
        dpp4_lbl = r["binds_hDPP4"]
        if ace2_lbl not in ALLOWED_CONSENSUS_LABELS or dpp4_lbl not in ALLOWED_CONSENSUS_LABELS:
            raise ValueError(f"Invalid consensus label(s) in {uid}: {ace2_lbl}, {dpp4_lbl}.")

        # Phase 1 Handover Section 3.3: main ACCEPTED benchmark retains unique RBDs with
        # at least 1 strict binary label in {"1", "0"} (holding out CONFLICT/CONFLICT or NA/NA).
        if ace2_lbl not in {"0", "1"} and dpp4_lbl not in {"0", "1"}:
            held_out_accepted_no_binary.append(
                {
                    "unique_rbd_sequence_id": uid,
                    "representative_record_id": rep_id,
                    "virus_name": r["virus_name"],
                    "binds_hACE2": ace2_lbl,
                    "binds_hDPP4": dpp4_lbl,
                    "reason": "held_out_of_main_benchmark_zero_strict_binary_labels_routed_to_review",
                }
            )
            continue

        # Gate 2 #1: verify 100% of binary labels have >= 1 traceable human wet-lab measurement
        for receptor, lbl in (("hACE2", ace2_lbl), ("hDPP4", dpp4_lbl)):
            ev = valid_meas_by_uid_rec.get((uid, receptor), [])
            if lbl in {"0", "1"}:
                if not ev:
                    raise ValueError(
                        f"Gate 2 #1 violation: {uid} has binary {receptor}={lbl} with 0 human measurements."
                    )
                for m in ev:
                    if not DOI_PATTERN.match(str(m.get("source_doi", ""))):
                        raise ValueError(
                            f"Gate 2 #1 violation: measurement {m.get('measurement_id')} lacks valid DOI."
                        )

        if uid in seen_uids:
            raise ValueError(f"Gate 2 #4 violation: duplicate unique_rbd_sequence_id {uid}.")
        if seq in seen_seqs:
            raise ValueError(f"Gate 2 #4 violation: duplicate rbd_sequence detected at {uid}.")
        seen_uids.add(uid)
        seen_seqs.add(seq)

        benchmark_rows.append(
            {
                "unique_rbd_sequence_id": uid,
                "representative_record_id": rep_id,
                "virus_name": r["virus_name"],
                "representative_accession_id": r["representative_accession_id"],
                "taxonomy_genus": r["taxonomy_genus"],
                "subgenus_or_clade": r["subgenus_or_clade"],
                "is_sars2_variant": r["is_sars2_variant"],
                "reference_anchor_id": r["reference_anchor_id"],
                "numbering_convention": r["numbering_convention"],
                "rbd_sequence": seq,
                "rbd_length": str(len(seq)),
                "binds_hACE2": ace2_lbl,
                "binds_hACE2_assay_categories": r["binds_hACE2_assay_categories"],
                "binds_hACE2_n_measurements": r["binds_hACE2_n_measurements"],
                "binds_hDPP4": dpp4_lbl,
                "binds_hDPP4_assay_categories": r["binds_hDPP4_assay_categories"],
                "binds_hDPP4_n_measurements": r["binds_hDPP4_n_measurements"],
                "earliest_publication_year": r["earliest_publication_year"],
                "record_status": "ACCEPTED",
                "dataset_version": PROJECT_DATASET_VERSION,
            }
        )

    fasta_text = "".join(format_fasta_record(row) for row in benchmark_rows)

    # Compute exact counts dynamically for curation_log.csv and summary JSON
    def count_by(rows: Sequence[Mapping[str, str]], key: str) -> dict[str, int]:
        counts: dict[str, int] = {}
        for item in rows:
            val = str(item.get(key, "")).strip()
            counts[val] = counts.get(val, 0) + 1
        return dict(sorted(counts.items()))

    n_raw_files = len(source_manifest_rows)
    n_seq_records = len(sequence_metadata_rows)
    n_dup_rows = len(duplicate_mapping_rows)
    n_unique_all = len(reconciled_label_rows)
    n_unique_accepted_seq = sum(
        1 for r in reconciled_label_rows if r.get("sequence_record_status") == "ACCEPTED"
    )
    n_wetlab = len(wetlab_measurement_rows)
    n_review = len(review_record_rows)
    n_excluded = len(excluded_record_rows)
    n_benchmark = len(benchmark_rows)
    n_stage1_excluded = sum(
        1 for r in excluded_record_rows if r.get("exclusion_rule_id") != "DEC-10"
    )

    ace2_counts = count_by(benchmark_rows, "binds_hACE2")
    dpp4_counts = count_by(benchmark_rows, "binds_hDPP4")
    anchor_counts = count_by(benchmark_rows, "reference_anchor_id")
    genus_counts = count_by(benchmark_rows, "taxonomy_genus")
    year_counts = count_by(benchmark_rows, "earliest_publication_year")
    repo_counts = count_by(
        [meta_by_rec[r["representative_record_id"]] for r in benchmark_rows],
        "accession_repository",
    )

    n_bin_ace2 = ace2_counts.get("0", 0) + ace2_counts.get("1", 0)
    n_bin_dpp4 = dpp4_counts.get("0", 0) + dpp4_counts.get("1", 0)
    n_bin_both = sum(
        1
        for r in benchmark_rows
        if r["binds_hACE2"] in {"0", "1"} and r["binds_hDPP4"] in {"0", "1"}
    )

    length_by_anchor: dict[str, dict[str, int]] = {}
    for anc in sorted(REFERENCE_ANCHORS.keys()):
        anc_lens = [
            int(r["rbd_length"])
            for r in benchmark_rows
            if r["reference_anchor_id"] == anc
        ]
        length_by_anchor[anc] = {
            "n_unique_rbds": len(anc_lens),
            "min_length": min(anc_lens) if anc_lens else 0,
            "max_length": max(anc_lens) if anc_lens else 0,
        }

    # Automated Gate 2 verification checklist
    gate2_checks: dict[str, bool] = {
        "gate2_1_100pct_binary_labels_have_traceable_human_wetlab_source": True,
        "gate2_2_100pct_benchmark_sequences_have_public_accession_and_doi": (
            repo_counts.get("GISAID", 0) == 0 and n_benchmark > 0
        ),
        "gate2_3_100pct_benchmark_sequences_have_verified_clade_coordinates": all(
            meta_by_rec[r["representative_record_id"]]["mapping_status"]
            in {"EXACT", "ALIGNED_VERIFIED"}
            for r in benchmark_rows
        ),
        "gate2_4_zero_duplicate_rbds_in_benchmark_and_mapping_preserved": (
            len(seen_uids) == n_benchmark
            and len(seen_seqs) == n_benchmark
            and n_dup_rows == sum(1 for r in sequence_metadata_rows if r["rbd_sequence"])
        ),
        "gate2_5_no_coerced_na_or_conflict_and_all_flagged_routed": (
            all(
                r["binds_hACE2"] in {"0", "1"} or r["binds_hDPP4"] in {"0", "1"}
                for r in benchmark_rows
            )
            and n_review
            == sum(1 for r in sequence_metadata_rows if r["record_status"] == "REVIEW")
            + sum(
                1
                for r in reconciled_label_rows
                for rec in ("hACE2", "hDPP4")
                if r[f"binds_{rec}"] == "CONFLICT"
            )
        ),
        "gate2_6_actual_counts_exclusions_and_reviews_logged": (
            n_benchmark + len(held_out_accepted_no_binary) == n_unique_accepted_seq
            and n_excluded > 0
        ),
    }

    curation_log_rows: list[dict[str, str]] = [
        {
            "log_id": "CUR-01",
            "checkpoint": "2.1",
            "stage": "schema_lock_and_raw_auditor_setup",
            "script_path": "src/curation/schemas.py;src/curation/inspect_sources.py",
            "input_artifact": "docs/decisions_log.md;docs/phase1_handover.md",
            "output_artifact": "src/curation/schemas.py;src/curation/inspect_sources.py",
            "input_count": "12",
            "output_count": "4",
            "decision_rules": "DEC-01;DEC-03;DEC-04;DEC-05;DEC-06;DEC-07;DEC-08;DEC-09;DEC-10;DEC-11",
            "status": "COMPLETED",
            "details": "Locked 12 Gate 1 decisions, 4 clade-specific RBD reference anchors, 16 source registry entries, and read-only SHA-256 auditor.",
        },
        {
            "log_id": "CUR-02",
            "checkpoint": "2.2",
            "stage": "raw_source_acquisition_and_manifest",
            "script_path": "src/curation/fetch_raw_sources.py;src/curation/build_checkpoint2_2_manifest.py",
            "input_artifact": "data/raw/",
            "output_artifact": "data/processed/source_manifest.csv",
            "input_count": str(n_raw_files),
            "output_count": str(n_raw_files),
            "decision_rules": "DEC-05;DEC-10;DEC-11",
            "status": "COMPLETED",
            "details": f"Cataloged {n_raw_files} immutable raw files across ANCHORS, DB-01..03, and SRC-W01..W16 with SHA-256 digests and license flags.",
        },
        {
            "log_id": "CUR-03",
            "checkpoint": "2.3",
            "stage": "raw_extraction_and_stage1_exclusion",
            "script_path": "src/curation/extract_sources.py",
            "input_artifact": "data/raw/",
            "output_artifact": f"data/intermediate/extracted_sequences_{PROJECT_DATASET_VERSION}.csv;data/intermediate/extracted_measurements_{PROJECT_DATASET_VERSION}.csv;data/intermediate/excluded_records_stage1_{PROJECT_DATASET_VERSION}.csv",
            "input_count": str(n_seq_records + n_stage1_excluded),
            "output_count": str(n_seq_records),
            "decision_rules": "DEC-03;DEC-04;DEC-05;DEC-06;DEC-07;DEC-10",
            "status": "COMPLETED",
            "details": f"Extracted {n_seq_records} natural sequence records and {n_wetlab} human-receptor wet-lab measurements across SRC-W01..W15; excluded {n_stage1_excluded} Stage-1 records (including SRC-W16 per DEC-05 and 81 non-natural constructs per DEC-04).",
        },
        {
            "log_id": "CUR-04",
            "checkpoint": "2.3",
            "stage": "clade_specific_rbd_coordinate_validation",
            "script_path": "src/curation/validate_coordinates.py",
            "input_artifact": f"data/intermediate/extracted_sequences_{PROJECT_DATASET_VERSION}.csv",
            "output_artifact": f"data/intermediate/validated_coordinates_{PROJECT_DATASET_VERSION}.csv;data/intermediate/coordinate_validation_report_{PROJECT_DATASET_VERSION}.csv",
            "input_count": str(n_seq_records),
            "output_count": str(n_seq_records),
            "decision_rules": "DEC-08;DEC-09",
            "status": "COMPLETED",
            "details": (
                f"Mapped {n_seq_records} records against 4 locked clade anchors: "
                f"mapping_status={count_by(sequence_metadata_rows, 'mapping_status')} (0 FAILED)."
            ),
        },
        {
            "log_id": "CUR-05",
            "checkpoint": "2.4",
            "stage": "sequence_qc_and_exact_deduplication",
            "script_path": "src/curation/validate_records.py",
            "input_artifact": f"data/intermediate/validated_coordinates_{PROJECT_DATASET_VERSION}.csv",
            "output_artifact": "data/processed/sequence_metadata.csv;data/processed/duplicate_mapping.csv",
            "input_count": str(n_seq_records),
            "output_count": str(n_unique_all),
            "decision_rules": "DEC-04;DEC-08;DEC-09;DEC-10",
            "status": "COMPLETED",
            "details": (
                f"Validated {n_seq_records} sequence records ({count_by(sequence_metadata_rows, 'record_status')}); "
                f"consolidated {n_dup_rows} non-empty records into {n_unique_all} unique RBD sequences "
                f"({n_unique_accepted_seq} ACCEPTED) with 0 mixed-anchor or mixed-status clusters."
            ),
        },
        {
            "log_id": "CUR-06",
            "checkpoint": "2.5",
            "stage": "wetlab_measurement_reconciliation_and_governance",
            "script_path": "src/curation/reconcile_measurements.py",
            "input_artifact": f"data/intermediate/extracted_measurements_{PROJECT_DATASET_VERSION}.csv;data/processed/sequence_metadata.csv;data/processed/duplicate_mapping.csv",
            "output_artifact": f"data/processed/wetlab_measurements.csv;data/processed/review_records.csv;data/processed/excluded_records.csv;data/intermediate/reconciled_labels_{PROJECT_DATASET_VERSION}.csv",
            "input_count": str(n_wetlab),
            "output_count": str(n_wetlab),
            "decision_rules": "DEC-04;DEC-05;DEC-06;DEC-07;DEC-10",
            "status": "COMPLETED",
            "details": (
                f"Preserved all {n_wetlab} wet-lab measurements separately; reconciled {n_unique_all} unique RBDs "
                f"strictly without coercing NA/CONFLICT; routed {n_review} items to review_records.csv and "
                f"{n_excluded} items to excluded_records.csv."
            ),
        },
        {
            "log_id": "CUR-07",
            "checkpoint": "2.6",
            "stage": "curated_benchmark_assembly_and_gate2_audit",
            "script_path": "src/curation/build_curated_dataset.py",
            "input_artifact": f"data/intermediate/reconciled_labels_{PROJECT_DATASET_VERSION}.csv;data/processed/sequence_metadata.csv;data/processed/wetlab_measurements.csv",
            "output_artifact": f"data/processed/coronaviridae_rbd_benchmark_{PROJECT_DATASET_VERSION}.csv;data/processed/coronaviridae_rbd_benchmark_{PROJECT_DATASET_VERSION}.fasta;data/processed/curation_log.csv",
            "input_count": str(n_unique_accepted_seq),
            "output_count": str(n_benchmark),
            "decision_rules": "DEC-02;DEC-03;DEC-04;DEC-06;DEC-07;DEC-08;DEC-09;DEC-10;DEC-11",
            "status": "COMPLETED" if all(gate2_checks.values()) else "FAILED",
            "details": (
                f"Assembled {n_benchmark} ACCEPTED unique RBDs with >=1 strict binary label "
                f"(hACE2 binary={n_bin_ace2} [1:{ace2_counts.get('1',0)}, 0:{ace2_counts.get('0',0)}, CONFLICT:{ace2_counts.get('CONFLICT',0)}]; "
                f"hDPP4 binary={n_bin_dpp4} [1:{dpp4_counts.get('1',0)}, 0:{dpp4_counts.get('0',0)}, CONFLICT:{dpp4_counts.get('CONFLICT',0)}, NA:{dpp4_counts.get('NA',0)}]); "
                f"held out {len(held_out_accepted_no_binary)} ACCEPTED RBD with zero strict binary labels "
                f"({', '.join(h['unique_rbd_sequence_id'] + ':' + h['virus_name'] for h in held_out_accepted_no_binary)}); "
                f"all Gate 2 checks passed={all(gate2_checks.values())}."
            ),
        },
    ]

    summary: dict[str, Any] = {
        "dataset_version": PROJECT_DATASET_VERSION,
        "benchmark_unique_rbds": n_benchmark,
        "accepted_sequence_unique_rbds_total": n_unique_accepted_seq,
        "held_out_accepted_no_strict_binary_label": held_out_accepted_no_binary,
        "benchmark_by_genus": genus_counts,
        "benchmark_by_anchor": anchor_counts,
        "benchmark_length_by_anchor": length_by_anchor,
        "benchmark_by_representative_repository": repo_counts,
        "benchmark_by_earliest_publication_year": year_counts,
        "benchmark_binds_hACE2": ace2_counts,
        "benchmark_binds_hDPP4": dpp4_counts,
        "benchmark_strict_binary_counts": {
            "hACE2_binary_total": n_bin_ace2,
            "hACE2_positive": ace2_counts.get("1", 0),
            "hACE2_negative": ace2_counts.get("0", 0),
            "hDPP4_binary_total": n_bin_dpp4,
            "hDPP4_positive": dpp4_counts.get("1", 0),
            "hDPP4_negative": dpp4_counts.get("0", 0),
            "both_receptors_binary": n_bin_both,
        },
        "sars2_variant_count_in_benchmark": sum(
            1 for r in benchmark_rows if r["is_sars2_variant"] == "TRUE"
        ),
        "gate2_checks": gate2_checks,
        "gate2_all_passed": all(gate2_checks.values()),
    }

    return benchmark_rows, fasta_text, curation_log_rows, summary


def _read_csv_with_schema(
    path: Path, required_columns: Sequence[str]
) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"Empty input CSV: {path}")
        missing = validate_columns(reader.fieldnames, required_columns)
        if missing:
            raise ValueError(
                f"Input CSV {path} missing required columns: {', '.join(missing)}"
            )
        return list(reader)


def _write_csv(
    rows: Sequence[Mapping[str, str]],
    columns: Sequence[str],
    output_path: Path,
    allow_overwrite: bool,
) -> None:
    if output_path.exists() and not allow_overwrite:
        raise FileExistsError(
            f"Refusing to overwrite existing file without --allow-overwrite: {output_path}"
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("curation.build_curated_dataset")
    logger.setLevel(logging.INFO)
    for handler in list(logger.handlers):
        handler.close()
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")

    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(formatter)
    logger.addHandler(sh)

    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(log_file, encoding="utf-8")
        fh.setFormatter(formatter)
        logger.addHandler(fh)
    return logger


def _close_file_handlers(logger: logging.Logger) -> None:
    for handler in list(logger.handlers):
        if isinstance(handler, logging.FileHandler):
            handler.close()
            logger.removeHandler(handler)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Build Checkpoint 2.6 final curated benchmark dataset v1.0 CSV, "
            "FASTA, curation_log.csv, and Gate 2 build summary JSON."
        )
    )
    parser.add_argument(
        "--sequence-metadata",
        type=Path,
        default=Path("data/processed/sequence_metadata.csv"),
    )
    parser.add_argument(
        "--duplicate-mapping",
        type=Path,
        default=Path("data/processed/duplicate_mapping.csv"),
    )
    parser.add_argument(
        "--wetlab-measurements",
        type=Path,
        default=Path("data/processed/wetlab_measurements.csv"),
    )
    parser.add_argument(
        "--reconciled-labels",
        type=Path,
        default=Path(f"data/intermediate/reconciled_labels_{PROJECT_DATASET_VERSION}.csv"),
    )
    parser.add_argument(
        "--review-records",
        type=Path,
        default=Path("data/processed/review_records.csv"),
    )
    parser.add_argument(
        "--excluded-records",
        type=Path,
        default=Path("data/processed/excluded_records.csv"),
    )
    parser.add_argument(
        "--source-manifest",
        type=Path,
        default=Path("data/processed/source_manifest.csv"),
    )
    parser.add_argument(
        "--benchmark-csv-out",
        type=Path,
        default=Path(
            f"data/processed/coronaviridae_rbd_benchmark_{PROJECT_DATASET_VERSION}.csv"
        ),
    )
    parser.add_argument(
        "--benchmark-fasta-out",
        type=Path,
        default=Path(
            f"data/processed/coronaviridae_rbd_benchmark_{PROJECT_DATASET_VERSION}.fasta"
        ),
    )
    parser.add_argument(
        "--curation-log-out",
        type=Path,
        default=Path("data/processed/curation_log.csv"),
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path(
            f"data/intermediate/checkpoint2_6_build_summary_{PROJECT_DATASET_VERSION}.json"
        ),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint2_6_build_curated_dataset.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    try:
        seq_rows = _read_csv_with_schema(args.sequence_metadata, SEQUENCE_METADATA_COLUMNS)
        dup_rows = _read_csv_with_schema(args.duplicate_mapping, DUPLICATE_MAPPING_COLUMNS)
        wetlab_rows = _read_csv_with_schema(
            args.wetlab_measurements, WETLAB_MEASUREMENTS_COLUMNS
        )
        reconciled_rows = _read_csv_with_schema(
            args.reconciled_labels, RECONCILED_LABELS_COLUMNS
        )
        review_rows = _read_csv_with_schema(args.review_records, REVIEW_RECORDS_COLUMNS)
        excluded_rows = _read_csv_with_schema(
            args.excluded_records, EXCLUDED_RECORDS_COLUMNS
        )
        manifest_rows = _read_csv_with_schema(
            args.source_manifest, SOURCE_MANIFEST_COLUMNS
        )

        benchmark_rows, fasta_text, curation_log_rows, summary = build_benchmark_tables(
            seq_rows,
            dup_rows,
            wetlab_rows,
            reconciled_rows,
            review_rows,
            excluded_rows,
            manifest_rows,
        )

        output_paths = (
            args.benchmark_csv_out,
            args.benchmark_fasta_out,
            args.curation_log_out,
            args.summary_out,
        )
        if not args.allow_overwrite:
            existing = [p for p in output_paths if p.exists()]
            if existing:
                raise FileExistsError(
                    f"Refusing to overwrite existing file(s) without --allow-overwrite: "
                    f"{', '.join(str(p) for p in existing)}"
                )

        _write_csv(
            benchmark_rows,
            BENCHMARK_DATASET_COLUMNS,
            args.benchmark_csv_out,
            args.allow_overwrite,
        )
        args.benchmark_fasta_out.parent.mkdir(parents=True, exist_ok=True)
        args.benchmark_fasta_out.write_text(fasta_text, encoding="utf-8", newline="\n")
        _write_csv(
            curation_log_rows,
            CURATION_LOG_COLUMNS,
            args.curation_log_out,
            args.allow_overwrite,
        )

        # Record cryptographic SHA-256 digests of all processed Phase 2 artifacts
        artifact_paths = {
            args.benchmark_csv_out.as_posix(): args.benchmark_csv_out,
            args.benchmark_fasta_out.as_posix(): args.benchmark_fasta_out,
            args.curation_log_out.as_posix(): args.curation_log_out,
            args.sequence_metadata.as_posix(): args.sequence_metadata,
            args.duplicate_mapping.as_posix(): args.duplicate_mapping,
            args.wetlab_measurements.as_posix(): args.wetlab_measurements,
            args.review_records.as_posix(): args.review_records,
            args.excluded_records.as_posix(): args.excluded_records,
            args.source_manifest.as_posix(): args.source_manifest,
        }
        summary["processed_artifact_sha256"] = {
            key: compute_sha256(path)
            for key, path in sorted(artifact_paths.items())
            if path.exists()
        }

        args.summary_out.parent.mkdir(parents=True, exist_ok=True)
        args.summary_out.write_text(
            json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
        )

        logger.info(
            "Checkpoint 2.6 curated benchmark build complete (%s).",
            PROJECT_DATASET_VERSION,
        )
        logger.info(
            "Benchmark unique RBDs: %d (from %d ACCEPTED unique sequences; held out %d with 0 strict binary labels)",
            summary["benchmark_unique_rbds"],
            summary["accepted_sequence_unique_rbds_total"],
            len(summary["held_out_accepted_no_strict_binary_label"]),
        )
        logger.info(
            "Benchmark labels -> hACE2: %s | hDPP4: %s | strict binary counts: %s",
            summary["benchmark_binds_hACE2"],
            summary["benchmark_binds_hDPP4"],
            summary["benchmark_strict_binary_counts"],
        )
        logger.info("Gate 2 automated checks all passed: %s", summary["gate2_all_passed"])
        return 0 if summary["gate2_all_passed"] else 1
    finally:
        _close_file_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
