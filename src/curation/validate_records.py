"""Sequence QC, SARS-CoV-2 variant tagging, and duplicate RBD mapping (Checkpoint 2.4).

Implements locked Phase 1 decisions:
  - DEC-04: Only natural_wildtype records are eligible for ACCEPTED status.
  - DEC-08: Clade-specific RBD coordinate & length checks (no universal length).
  - DEC-09: Strict amino-acid alphabet QC (0% invalid / 0 ambiguous X/B/Z/J/O/U /
            0 stop * / 0 gaps in ACCEPTED), SARS-CoV-2 intraspecies variant flag,
            and exact duplicate RBD grouping with deterministic representative
            selection so identical sequences are never split across train/val/test.
  - DEC-10: GISAID-only records (EPI_ISL_*) are enforced as QUARANTINED.

Outputs:
  - data/processed/sequence_metadata.csv (locked SEQUENCE_METADATA_COLUMNS)
  - data/processed/duplicate_mapping.csv (locked DUPLICATE_MAPPING_COLUMNS)
  - data/intermediate/checkpoint2_4_qc_summary_v1.0.json
"""

from __future__ import annotations

import argparse
import collections
import csv
from dataclasses import dataclass
import hashlib
import json
import logging
from pathlib import Path
import re
import sys
from typing import Mapping, Sequence

from .schemas import (
    ALLOWED_GENERA,
    ALLOWED_MAPPING_STATUSES,
    ALLOWED_RECORD_STATUSES,
    APPROVED_SOURCES,
    DISALLOWED_REDISTRIBUTION_REPOS,
    DOI_PATTERN,
    DUPLICATE_MAPPING_COLUMNS,
    PROJECT_DATASET_VERSION,
    REFERENCE_ANCHORS,
    SEQUENCE_METADATA_COLUMNS,
    is_eligible_origin,
    validate_columns,
)
from .validate_coordinates import (
    CLADE_COORDINATE_PROFILES,
    check_sequence_alphabet,
)

# Patterns identifying post-Wuhan-Hu-1 intraspecies SARS-CoV-2 VOC/VOI/lineages (DEC-09)
_SARS2_VARIANT_PATTERNS: tuple[re.Pattern[str], ...] = (
    re.compile(r"\b(?:alpha|beta|gamma|delta|omicron|mu|lambda|kappa|epsilon|iota|eta)\b", re.I),
    re.compile(r"\b(?:B\.1\.\d+(?:\.\d+)*|BA\.\d+(?:\.\d+)*|XBB(?:\.\d+)*|JN\.1|KP\.\d+|P\.1|C\.37)\b"),
)
_SARS2_WUHAN_PATTERNS: tuple[re.Pattern[str], ...] = (
    re.compile(r"(?:wuhan[-_ ]?hu[-_ ]?1|MN908947|NC_045512|YP_009724390|MN996528)", re.I),
)

_STATUS_PRIORITY: dict[str, int] = {
    "ACCEPTED": 0,
    "REVIEW": 1,
    "QUARANTINED": 2,
}
_REPO_PRIORITY: dict[str, int] = {
    "RefSeq": 0,
    "GenBank": 1,
    "GenBase": 2,
    "UniProt": 3,
    "PDB": 4,
    "NGDC_GWH": 5,
    "LITERATURE_CONSENSUS": 6,
    "GISAID": 7,
}
_MAPPING_PRIORITY: dict[str, int] = {
    "EXACT": 0,
    "ALIGNED_VERIFIED": 1,
    "REVIEW": 2,
    "FAILED": 3,
}


@dataclass(frozen=True)
class RecordQCAudit:
    """Outcome of independent DEC-04/08/09/10 QC evaluation on one sequence record."""

    record_id: str
    final_status: str  # ACCEPTED | REVIEW | QUARANTINED
    qc_flags: tuple[str, ...]
    is_sars2_variant: bool
    rbd_sequence_sha256: str
    unique_rbd_sequence_id: str


def compute_sequence_sha256(rbd_sequence: str) -> str:
    """Return 64-character lowercase SHA-256 hex digest of an uppercased RBD sequence."""
    normalized = rbd_sequence.strip().upper()
    if not normalized:
        return ""
    return hashlib.sha256(normalized.encode("ascii")).hexdigest()


def make_unique_rbd_id(rbd_sequence: str) -> str:
    """Derive a deterministic, version-stable unique_rbd_sequence_id from sequence SHA-256."""
    sha = compute_sequence_sha256(rbd_sequence)
    if not sha:
        return ""
    return f"RBD_{sha[:12]}"


def detect_sars2_variant(
    virus_name: str, accession_id: str, existing_flag: str = ""
) -> bool:
    """Identify intraspecies SARS-CoV-2 variants (VOCs/VOIs) per DEC-09.

    The ancestral Wuhan-Hu-1 reference strain itself returns False; derived
    SARS-CoV-2 lineages (e.g., Alpha, Delta, Omicron, B.1.1.529, BA.2, XBB)
    return True. Respects an explicit TRUE flag if already annotated.
    """
    if existing_flag.strip().upper() == "TRUE":
        return True
    combined = f"{virus_name} {accession_id}"
    is_sars2 = bool(re.search(r"sars[-_ ]?cov[-_ ]?2|sars2", combined, re.I))
    if not is_sars2:
        return False
    if any(p.search(combined) for p in _SARS2_WUHAN_PATTERNS):
        if not any(p.search(combined) for p in _SARS2_VARIANT_PATTERNS):
            return False
    return any(p.search(combined) for p in _SARS2_VARIANT_PATTERNS)


def evaluate_record_qc(row: Mapping[str, str]) -> RecordQCAudit:
    """Independently validate a sequence metadata row against DEC-04/08/09/10.

    Never mutates raw sequences, never coerces invalid/missing coordinates to
    ACCEPTED, and preserves stricter prior governance statuses.
    """
    record_id = str(row.get("record_id", "")).strip()
    source_id = str(row.get("source_id", "")).strip()
    virus_name = str(row.get("virus_name", "")).strip()
    accession_id = str(row.get("accession_id", "")).strip()
    accession_repo = str(row.get("accession_repository", "")).strip()
    genus = str(row.get("taxonomy_genus", "")).strip()
    origin_type = str(row.get("sequence_origin_type", "")).strip()
    anchor_id = str(row.get("reference_anchor_id", "")).strip()
    numbering = str(row.get("numbering_convention", "")).strip()
    mapping_status = str(row.get("mapping_status", "")).strip()
    rbd_seq = str(row.get("rbd_sequence", "")).strip().upper()
    rbd_len_raw = str(row.get("rbd_length", "")).strip()
    rbd_start_raw = str(row.get("rbd_start", "")).strip()
    rbd_end_raw = str(row.get("rbd_end", "")).strip()
    source_doi = str(row.get("source_doi", "")).strip()
    prior_status = str(row.get("record_status", "")).strip()
    prior_reason = str(row.get("status_reason", "")).strip()

    quarantine_flags: list[str] = []
    review_flags: list[str] = []

    # 1. DEC-04 origin eligibility
    if not is_eligible_origin(origin_type):
        quarantine_flags.append(f"DEC-04_ineligible_origin({origin_type})")

    # 2. DEC-10 GISAID governance guard
    if (
        accession_repo.upper() in DISALLOWED_REDISTRIBUTION_REPOS
        or accession_id.upper().startswith("EPI_ISL_")
    ):
        quarantine_flags.append("DEC-10_gisaid_restricted_sequence_do_not_redistribute")

    # 3. Provenance & traceability (Gate 2 #2)
    if source_id not in APPROVED_SOURCES:
        review_flags.append(f"unregistered_source_id({source_id})")
    if not accession_id or accession_id.upper() == "UNKNOWN":
        review_flags.append("missing_accession_id")
    if source_id.startswith("SRC-W") and not DOI_PATTERN.match(source_doi):
        review_flags.append(f"invalid_source_doi({source_doi})")
    if genus not in ALLOWED_GENERA:
        review_flags.append(f"invalid_taxonomy_genus({genus})")

    # 4. DEC-08 reference anchor & coordinate integrity (Gate 2 #3)
    if anchor_id not in REFERENCE_ANCHORS:
        quarantine_flags.append(f"unknown_reference_anchor({anchor_id})")
    if mapping_status not in ALLOWED_MAPPING_STATUSES:
        quarantine_flags.append(f"invalid_mapping_status({mapping_status})")
    elif mapping_status == "FAILED":
        quarantine_flags.append("coordinate_mapping_failed")
    elif mapping_status == "REVIEW":
        review_flags.append("coordinate_mapping_requires_review")

    # 5. DEC-09 sequence alphabet & clade-specific length QC
    if not rbd_seq:
        review_flags.append("empty_rbd_sequence")
    else:
        clean_alpha, alpha_issues = check_sequence_alphabet(rbd_seq)
        if not clean_alpha:
            if any("invalid_chars" in i or "stop_codon" in i for i in alpha_issues):
                quarantine_flags.extend(alpha_issues)
            else:
                review_flags.extend(alpha_issues)

        if rbd_len_raw.isdigit():
            if int(rbd_len_raw) != len(rbd_seq):
                review_flags.append(
                    f"rbd_length_mismatch(reported={rbd_len_raw},actual={len(rbd_seq)})"
                )
        else:
            review_flags.append(f"invalid_rbd_length({rbd_len_raw})")

        if not (rbd_start_raw.isdigit() and rbd_end_raw.isdigit()):
            review_flags.append("missing_or_non_integer_rbd_coordinates")
        elif int(rbd_start_raw) > int(rbd_end_raw):
            quarantine_flags.append(
                f"inverted_rbd_coordinates({rbd_start_raw}>{rbd_end_raw})"
            )

        if not numbering:
            review_flags.append("missing_numbering_convention")

        if anchor_id in CLADE_COORDINATE_PROFILES:
            prof = CLADE_COORDINATE_PROFILES[anchor_id]
            if not (prof.min_rbd_length <= len(rbd_seq) <= prof.max_rbd_length):
                review_flags.append(
                    f"rbd_length_outside_clade_envelope({len(rbd_seq)} not in "
                    f"{prof.min_rbd_length}..{prof.max_rbd_length})"
                )

    # Preserve stricter prior governance decisions without downgrading them
    if prior_status == "QUARANTINED" and not quarantine_flags:
        quarantine_flags.append(prior_reason or "prior_quarantine_preserved")
    elif prior_status == "REVIEW" and not (quarantine_flags or review_flags):
        review_flags.append(prior_reason or "prior_review_preserved")

    if quarantine_flags:
        final_status = "QUARANTINED"
    elif review_flags:
        final_status = "REVIEW"
    else:
        final_status = "ACCEPTED"

    if final_status not in ALLOWED_RECORD_STATUSES:
        raise RuntimeError(f"Unexpected record_status: {final_status}")

    all_flags: list[str] = []
    for item in quarantine_flags + review_flags:
        if item and item not in all_flags:
            all_flags.append(item)

    is_sars2_var = detect_sars2_variant(
        virus_name, accession_id, str(row.get("is_sars2_variant", ""))
    )
    sha = compute_sequence_sha256(rbd_seq)
    uid = make_unique_rbd_id(rbd_seq)

    return RecordQCAudit(
        record_id=record_id,
        final_status=final_status,
        qc_flags=tuple(all_flags),
        is_sars2_variant=is_sars2_var,
        rbd_sequence_sha256=sha,
        unique_rbd_sequence_id=uid,
    )


def _representative_sort_key(row: Mapping[str, str]) -> tuple[int, int, int, int, str]:
    """Deterministic representative ranking inside a unique_rbd_sequence_id cluster."""
    status_rank = _STATUS_PRIORITY.get(row.get("record_status", ""), 9)
    repo_rank = _REPO_PRIORITY.get(row.get("accession_repository", ""), 8)
    map_rank = _MAPPING_PRIORITY.get(row.get("mapping_status", ""), 9)
    pub_raw = str(row.get("publication_year", "")).strip()
    pub_rank = int(pub_raw) if pub_raw.isdigit() else 9999
    return (status_rank, repo_rank, map_rank, pub_rank, str(row.get("record_id", "")))


def _merge_status_reason(prior_reason: str, qc_flags: Sequence[str]) -> str:
    parts: list[str] = []
    for chunk in prior_reason.split(";"):
        c = chunk.strip()
        if c and c not in parts:
            parts.append(c)
    for flag in qc_flags:
        f = flag.strip()
        if f and f not in parts and not any(f in existing for existing in parts):
            parts.append(f)
    return "; ".join(parts)


def validate_and_deduplicate_records(
    input_rows: Sequence[Mapping[str, str]],
) -> tuple[list[dict[str, str]], list[dict[str, str]], dict[str, object]]:
    """Run Checkpoint 2.4 sequence QC and build duplicate_mapping.csv.

    Returns:
      (sequence_metadata_rows, duplicate_mapping_rows, qc_summary_dict)
    """
    seen_record_ids: set[str] = set()
    processed_rows: list[dict[str, str]] = []
    audits_by_id: dict[str, RecordQCAudit] = {}

    for raw in input_rows:
        row = {col: str(raw.get(col, "")).strip() for col in SEQUENCE_METADATA_COLUMNS}
        rec_id = row["record_id"]
        if not rec_id:
            raise ValueError("Encountered sequence record with empty record_id.")
        if rec_id in seen_record_ids:
            raise ValueError(f"Duplicate record_id in sequence table: {rec_id}")
        seen_record_ids.add(rec_id)

        audit = evaluate_record_qc(row)
        audits_by_id[rec_id] = audit

        row["unique_rbd_sequence_id"] = audit.unique_rbd_sequence_id
        row["is_sars2_variant"] = "TRUE" if audit.is_sars2_variant else "FALSE"
        row["record_status"] = audit.final_status
        if row["rbd_sequence"]:
            row["rbd_sequence"] = row["rbd_sequence"].upper()
            row["rbd_length"] = str(len(row["rbd_sequence"]))
        else:
            row["rbd_length"] = "0"

        if audit.final_status == "ACCEPTED":
            if not row["status_reason"]:
                row["status_reason"] = "qc_passed"
        else:
            row["status_reason"] = _merge_status_reason(
                row["status_reason"], audit.qc_flags
            )
        processed_rows.append(row)

    # Group non-empty sequences by unique_rbd_sequence_id (exact RBD identity)
    groups: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
    empty_sequence_records: list[str] = []
    for row in processed_rows:
        uid = row["unique_rbd_sequence_id"]
        if not uid:
            empty_sequence_records.append(row["record_id"])
            continue
        groups[uid].append(row)

    # Check cross-cluster integrity (no single unique RBD should silently mix anchors)
    mixed_anchor_clusters: list[dict[str, object]] = []
    mixed_status_clusters: list[dict[str, object]] = []
    duplicate_rows: list[dict[str, str]] = []

    for uid in sorted(groups.keys()):
        members = groups[uid]
        anchors = sorted({m["reference_anchor_id"] for m in members})
        statuses = sorted({m["record_status"] for m in members})
        if len(anchors) > 1:
            mixed_anchor_clusters.append(
                {"unique_rbd_sequence_id": uid, "anchors": anchors, "n_records": len(members)}
            )
        if len(statuses) > 1:
            mixed_status_clusters.append(
                {"unique_rbd_sequence_id": uid, "statuses": statuses, "n_records": len(members)}
            )

        ranked = sorted(members, key=_representative_sort_key)
        rep_id = ranked[0]["record_id"]
        seq_sha = audits_by_id[rep_id].rbd_sequence_sha256

        for member in ranked:
            duplicate_rows.append(
                {
                    "unique_rbd_sequence_id": uid,
                    "rbd_sequence_sha256": seq_sha,
                    "record_id": member["record_id"],
                    "source_id": member["source_id"],
                    "accession_id": member["accession_id"],
                    "virus_name": member["virus_name"],
                    "is_representative": "TRUE" if member["record_id"] == rep_id else "FALSE",
                }
            )

    # Substring cross-audit: report REVIEW partial fragments contained inside ACCEPTED canonical RBDs
    accepted_uid_to_seq: dict[str, tuple[str, str]] = {}
    review_uid_to_seq: dict[str, tuple[str, str]] = {}
    for uid, members in groups.items():
        rep = sorted(members, key=_representative_sort_key)[0]
        if rep["record_status"] == "ACCEPTED":
            accepted_uid_to_seq[uid] = (rep["rbd_sequence"], rep["virus_name"])
        elif rep["record_status"] == "REVIEW":
            review_uid_to_seq[uid] = (rep["rbd_sequence"], rep["virus_name"])

    substring_overlaps: list[dict[str, str]] = []
    for r_uid, (r_seq, r_name) in sorted(review_uid_to_seq.items()):
        for a_uid, (a_seq, a_name) in sorted(accepted_uid_to_seq.items()):
            if r_seq and r_seq in a_seq and r_seq != a_seq:
                substring_overlaps.append(
                    {
                        "review_uid": r_uid,
                        "review_virus": r_name,
                        "review_len": str(len(r_seq)),
                        "accepted_uid": a_uid,
                        "accepted_virus": a_name,
                        "accepted_len": str(len(a_seq)),
                    }
                )

    def count_by(rows: Sequence[Mapping[str, str]], key: str) -> dict[str, int]:
        counts: dict[str, int] = {}
        for r in rows:
            val = str(r.get(key, "")).strip()
            counts[val] = counts.get(val, 0) + 1
        return dict(sorted(counts.items()))

    multi_clusters = [uid for uid, mems in groups.items() if len(mems) > 1]
    accepted_uids = sorted(
        uid
        for uid, mems in groups.items()
        if any(m["record_status"] == "ACCEPTED" for m in mems)
    )
    review_uids = sorted(
        uid
        for uid, mems in groups.items()
        if all(m["record_status"] == "REVIEW" for m in mems)
    )
    quarantined_uids = sorted(
        uid
        for uid, mems in groups.items()
        if all(m["record_status"] == "QUARANTINED" for m in mems)
    )

    accepted_by_anchor: dict[str, dict[str, object]] = {}
    for anchor_id in sorted(REFERENCE_ANCHORS.keys()):
        anchor_uids = [
            uid
            for uid in accepted_uids
            if groups[uid][0]["reference_anchor_id"] == anchor_id
        ]
        lens = [len(groups[uid][0]["rbd_sequence"]) for uid in anchor_uids]
        accepted_by_anchor[anchor_id] = {
            "unique_accepted_rbds": len(anchor_uids),
            "total_accepted_records": sum(
                1 for r in processed_rows if r["record_status"] == "ACCEPTED" and r["reference_anchor_id"] == anchor_id
            ),
            "min_rbd_length": min(lens) if lens else 0,
            "max_rbd_length": max(lens) if lens else 0,
        }

    summary: dict[str, object] = {
        "dataset_version": PROJECT_DATASET_VERSION,
        "total_sequence_records": len(processed_rows),
        "records_by_status": count_by(processed_rows, "record_status"),
        "records_by_mapping_status": count_by(processed_rows, "mapping_status"),
        "records_by_repository": count_by(processed_rows, "accession_repository"),
        "sars2_variant_records": sum(1 for r in processed_rows if r["is_sars2_variant"] == "TRUE"),
        "non_empty_sequence_records_in_duplicate_mapping": len(duplicate_rows),
        "empty_sequence_review_records": len(empty_sequence_records),
        "empty_sequence_record_ids": empty_sequence_records,
        "unique_nonempty_rbd_sequences_total": len(groups),
        "unique_accepted_rbd_sequences": len(accepted_uids),
        "unique_review_rbd_sequences": len(review_uids),
        "unique_quarantined_rbd_sequences": len(quarantined_uids),
        "duplicate_clusters_size_ge_2": len(multi_clusters),
        "largest_duplicate_cluster_size": max((len(v) for v in groups.values()), default=0),
        "mixed_anchor_clusters": mixed_anchor_clusters,
        "mixed_status_clusters": mixed_status_clusters,
        "review_fragment_substrings_of_accepted_rbds": substring_overlaps,
        "accepted_distribution_by_anchor": accepted_by_anchor,
    }

    return processed_rows, duplicate_rows, summary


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
    logger = logging.getLogger("curation.validate_records")
    logger.setLevel(logging.INFO)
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


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run Checkpoint 2.4 sequence QC and build sequence_metadata.csv & duplicate_mapping.csv."
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=Path(f"data/intermediate/validated_coordinates_{PROJECT_DATASET_VERSION}.csv"),
    )
    parser.add_argument(
        "--metadata-out",
        type=Path,
        default=Path("data/processed/sequence_metadata.csv"),
    )
    parser.add_argument(
        "--duplicates-out",
        type=Path,
        default=Path("data/processed/duplicate_mapping.csv"),
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path(f"data/intermediate/checkpoint2_4_qc_summary_{PROJECT_DATASET_VERSION}.json"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint2_4_validate_records.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    with args.input.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"Empty input CSV: {args.input}")
        missing = validate_columns(reader.fieldnames, SEQUENCE_METADATA_COLUMNS)
        if missing:
            raise ValueError(
                f"Input CSV missing locked SEQUENCE_METADATA_COLUMNS: {', '.join(missing)}"
            )
        input_rows = list(reader)

    seq_rows, dup_rows, summary = validate_and_deduplicate_records(input_rows)

    _write_csv(seq_rows, SEQUENCE_METADATA_COLUMNS, args.metadata_out, args.allow_overwrite)
    _write_csv(dup_rows, DUPLICATE_MAPPING_COLUMNS, args.duplicates_out, args.allow_overwrite)
    if args.summary_out.exists() and not args.allow_overwrite:
        raise FileExistsError(
            f"Refusing to overwrite existing file without --allow-overwrite: {args.summary_out}"
        )
    args.summary_out.parent.mkdir(parents=True, exist_ok=True)
    args.summary_out.write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    logger.info("Checkpoint 2.4 sequence QC & duplicate mapping complete (%s).", PROJECT_DATASET_VERSION)
    logger.info(
        "Records: %d | Status: %s | Mapped to duplicate_mapping: %d | Empty-seq REVIEW: %d",
        summary["total_sequence_records"],
        summary["records_by_status"],
        summary["non_empty_sequence_records_in_duplicate_mapping"],
        summary["empty_sequence_review_records"],
    )
    logger.info(
        "Unique RBDs -> total: %d (ACCEPTED: %d, REVIEW: %d, QUARANTINED: %d) | Duplicate clusters (n>=2): %d",
        summary["unique_nonempty_rbd_sequences_total"],
        summary["unique_accepted_rbd_sequences"],
        summary["unique_review_rbd_sequences"],
        summary["unique_quarantined_rbd_sequences"],
        summary["duplicate_clusters_size_ge_2"],
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
