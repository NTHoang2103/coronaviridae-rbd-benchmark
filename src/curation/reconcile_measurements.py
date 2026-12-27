"""Wet-lab measurement reconciliation and strict DEC-07 label semantics (Checkpoint 2.5).

Implements locked Phase 1 decisions:
  - DEC-04: Non-natural records remain excluded (carried forward from Stage 1).
  - DEC-05: Excluded sources (e.g. SRC-W16) remain logged in excluded_records.csv.
  - DEC-06: Preserves every wet-lab measurement separately by assay_category,
            assay_method, construct_type, experimental_conditions, quantitative
            value, and unit in data/processed/wetlab_measurements.csv; never
            averages or merges heterogeneous assays.
  - DEC-07: Strict {1, 0, NA, CONFLICT} consensus per (unique_rbd_sequence_id,
            target_receptor) using Homo sapiens hACE2 (Q9BYF1) and hDPP4 (P27487)
            only. Never coerces NA to 0, never coerces CONFLICT/WEAK/AMBIGUOUS
            to 0/1; routes all conflicts (with structured root-cause tags) and
            sequence-level REVIEW items to data/processed/review_records.csv;
            computes stratified biochemical_only vs functional_entry_only labels.
  - DEC-10: QUARANTINED records (including GISAID EPI_ISL_*) are logged in
            data/processed/excluded_records.csv and kept out of ACCEPTED labels.

Outputs:
  - data/processed/wetlab_measurements.csv (locked WETLAB_MEASUREMENTS_COLUMNS)
  - data/processed/review_records.csv (locked REVIEW_RECORDS_COLUMNS)
  - data/processed/excluded_records.csv (locked EXCLUDED_RECORDS_COLUMNS)
  - data/intermediate/reconciled_labels_v1.0.csv
  - data/intermediate/checkpoint2_5_reconciliation_summary_v1.0.json
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import logging
from pathlib import Path
import re
import sys
from typing import Any, Mapping, Sequence

from .schemas import (
    ALLOWED_ASSAY_CATEGORIES,
    ALLOWED_ASSAY_METHODS,
    ALLOWED_CONSTRUCT_TYPES,
    ALLOWED_CONSENSUS_LABELS,
    ALLOWED_REPORTED_CALLS,
    ALLOWED_TARGET_RECEPTORS,
    APPROVED_SOURCES,
    DOI_PATTERN,
    DUPLICATE_MAPPING_COLUMNS,
    EXCLUDED_RECORDS_COLUMNS,
    PROJECT_DATASET_VERSION,
    REQUIRED_HUMAN_SPECIES,
    REVIEW_RECORDS_COLUMNS,
    SEQUENCE_METADATA_COLUMNS,
    TARGET_RECEPTOR_UNIPROT,
    WETLAB_MEASUREMENTS_COLUMNS,
    reconcile_receptor_calls,
    validate_columns,
)

RECONCILED_LABELS_COLUMNS: tuple[str, ...] = (
    "unique_rbd_sequence_id",
    "representative_record_id",
    "virus_name",
    "representative_accession_id",
    "taxonomy_genus",
    "subgenus_or_clade",
    "is_sars2_variant",
    "reference_anchor_id",
    "numbering_convention",
    "rbd_length",
    "sequence_record_status",
    "n_sequence_records",
    "contributing_source_ids",
    "earliest_publication_year",
    "binds_hACE2",
    "binds_hACE2_reason",
    "binds_hACE2_conflict_cause",
    "binds_hACE2_assay_categories",
    "binds_hACE2_n_measurements",
    "binds_hACE2_n_total_rows",
    "binds_hACE2_biochemical_only",
    "binds_hACE2_biochemical_n",
    "binds_hACE2_functional_only",
    "binds_hACE2_functional_n",
    "binds_hACE2_untreated_diagnostic",
    "binds_hDPP4",
    "binds_hDPP4_reason",
    "binds_hDPP4_conflict_cause",
    "binds_hDPP4_assay_categories",
    "binds_hDPP4_n_measurements",
    "binds_hDPP4_n_total_rows",
    "binds_hDPP4_biochemical_only",
    "binds_hDPP4_biochemical_n",
    "binds_hDPP4_functional_only",
    "binds_hDPP4_functional_n",
    "binds_hDPP4_untreated_diagnostic",
    "has_strict_binary_hACE2",
    "has_strict_binary_hDPP4",
    "has_any_strict_binary_label",
)

_NO_TRYPSIN_PATTERN = re.compile(r"\b(?:no|without)\s+trypsin\b", re.IGNORECASE)
_TRYPSIN_PATTERN = re.compile(r"trypsin", re.IGNORECASE)


def is_trypsin_treated_condition(experimental_conditions: str) -> bool:
    """Return True iff experimental_conditions explicitly specifies exogenous trypsin."""
    text = str(experimental_conditions or "").strip()
    if not text:
        return False
    if _NO_TRYPSIN_PATTERN.search(text):
        return False
    return bool(_TRYPSIN_PATTERN.search(text))


def _infer_quarantine_rule_id(status_reason: str) -> str:
    """Extract the governing DEC-* rule identifier from a QUARANTINED status_reason."""
    for rule in ("DEC-10", "DEC-04", "DEC-08", "DEC-09", "DEC-05", "DEC-07"):
        if rule in status_reason:
            return rule
    return "QC_QUARANTINE"


def classify_conflict_cause(
    measurements: Sequence[Mapping[str, Any]],
    target_receptor: str,
) -> tuple[str, str]:
    """Classify the mechanistic/experimental root cause of a DEC-07 CONFLICT.

    Never modifies or overrides the strict consensus label; provides a structured
    diagnostic category for human adjudication (review_records.csv) and Phase 6
    sensitivity analysis.

    Returns:
        (conflict_cause, non_trypsin_diagnostic_label)
    """
    overall_label, _, _, _ = reconcile_receptor_calls(measurements, target_receptor)

    valid_rows = [
        row
        for row in measurements
        if str(row.get("target_receptor", "")).strip() == target_receptor
        and str(row.get("target_receptor_species", "")).strip() == REQUIRED_HUMAN_SPECIES
        and str(row.get("reported_call", "")).strip() != "NA"
    ]

    non_trypsin_rows = [
        row
        for row in valid_rows
        if not is_trypsin_treated_condition(str(row.get("experimental_conditions", "")))
    ]
    trypsin_rows = [
        row
        for row in valid_rows
        if is_trypsin_treated_condition(str(row.get("experimental_conditions", "")))
    ]

    non_tryp_label, _, _, _ = reconcile_receptor_calls(non_trypsin_rows, target_receptor)

    if overall_label != "CONFLICT":
        return ("", non_tryp_label)

    # Case 1: Excluding +trypsin rows resolves the conflict to a clean binary 0 or 1
    if trypsin_rows and non_tryp_label in {"0", "1"}:
        return ("trypsin_dependent_discrepancy", non_tryp_label)

    # Case 2: All measurements were trypsin-treated (no untreated human measurements)
    if not non_trypsin_rows:
        return ("trypsin_only_ambiguous_or_disagreement", "NA")

    # Case 3: Cross-assay category disagreement (biochemical_binding vs functional_entry)
    bio_nt = [
        r for r in non_trypsin_rows if str(r.get("assay_category", "")).strip() == "biochemical_binding"
    ]
    func_nt = [
        r for r in non_trypsin_rows if str(r.get("assay_category", "")).strip() == "functional_entry"
    ]
    bio_nt_lbl, _, _, _ = reconcile_receptor_calls(bio_nt, target_receptor)
    func_nt_lbl, _, _, _ = reconcile_receptor_calls(func_nt, target_receptor)
    if bio_nt_lbl in {"0", "1"} and func_nt_lbl in {"0", "1"} and bio_nt_lbl != func_nt_lbl:
        return ("cross_assay_category_disagreement", non_tryp_label)

    non_tryp_calls = {str(r.get("reported_call", "")).strip() for r in non_trypsin_rows}

    # Case 4: No binary 1-vs-0 opposition in untreated rows, only WEAK/AMBIGUOUS call(s)
    if not ("1" in non_tryp_calls and "0" in non_tryp_calls) and (
        "WEAK" in non_tryp_calls or "AMBIGUOUS" in non_tryp_calls
    ):
        return ("weak_or_ambiguous_call_without_trypsin", non_tryp_label)

    # Case 5: Direct 1-vs-0 opposition in untreated rows
    if "1" in non_tryp_calls and "0" in non_tryp_calls:
        nt_categories = {str(r.get("assay_category", "")).strip() for r in non_trypsin_rows}
        if len(nt_categories) > 1:
            return ("cross_assay_category_disagreement", non_tryp_label)
        return ("within_category_condition_disagreement", non_tryp_label)

    return ("unresolved_conflict_other", non_tryp_label)


def _validate_and_link_measurements(
    measurement_rows: Sequence[Mapping[str, str]],
    meta_by_record_id: Mapping[str, Mapping[str, str]],
) -> list[dict[str, str]]:
    """Validate every raw measurement row and populate unique_rbd_sequence_id."""
    seen_meas_ids: set[str] = set()
    linked_rows: list[dict[str, str]] = []

    for idx, raw in enumerate(measurement_rows, start=2):
        row = {col: str(raw.get(col, "")).strip() for col in WETLAB_MEASUREMENTS_COLUMNS}
        meas_id = row["measurement_id"]
        rec_id = row["record_id"]

        if not meas_id:
            raise ValueError(f"Measurement row {idx} has empty measurement_id.")
        if meas_id in seen_meas_ids:
            raise ValueError(f"Duplicate measurement_id detected: {meas_id}")
        seen_meas_ids.add(meas_id)

        if rec_id not in meta_by_record_id:
            raise ValueError(
                f"Measurement {meas_id} references unknown record_id {rec_id!r}."
            )
        parent = meta_by_record_id[rec_id]

        if row["source_id"] not in APPROVED_SOURCES:
            raise ValueError(
                f"Measurement {meas_id} has unregistered source_id {row['source_id']!r}."
            )
        if row["source_id"] != parent["source_id"]:
            raise ValueError(
                f"Measurement {meas_id} source_id {row['source_id']!r} != parent {parent['source_id']!r}."
            )
        if not DOI_PATTERN.match(row["source_doi"]):
            raise ValueError(
                f"Measurement {meas_id} has invalid source_doi {row['source_doi']!r}."
            )
        if row["source_doi"] != parent["source_doi"]:
            raise ValueError(
                f"Measurement {meas_id} source_doi {row['source_doi']!r} != parent {parent['source_doi']!r}."
            )

        receptor = row["target_receptor"]
        if receptor not in ALLOWED_TARGET_RECEPTORS:
            raise ValueError(
                f"Measurement {meas_id} has invalid target_receptor {receptor!r}."
            )
        if row["target_receptor_species"] != REQUIRED_HUMAN_SPECIES:
            raise ValueError(
                f"Measurement {meas_id} has non-human target_receptor_species "
                f"{row['target_receptor_species']!r} (DEC-03/DEC-07)."
            )
        expected_uniprot = TARGET_RECEPTOR_UNIPROT[receptor]
        if row["target_receptor_uniprot"] != expected_uniprot:
            raise ValueError(
                f"Measurement {meas_id} target_receptor_uniprot {row['target_receptor_uniprot']!r} "
                f"!= expected {expected_uniprot!r} for {receptor}."
            )

        if row["assay_category"] not in ALLOWED_ASSAY_CATEGORIES:
            raise ValueError(
                f"Measurement {meas_id} has invalid assay_category {row['assay_category']!r}."
            )
        if row["assay_method"] not in ALLOWED_ASSAY_METHODS:
            raise ValueError(
                f"Measurement {meas_id} has invalid assay_method {row['assay_method']!r}."
            )
        if row["construct_type"] not in ALLOWED_CONSTRUCT_TYPES:
            raise ValueError(
                f"Measurement {meas_id} has invalid construct_type {row['construct_type']!r}."
            )
        if row["reported_call"] not in ALLOWED_REPORTED_CALLS:
            raise ValueError(
                f"Measurement {meas_id} has invalid reported_call {row['reported_call']!r}."
            )

        # Link canonical unique_rbd_sequence_id from Checkpoint 2.4 sequence_metadata.csv
        # Remains "" for empty-sequence REVIEW records (never fabricated).
        row["unique_rbd_sequence_id"] = parent["unique_rbd_sequence_id"]
        linked_rows.append(row)

    return linked_rows


def _format_conflict_evidence(
    measurements: Sequence[Mapping[str, str]],
    target_receptor: str,
) -> tuple[str, str, str]:
    """Return (evidence_summary, semicolon_source_ids, semicolon_source_dois)."""
    rel = [
        m
        for m in measurements
        if m["target_receptor"] == target_receptor
        and m["target_receptor_species"] == REQUIRED_HUMAN_SPECIES
    ]
    sources = sorted({m["source_id"] for m in rel})
    dois = sorted({m["source_doi"] for m in rel})
    parts: list[str] = []
    for m in sorted(rel, key=lambda x: x["measurement_id"]):
        cond_tag = (
            "+trypsin"
            if is_trypsin_treated_condition(m["experimental_conditions"])
            else "untreated"
        )
        parts.append(
            f"{m['measurement_id']}:{m['source_id']}:{m['assay_method']}:{cond_tag}={m['reported_call']}({m['quantitative_value']})"
        )
    return (", ".join(parts), ";".join(sources), ";".join(dois))


def reconcile_all_measurements(
    sequence_metadata_rows: Sequence[Mapping[str, str]],
    duplicate_mapping_rows: Sequence[Mapping[str, str]],
    extracted_measurement_rows: Sequence[Mapping[str, str]],
    stage1_excluded_rows: Sequence[Mapping[str, str]],
) -> tuple[
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    dict[str, Any],
]:
    """Execute Checkpoint 2.5 measurement reconciliation and governance routing.

    Returns:
        (
            wetlab_measurements_rows,
            reconciled_labels_rows,
            review_records_rows,
            excluded_records_rows,
            summary_dict,
        )
    """
    meta_by_rec: dict[str, dict[str, str]] = {}
    for raw in sequence_metadata_rows:
        row = {col: str(raw.get(col, "")).strip() for col in SEQUENCE_METADATA_COLUMNS}
        rec_id = row["record_id"]
        if not rec_id or rec_id in meta_by_rec:
            raise ValueError(f"Invalid or duplicate record_id in sequence_metadata: {rec_id!r}")
        meta_by_rec[rec_id] = row

    # Validate duplicate_mapping bijection with non-empty sequence_metadata
    members_by_uid: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
    rep_by_uid: dict[str, dict[str, str]] = {}
    mapped_rec_ids: set[str] = set()

    for raw in duplicate_mapping_rows:
        drow = {col: str(raw.get(col, "")).strip() for col in DUPLICATE_MAPPING_COLUMNS}
        uid = drow["unique_rbd_sequence_id"]
        rec_id = drow["record_id"]
        if rec_id not in meta_by_rec:
            raise ValueError(f"duplicate_mapping references unknown record_id {rec_id!r}")
        if meta_by_rec[rec_id]["unique_rbd_sequence_id"] != uid:
            raise ValueError(
                f"unique_rbd_sequence_id mismatch between duplicate_mapping and sequence_metadata for {rec_id}"
            )
        mapped_rec_ids.add(rec_id)
        members_by_uid[uid].append(meta_by_rec[rec_id])
        if drow["is_representative"].upper() == "TRUE":
            if uid in rep_by_uid:
                raise ValueError(f"Multiple representatives declared for {uid}")
            rep_by_uid[uid] = meta_by_rec[rec_id]

    for uid in members_by_uid:
        if uid not in rep_by_uid:
            raise ValueError(f"No representative found in duplicate_mapping for {uid}")

    nonempty_meta_ids = {
        rec_id for rec_id, r in meta_by_rec.items() if r["unique_rbd_sequence_id"]
    }
    if mapped_rec_ids != nonempty_meta_ids:
        raise ValueError(
            "duplicate_mapping record_ids do not match non-empty sequence_metadata record_ids."
        )

    # 1. Link & validate all wet-lab measurements without dropping or altering any measurement
    linked_measurements = _validate_and_link_measurements(
        extracted_measurement_rows, meta_by_rec
    )

    meas_by_uid: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
    unlinked_measurements: list[dict[str, str]] = []
    for m in linked_measurements:
        uid = m["unique_rbd_sequence_id"]
        if uid:
            meas_by_uid[uid].append(m)
        else:
            unlinked_measurements.append(m)

    # 2. Reconcile labels per unique_rbd_sequence_id (strict consensus + stratified)
    reconciled_rows: list[dict[str, str]] = []
    review_rows: list[dict[str, str]] = []

    # 2a. Route all sequence-level REVIEW records to review_records.csv
    for rec_id in sorted(meta_by_rec.keys()):
        srow = meta_by_rec[rec_id]
        if srow["record_status"] == "REVIEW":
            category = (
                "sequence_missing_sequence"
                if not srow["rbd_sequence"]
                else "sequence_coordinate_or_qc_review"
            )
            review_rows.append(
                {
                    "record_id": srow["record_id"],
                    "unique_rbd_sequence_id": srow["unique_rbd_sequence_id"],
                    "source_id": srow["source_id"],
                    "virus_name": srow["virus_name"],
                    "review_category": category,
                    "review_reason": srow["status_reason"] or "sequence_qc_review",
                    "source_doi": srow["source_doi"],
                }
            )

    # 2b. Reconcile every unique RBD cluster
    for uid in sorted(rep_by_uid.keys()):
        rep = rep_by_uid[uid]
        members = members_by_uid[uid]
        cluster_meas = meas_by_uid.get(uid, [])
        seq_status = rep["record_status"]

        source_ids = sorted({m["source_id"] for m in members})
        pub_years = [
            int(m["publication_year"])
            for m in members
            if m["publication_year"].isdigit()
        ]
        earliest_pub_year = str(min(pub_years)) if pub_years else "UNKNOWN"
        is_sars2_var = (
            "TRUE"
            if any(m["is_sars2_variant"].upper() == "TRUE" for m in members)
            else "FALSE"
        )
        member_aliases = sorted(
            {m["virus_name"] for m in members if m["virus_name"] != rep["virus_name"]}
        )

        bio_meas = [
            m for m in cluster_meas if m["assay_category"] == "biochemical_binding"
        ]
        func_meas = [
            m for m in cluster_meas if m["assay_category"] == "functional_entry"
        ]

        rec_out: dict[str, str] = {
            "unique_rbd_sequence_id": uid,
            "representative_record_id": rep["record_id"],
            "virus_name": rep["virus_name"],
            "representative_accession_id": rep["accession_id"],
            "taxonomy_genus": rep["taxonomy_genus"],
            "subgenus_or_clade": rep["subgenus_or_clade"],
            "is_sars2_variant": is_sars2_var,
            "reference_anchor_id": rep["reference_anchor_id"],
            "numbering_convention": rep["numbering_convention"],
            "rbd_length": rep["rbd_length"],
            "sequence_record_status": seq_status,
            "n_sequence_records": str(len(members)),
            "contributing_source_ids": ";".join(source_ids),
            "earliest_publication_year": earliest_pub_year,
        }

        for receptor in ("hACE2", "hDPP4"):
            lbl, rsn, cats, n_valid = reconcile_receptor_calls(cluster_meas, receptor)
            if lbl not in ALLOWED_CONSENSUS_LABELS:
                raise RuntimeError(f"Unexpected consensus label {lbl!r} for {uid} {receptor}")
            total_rows_rec = sum(
                1
                for m in cluster_meas
                if m["target_receptor"] == receptor
                and m["target_receptor_species"] == REQUIRED_HUMAN_SPECIES
            )
            bio_lbl, _, _, bio_n = reconcile_receptor_calls(bio_meas, receptor)
            func_lbl, _, _, func_n = reconcile_receptor_calls(func_meas, receptor)
            conflict_cause, non_tryp_diag = classify_conflict_cause(cluster_meas, receptor)

            prefix = f"binds_{receptor}"
            rec_out[prefix] = lbl
            rec_out[f"{prefix}_reason"] = rsn
            rec_out[f"{prefix}_conflict_cause"] = conflict_cause
            rec_out[f"{prefix}_assay_categories"] = ";".join(cats)
            rec_out[f"{prefix}_n_measurements"] = str(n_valid)
            rec_out[f"{prefix}_n_total_rows"] = str(total_rows_rec)
            rec_out[f"{prefix}_biochemical_only"] = bio_lbl
            rec_out[f"{prefix}_biochemical_n"] = str(bio_n)
            rec_out[f"{prefix}_functional_only"] = func_lbl
            rec_out[f"{prefix}_functional_n"] = str(func_n)
            rec_out[f"{prefix}_untreated_diagnostic"] = non_tryp_diag

            if lbl == "CONFLICT":
                ev_text, src_join, doi_join = _format_conflict_evidence(
                    cluster_meas, receptor
                )
                alias_note = (
                    f"; cluster_aliases={','.join(member_aliases)}"
                    if member_aliases
                    else ""
                )
                review_rows.append(
                    {
                        "record_id": rep["record_id"],
                        "unique_rbd_sequence_id": uid,
                        "source_id": src_join or rep["source_id"],
                        "virus_name": rep["virus_name"],
                        "review_category": f"label_conflict_{receptor}",
                        "review_reason": (
                            f"conflict_cause={conflict_cause}; "
                            f"dec07_reason={rsn}; "
                            f"sequence_status={seq_status}; "
                            f"non_trypsin_diagnostic={non_tryp_diag}; "
                            f"biochemical_only={bio_lbl}; "
                            f"functional_only={func_lbl}; "
                            f"n_valid_measurements={n_valid}"
                            f"{alias_note}; "
                            f"evidence=[{ev_text}]"
                        ),
                        "source_doi": doi_join or rep["source_doi"],
                    }
                )

        has_bin_ace2 = seq_status == "ACCEPTED" and rec_out["binds_hACE2"] in {"0", "1"}
        has_bin_dpp4 = seq_status == "ACCEPTED" and rec_out["binds_hDPP4"] in {"0", "1"}
        has_any_bin = has_bin_ace2 or has_bin_dpp4

        rec_out["has_strict_binary_hACE2"] = "TRUE" if has_bin_ace2 else "FALSE"
        rec_out["has_strict_binary_hDPP4"] = "TRUE" if has_bin_dpp4 else "FALSE"
        rec_out["has_any_strict_binary_label"] = "TRUE" if has_any_bin else "FALSE"

        # Defensive DEC-07 guard: ACCEPTED sequence with NA on both human receptors
        if (
            seq_status == "ACCEPTED"
            and rec_out["binds_hACE2"] == "NA"
            and rec_out["binds_hDPP4"] == "NA"
        ):
            review_rows.append(
                {
                    "record_id": rep["record_id"],
                    "unique_rbd_sequence_id": uid,
                    "source_id": ";".join(source_ids),
                    "virus_name": rep["virus_name"],
                    "review_category": "label_missing_both_receptors",
                    "review_reason": "ACCEPTED sequence has NA on both hACE2 and hDPP4 (no valid human receptor measurement).",
                    "source_doi": rep["source_doi"],
                }
            )

        reconciled_rows.append(rec_out)

    # 3. Build unified excluded_records.csv (Stage 1 exclusions + Stage 2 QUARANTINED)
    excluded_rows: list[dict[str, str]] = []
    seen_excluded_ids: set[str] = set()

    for raw in stage1_excluded_rows:
        erow = {col: str(raw.get(col, "")).strip() for col in EXCLUDED_RECORDS_COLUMNS}
        rid = erow["record_id"]
        if not rid:
            raise ValueError("Stage 1 excluded record has empty record_id.")
        if rid in seen_excluded_ids:
            raise ValueError(f"Duplicate record_id in Stage 1 excluded records: {rid}")
        seen_excluded_ids.add(rid)
        excluded_rows.append(erow)

    for rec_id in sorted(meta_by_rec.keys()):
        srow = meta_by_rec[rec_id]
        if srow["record_status"] == "QUARANTINED":
            if rec_id in seen_excluded_ids:
                raise ValueError(
                    f"QUARANTINED record_id already present in Stage 1 exclusions: {rec_id}"
                )
            seen_excluded_ids.add(rec_id)
            rule_id = _infer_quarantine_rule_id(srow["status_reason"])
            excluded_rows.append(
                {
                    "record_id": srow["record_id"],
                    "source_id": srow["source_id"],
                    "virus_name": srow["virus_name"],
                    "exclusion_rule_id": rule_id,
                    "exclusion_reason": (
                        f"QUARANTINED in sequence QC ({srow['accession_repository']}:{srow['accession_id']}): "
                        f"{srow['status_reason']}"
                    ),
                    "source_doi": srow["source_doi"],
                }
            )

    # 4. Build comprehensive machine-readable summary for audit & reporting
    def count_by(rows: Sequence[Mapping[str, str]], key: str) -> dict[str, int]:
        counts: dict[str, int] = {}
        for r in rows:
            val = str(r.get(key, "")).strip()
            counts[val] = counts.get(val, 0) + 1
        return dict(sorted(counts.items()))

    accepted_reconciled = [
        r for r in reconciled_rows if r["sequence_record_status"] == "ACCEPTED"
    ]

    accepted_by_anchor_hace2: dict[str, dict[str, int]] = {}
    accepted_by_anchor_hdpp4: dict[str, dict[str, int]] = {}
    for r in accepted_reconciled:
        anc = r["reference_anchor_id"]
        accepted_by_anchor_hace2.setdefault(anc, {})
        accepted_by_anchor_hace2[anc][r["binds_hACE2"]] = (
            accepted_by_anchor_hace2[anc].get(r["binds_hACE2"], 0) + 1
        )
        accepted_by_anchor_hdpp4.setdefault(anc, {})
        accepted_by_anchor_hdpp4[anc][r["binds_hDPP4"]] = (
            accepted_by_anchor_hdpp4[anc].get(r["binds_hDPP4"], 0) + 1
        )
    accepted_by_anchor_hace2 = {
        k: dict(sorted(v.items())) for k, v in sorted(accepted_by_anchor_hace2.items())
    }
    accepted_by_anchor_hdpp4 = {
        k: dict(sorted(v.items())) for k, v in sorted(accepted_by_anchor_hdpp4.items())
    }

    summary: dict[str, Any] = {
        "dataset_version": PROJECT_DATASET_VERSION,
        "total_wetlab_measurements": len(linked_measurements),
        "measurements_linked_to_unique_rbd": len(linked_measurements) - len(unlinked_measurements),
        "measurements_without_unique_rbd_empty_seq_review": len(unlinked_measurements),
        "measurements_by_receptor": count_by(linked_measurements, "target_receptor"),
        "measurements_by_assay_category": count_by(linked_measurements, "assay_category"),
        "measurements_by_assay_method": count_by(linked_measurements, "assay_method"),
        "measurements_by_reported_call": count_by(linked_measurements, "reported_call"),
        "measurements_trypsin_treated": sum(
            1
            for m in linked_measurements
            if is_trypsin_treated_condition(m["experimental_conditions"])
        ),
        "measurements_non_trypsin": sum(
            1
            for m in linked_measurements
            if not is_trypsin_treated_condition(m["experimental_conditions"])
        ),
        "unique_rbds_reconciled_total": len(reconciled_rows),
        "unique_rbds_by_sequence_status": count_by(
            reconciled_rows, "sequence_record_status"
        ),
        "accepted_unique_rbds_total": len(accepted_reconciled),
        "accepted_strict_consensus_hACE2": count_by(accepted_reconciled, "binds_hACE2"),
        "accepted_strict_consensus_hDPP4": count_by(accepted_reconciled, "binds_hDPP4"),
        "accepted_label_pairs_hACE2_slash_hDPP4": dict(
            sorted(
                collections.Counter(
                    f"{r['binds_hACE2']}/{r['binds_hDPP4']}" for r in accepted_reconciled
                ).items()
            )
        ),
        "accepted_by_anchor_hACE2": accepted_by_anchor_hace2,
        "accepted_by_anchor_hDPP4": accepted_by_anchor_hdpp4,
        "accepted_stratified_hACE2": {
            "biochemical_only": count_by(
                accepted_reconciled, "binds_hACE2_biochemical_only"
            ),
            "functional_entry_only": count_by(
                accepted_reconciled, "binds_hACE2_functional_only"
            ),
            "untreated_diagnostic_only": count_by(
                accepted_reconciled, "binds_hACE2_untreated_diagnostic"
            ),
        },
        "accepted_stratified_hDPP4": {
            "biochemical_only": count_by(
                accepted_reconciled, "binds_hDPP4_biochemical_only"
            ),
            "functional_entry_only": count_by(
                accepted_reconciled, "binds_hDPP4_functional_only"
            ),
            "untreated_diagnostic_only": count_by(
                accepted_reconciled, "binds_hDPP4_untreated_diagnostic"
            ),
        },
        "accepted_conflict_causes_hACE2": count_by(
            [r for r in accepted_reconciled if r["binds_hACE2"] == "CONFLICT"],
            "binds_hACE2_conflict_cause",
        ),
        "accepted_conflict_causes_hDPP4": count_by(
            [r for r in accepted_reconciled if r["binds_hDPP4"] == "CONFLICT"],
            "binds_hDPP4_conflict_cause",
        ),
        "accepted_with_strict_binary_hACE2": sum(
            1 for r in accepted_reconciled if r["has_strict_binary_hACE2"] == "TRUE"
        ),
        "accepted_with_strict_binary_hDPP4": sum(
            1 for r in accepted_reconciled if r["has_strict_binary_hDPP4"] == "TRUE"
        ),
        "accepted_with_any_strict_binary_label": sum(
            1 for r in accepted_reconciled if r["has_any_strict_binary_label"] == "TRUE"
        ),
        "accepted_with_both_na": sum(
            1
            for r in accepted_reconciled
            if r["binds_hACE2"] == "NA" and r["binds_hDPP4"] == "NA"
        ),
        "review_records_total": len(review_rows),
        "review_records_by_category": count_by(review_rows, "review_category"),
        "excluded_records_total": len(excluded_rows),
        "excluded_records_by_rule": count_by(excluded_rows, "exclusion_rule_id"),
    }

    return (
        linked_measurements,
        reconciled_rows,
        review_rows,
        excluded_rows,
        summary,
    )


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
    logger = logging.getLogger("curation.reconcile_measurements")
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
            "Run Checkpoint 2.5 wet-lab measurement reconciliation and build "
            "wetlab_measurements.csv, review_records.csv, excluded_records.csv, "
            "and reconciled_labels_v1.0.csv."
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
        "--extracted-measurements",
        type=Path,
        default=Path(f"data/intermediate/extracted_measurements_{PROJECT_DATASET_VERSION}.csv"),
    )
    parser.add_argument(
        "--stage1-excluded",
        type=Path,
        default=Path(f"data/intermediate/excluded_records_stage1_{PROJECT_DATASET_VERSION}.csv"),
    )
    parser.add_argument(
        "--wetlab-out",
        type=Path,
        default=Path("data/processed/wetlab_measurements.csv"),
    )
    parser.add_argument(
        "--review-out",
        type=Path,
        default=Path("data/processed/review_records.csv"),
    )
    parser.add_argument(
        "--excluded-out",
        type=Path,
        default=Path("data/processed/excluded_records.csv"),
    )
    parser.add_argument(
        "--reconciled-out",
        type=Path,
        default=Path(f"data/intermediate/reconciled_labels_{PROJECT_DATASET_VERSION}.csv"),
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path(
            f"data/intermediate/checkpoint2_5_reconciliation_summary_{PROJECT_DATASET_VERSION}.json"
        ),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint2_5_reconcile_measurements.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)
    try:
        seq_rows = _read_csv_with_schema(args.sequence_metadata, SEQUENCE_METADATA_COLUMNS)
        dup_rows = _read_csv_with_schema(args.duplicate_mapping, DUPLICATE_MAPPING_COLUMNS)
        meas_rows = _read_csv_with_schema(
            args.extracted_measurements, WETLAB_MEASUREMENTS_COLUMNS
        )
        stage1_excl = _read_csv_with_schema(args.stage1_excluded, EXCLUDED_RECORDS_COLUMNS)

        (
            wetlab_out_rows,
            reconciled_out_rows,
            review_out_rows,
            excluded_out_rows,
            summary,
        ) = reconcile_all_measurements(seq_rows, dup_rows, meas_rows, stage1_excl)

        # Guard all outputs before writing so a partial failure never leaves half-written files
        output_paths = (
            args.wetlab_out,
            args.review_out,
            args.excluded_out,
            args.reconciled_out,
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
            wetlab_out_rows, WETLAB_MEASUREMENTS_COLUMNS, args.wetlab_out, args.allow_overwrite
        )
        _write_csv(
            review_out_rows, REVIEW_RECORDS_COLUMNS, args.review_out, args.allow_overwrite
        )
        _write_csv(
            excluded_out_rows,
            EXCLUDED_RECORDS_COLUMNS,
            args.excluded_out,
            args.allow_overwrite,
        )
        _write_csv(
            reconciled_out_rows,
            RECONCILED_LABELS_COLUMNS,
            args.reconciled_out,
            args.allow_overwrite,
        )
        args.summary_out.parent.mkdir(parents=True, exist_ok=True)
        args.summary_out.write_text(
            json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
        )

        logger.info(
            "Checkpoint 2.5 wet-lab reconciliation complete (%s).", PROJECT_DATASET_VERSION
        )
        logger.info(
            "Measurements: %d total (%d linked to unique_rbd_sequence_id, %d unlinked empty-seq REVIEW)",
            summary["total_wetlab_measurements"],
            summary["measurements_linked_to_unique_rbd"],
            summary["measurements_without_unique_rbd_empty_seq_review"],
        )
        logger.info(
            "ACCEPTED unique RBDs (%d) strict consensus -> hACE2: %s | hDPP4: %s",
            summary["accepted_unique_rbds_total"],
            summary["accepted_strict_consensus_hACE2"],
            summary["accepted_strict_consensus_hDPP4"],
        )
        logger.info(
            "ACCEPTED conflict causes -> hACE2: %s | hDPP4: %s",
            summary["accepted_conflict_causes_hACE2"],
            summary["accepted_conflict_causes_hDPP4"],
        )
        logger.info(
            "Governance routing -> review_records: %d (%s) | excluded_records: %d (%s)",
            summary["review_records_total"],
            summary["review_records_by_category"],
            summary["excluded_records_total"],
            summary["excluded_records_by_rule"],
        )
        return 0
    finally:
        _close_file_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
