"""Clade-specific RBD coordinate mapping and validation (Checkpoint 2.3).

Implements locked Phase 1 decisions DEC-08 (4 clade-specific structural/sequence
Reference Anchors; no universal RBD length or fixed residue window across
Coronaviridae) and DEC-09 (strict amino-acid alphabet QC without silent edits).

Supports two explicit sequence input modes:
  1. ``full_spike``: Global BLOSUM62 pairwise alignment of a full-length Spike
     protein against its clade Reference Anchor Spike, extracting the exact
     homologous RBD boundaries corresponding to the anchor's locked span.
  2. ``rbd_fragment``: Semi-global alignment of a pre-extracted RBD construct
     against its clade Reference Anchor RBD, recording exact mapped anchor
     coordinates without padding or guessing missing flanking residues.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import logging
from pathlib import Path
import sys
from typing import Mapping, Sequence

from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

from .schemas import (
    AMBIGUOUS_AMINO_ACIDS,
    REFERENCE_ANCHORS,
    SEQUENCE_METADATA_COLUMNS,
    STANDARD_AMINO_ACIDS,
    validate_columns,
)


@dataclass(frozen=True)
class CladeCoordinateProfile:
    """Clade-specific RBD validation envelope derived from DEC-08."""

    anchor_id: str
    anchor_fasta_relpaths: tuple[str, ...]
    min_rbd_length: int
    max_rbd_length: int
    min_anchor_coverage: float
    min_anchor_identity: float
    max_boundary_shift: int
    min_full_spike_length: int
    notes: str


CLADE_COORDINATE_PROFILES: dict[str, CladeCoordinateProfile] = {
    "SARBECO_CLADE1B_SARS2": CladeCoordinateProfile(
        anchor_id="SARBECO_CLADE1B_SARS2",
        anchor_fasta_relpaths=(
            "ANCHORS_20261225/ncbi/SARS2_Spike_YP_009724390.1.fasta",
            "DB-01_20261225/SARS-CoV-2_Wuhan-Hu-1_YP_009724390.1.fasta",
        ),
        min_rbd_length=200,
        max_rbd_length=235,
        min_anchor_coverage=0.85,
        min_anchor_identity=0.60,
        max_boundary_shift=3,
        min_full_spike_length=1000,
        notes="SARS-CoV-2 Clade 1b anchor (YP_009724390.1, 319-541, 223 aa).",
    ),
    "SARBECO_CLADE1A_SARS1": CladeCoordinateProfile(
        anchor_id="SARBECO_CLADE1A_SARS1",
        anchor_fasta_relpaths=(
            "ANCHORS_20261225/ncbi/SARS1_Spike_NP_828851.1.fasta",
            "DB-01_20261225/SARS-CoV-1_Tor2_NP_828851.1.fasta",
        ),
        min_rbd_length=195,
        max_rbd_length=235,
        min_anchor_coverage=0.85,
        min_anchor_identity=0.55,
        max_boundary_shift=3,
        min_full_spike_length=1000,
        notes="SARS-CoV-1 Clade 1a/2/3 anchor (NP_828851.1, 306-527, 222 aa; permits Clade 2/3 RBM deletions).",
    ),
    "MERBECO_MERS": CladeCoordinateProfile(
        anchor_id="MERBECO_MERS",
        anchor_fasta_relpaths=(
            "ANCHORS_20261225/ncbi/MERS_Spike_YP_009047204.1.fasta",
            "DB-01_20261225/MERS-CoV_EMC-2012_YP_009047204.1.fasta",
        ),
        min_rbd_length=215,
        max_rbd_length=270,
        min_anchor_coverage=0.82,
        min_anchor_identity=0.33,
        max_boundary_shift=3,
        min_full_spike_length=1050,
        notes="MERS-CoV Merbecovirus anchor (YP_009047204.1, 367-606, 240 aa; permits HKU5/NeoCoV/MOW15-22 RBM loop diversity).",
    ),
    "ALPHA_NL63": CladeCoordinateProfile(
        anchor_id="ALPHA_NL63",
        anchor_fasta_relpaths=(
            "ANCHORS_20261225/ncbi/NL63_Spike_YP_003767.1.fasta",
            "DB-01_20261225/HCoV-NL63_YP_003767.1.fasta",
        ),
        min_rbd_length=120,
        max_rbd_length=160,
        min_anchor_coverage=0.80,
        min_anchor_identity=0.35,
        max_boundary_shift=3,
        min_full_spike_length=950,
        notes="HCoV-NL63 Alphacoronavirus beta-sandwich RBD anchor (YP_003767.1, 481-616, 136 aa).",
    ),
}

COORDINATE_REPORT_COLUMNS: tuple[str, ...] = (
    "record_id",
    "source_id",
    "virus_name",
    "accession_id",
    "full_spike_or_fragment",
    "reference_anchor_id",
    "numbering_convention",
    "rbd_start",
    "rbd_end",
    "rbd_length",
    "anchor_coverage",
    "anchor_identity",
    "start_boundary_shift",
    "end_boundary_shift",
    "n_cysteines",
    "alphabet_clean",
    "alphabet_issues",
    "mapping_status",
    "status_reason",
    "rbd_n_term_10",
    "rbd_c_term_10",
)


@dataclass(frozen=True)
class CoordinateMappingResult:
    """Detailed outcome of clade-anchored RBD coordinate validation."""

    reference_anchor_id: str
    numbering_convention: str
    full_spike_or_fragment: str
    rbd_start: int | None
    rbd_end: int | None
    rbd_sequence: str
    rbd_length: int
    anchor_coverage: float
    anchor_identity: float
    start_boundary_shift: int | None
    end_boundary_shift: int | None
    n_cysteines: int
    alphabet_clean: bool
    alphabet_issues: tuple[str, ...]
    mapping_status: str  # EXACT | ALIGNED_VERIFIED | REVIEW | FAILED
    status_reason: str


def check_sequence_alphabet(sequence: str) -> tuple[bool, tuple[str, ...]]:
    """Validate amino-acid sequence strictly against the 20 standard residues (DEC-09).

    Never modifies or strips illegal characters; returns (is_clean, issues).
    """
    if not sequence:
        return False, ("empty_sequence",)

    issues: list[str] = []
    upper = sequence.upper()
    if any(ch.isspace() for ch in sequence):
        issues.append("contains_whitespace")
    if "*" in upper:
        issues.append(f"contains_stop_codon(n={upper.count('*')})")
    if "-" in upper:
        issues.append(f"contains_gap_char(n={upper.count('-')})")

    ambig_found = sorted({ch for ch in upper if ch in AMBIGUOUS_AMINO_ACIDS})
    if ambig_found:
        counts = ",".join(f"{ch}:{upper.count(ch)}" for ch in ambig_found)
        issues.append(f"contains_ambiguous_aa({counts})")

    unknown_found = sorted(
        {
            ch
            for ch in upper
            if ch not in STANDARD_AMINO_ACIDS
            and ch not in AMBIGUOUS_AMINO_ACIDS
            and ch not in {"*", "-"}
            and not ch.isspace()
        }
    )
    if unknown_found:
        issues.append(f"contains_invalid_chars({''.join(unknown_found)})")

    return (len(issues) == 0), tuple(issues)


def load_anchor_spikes(raw_dir: Path) -> dict[str, str]:
    """Load the 4 locked DEC-08 Reference Anchor full-length Spike sequences."""
    anchors: dict[str, str] = {}
    for anchor_id, profile in CLADE_COORDINATE_PROFILES.items():
        loaded_seq: str | None = None
        for rel in profile.anchor_fasta_relpaths:
            candidate = raw_dir / rel
            if candidate.exists():
                with candidate.open("r", encoding="utf-8") as handle:
                    rec = next(SeqIO.parse(handle, "fasta"))
                loaded_seq = str(rec.seq).strip().upper()
                break
        if loaded_seq is None:
            raise FileNotFoundError(
                f"Reference anchor FASTA for {anchor_id} not found under {raw_dir}: "
                f"tried {profile.anchor_fasta_relpaths}"
            )
        anchor = REFERENCE_ANCHORS[anchor_id]
        if len(loaded_seq) < anchor.rbd_end:
            raise ValueError(
                f"Anchor {anchor_id} sequence length {len(loaded_seq)} < rbd_end {anchor.rbd_end}"
            )
        anchors[anchor_id] = loaded_seq
    return anchors


def _build_global_aligner() -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    return aligner


def _build_semiglobal_fragment_aligner() -> PairwiseAligner:
    """Align an RBD fragment against a longer anchor RBD without end-gap penalty on anchor ends."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    # Free terminal gaps on the query (fragment) overhangs along the target (anchor RBD)
    aligner.open_left_deletion_score = 0.0
    aligner.extend_left_deletion_score = 0.0
    aligner.open_right_deletion_score = 0.0
    aligner.extend_right_deletion_score = 0.0
    return aligner


def _sanitize_for_alignment_only(seq: str) -> str:
    """Replace non-BLOSUM62 characters with 'X' strictly inside alignment scoring.

    The returned rbd_sequence ALWAYS comes from the untouched original query_seq.
    """
    blosum_chars = set(substitution_matrices.load("BLOSUM62").alphabet)
    return "".join(ch if ch in blosum_chars else "X" for ch in seq.upper())


def map_full_spike_rbd(
    query_seq: str,
    anchor_id: str,
    anchor_spikes: Mapping[str, str],
) -> CoordinateMappingResult:
    """Extract and validate RBD coordinates from a full-length Spike sequence (DEC-08)."""
    if anchor_id not in REFERENCE_ANCHORS:
        raise ValueError(
            f"Unknown reference_anchor_id {anchor_id!r}; expected one of {sorted(REFERENCE_ANCHORS)}"
        )

    anchor = REFERENCE_ANCHORS[anchor_id]
    profile = CLADE_COORDINATE_PROFILES[anchor_id]
    anchor_seq = anchor_spikes[anchor_id]
    q_raw = query_seq.strip().upper()

    if not q_raw:
        return CoordinateMappingResult(
            reference_anchor_id=anchor_id,
            numbering_convention=anchor.numbering_convention,
            full_spike_or_fragment="full_spike",
            rbd_start=None,
            rbd_end=None,
            rbd_sequence="",
            rbd_length=0,
            anchor_coverage=0.0,
            anchor_identity=0.0,
            start_boundary_shift=None,
            end_boundary_shift=None,
            n_cysteines=0,
            alphabet_clean=False,
            alphabet_issues=("empty_sequence",),
            mapping_status="FAILED",
            status_reason="empty_query_sequence",
        )

    if len(q_raw) < profile.min_full_spike_length:
        # Still try mapping? No: a short sequence labeled full_spike should be flagged.
        clean_flag, issues = check_sequence_alphabet(q_raw)
        return CoordinateMappingResult(
            reference_anchor_id=anchor_id,
            numbering_convention=anchor.numbering_convention,
            full_spike_or_fragment="full_spike",
            rbd_start=None,
            rbd_end=None,
            rbd_sequence="",
            rbd_length=0,
            anchor_coverage=0.0,
            anchor_identity=0.0,
            start_boundary_shift=None,
            end_boundary_shift=None,
            n_cysteines=0,
            alphabet_clean=clean_flag,
            alphabet_issues=issues,
            mapping_status="REVIEW",
            status_reason=(
                f"full_spike_too_short(len={len(q_raw)}<min={profile.min_full_spike_length})"
            ),
        )

    aligner = _build_global_aligner()
    q_for_aln = _sanitize_for_alignment_only(q_raw)
    aln = aligner.align(anchor_seq, q_for_aln)[0]
    a_blocks, q_blocks = aln.aligned

    a_to_q: dict[int, int] = {}
    for (a_start, a_end), (q_start, q_end) in zip(a_blocks, q_blocks):
        for offset in range(a_end - a_start):
            a_to_q[a_start + offset] = q_start + offset

    target_start_0 = anchor.rbd_start - 1
    target_end_0 = anchor.rbd_end - 1

    mapped_q_start: int | None = None
    start_shift: int | None = None
    for a_pos in range(target_start_0, target_end_0 + 1):
        if a_pos in a_to_q:
            mapped_q_start = a_to_q[a_pos]
            start_shift = a_pos - target_start_0
            break

    mapped_q_end: int | None = None
    end_shift: int | None = None
    for a_pos in range(target_end_0, target_start_0 - 1, -1):
        if a_pos in a_to_q:
            mapped_q_end = a_to_q[a_pos]
            end_shift = target_end_0 - a_pos
            break

    if mapped_q_start is None or mapped_q_end is None or mapped_q_end < mapped_q_start:
        return CoordinateMappingResult(
            reference_anchor_id=anchor_id,
            numbering_convention=anchor.numbering_convention,
            full_spike_or_fragment="full_spike",
            rbd_start=None,
            rbd_end=None,
            rbd_sequence="",
            rbd_length=0,
            anchor_coverage=0.0,
            anchor_identity=0.0,
            start_boundary_shift=start_shift,
            end_boundary_shift=end_shift,
            n_cysteines=0,
            alphabet_clean=False,
            alphabet_issues=("unmappable_rbd_span",),
            mapping_status="FAILED",
            status_reason="alignment_failed_to_map_rbd_boundaries",
        )

    rbd_seq = q_raw[mapped_q_start : mapped_q_end + 1]
    rbd_len = len(rbd_seq)
    rbd_aligned = 0
    rbd_matches = 0
    for a_pos in range(target_start_0, target_end_0 + 1):
        if a_pos in a_to_q:
            rbd_aligned += 1
            if anchor_seq[a_pos] == q_raw[a_to_q[a_pos]]:
                rbd_matches += 1

    anchor_rbd_len = anchor.canonical_length
    coverage = rbd_aligned / anchor_rbd_len
    identity = (rbd_matches / rbd_aligned) if rbd_aligned > 0 else 0.0
    alphabet_clean, alphabet_issues = check_sequence_alphabet(rbd_seq)
    n_cys = rbd_seq.count("C")

    review_reasons: list[str] = []
    if not alphabet_clean:
        review_reasons.extend(alphabet_issues)
    if coverage < 0.50 or identity < 0.25 or rbd_len < 50:
        return CoordinateMappingResult(
            reference_anchor_id=anchor_id,
            numbering_convention=f"native_spike_aligned_to_{anchor.numbering_convention}",
            full_spike_or_fragment="full_spike",
            rbd_start=mapped_q_start + 1,
            rbd_end=mapped_q_end + 1,
            rbd_sequence=rbd_seq,
            rbd_length=rbd_len,
            anchor_coverage=round(coverage, 4),
            anchor_identity=round(identity, 4),
            start_boundary_shift=start_shift,
            end_boundary_shift=end_shift,
            n_cysteines=n_cys,
            alphabet_clean=alphabet_clean,
            alphabet_issues=alphabet_issues,
            mapping_status="FAILED",
            status_reason=(
                f"poor_anchor_alignment(cov={coverage:.3f},id={identity:.3f},len={rbd_len})"
            ),
        )

    if coverage < profile.min_anchor_coverage:
        review_reasons.append(
            f"low_anchor_coverage({coverage:.3f}<{profile.min_anchor_coverage})"
        )
    if identity < profile.min_anchor_identity:
        review_reasons.append(
            f"low_anchor_identity({identity:.3f}<{profile.min_anchor_identity})"
        )
    if rbd_len < profile.min_rbd_length or rbd_len > profile.max_rbd_length:
        review_reasons.append(
            f"rbd_length_outside_clade_envelope({rbd_len} not in {profile.min_rbd_length}..{profile.max_rbd_length})"
        )
    if (start_shift or 0) > profile.max_boundary_shift or (
        end_shift or 0
    ) > profile.max_boundary_shift:
        review_reasons.append(
            f"boundary_shift_exceeds_tolerance(start={start_shift},end={end_shift})"
        )

    anchor_rbd_seq = anchor_seq[target_start_0 : target_end_0 + 1]
    if not review_reasons:
        if rbd_seq == anchor_rbd_seq and start_shift == 0 and end_shift == 0:
            mapping_status = "EXACT"
            status_reason = "exact_match_to_locked_reference_anchor_rbd"
        else:
            mapping_status = "ALIGNED_VERIFIED"
            status_reason = (
                f"aligned_verified(cov={coverage:.3f},id={identity:.3f},len={rbd_len})"
            )
    else:
        mapping_status = "REVIEW"
        status_reason = "; ".join(review_reasons)

    return CoordinateMappingResult(
        reference_anchor_id=anchor_id,
        numbering_convention=f"native_spike_aligned_to_{anchor.numbering_convention}",
        full_spike_or_fragment="full_spike",
        rbd_start=mapped_q_start + 1,
        rbd_end=mapped_q_end + 1,
        rbd_sequence=rbd_seq,
        rbd_length=rbd_len,
        anchor_coverage=round(coverage, 4),
        anchor_identity=round(identity, 4),
        start_boundary_shift=start_shift,
        end_boundary_shift=end_shift,
        n_cysteines=n_cys,
        alphabet_clean=alphabet_clean,
        alphabet_issues=alphabet_issues,
        mapping_status=mapping_status,
        status_reason=status_reason,
    )


def map_rbd_fragment(
    fragment_seq: str,
    anchor_id: str,
    anchor_spikes: Mapping[str, str],
) -> CoordinateMappingResult:
    """Validate and map a pre-extracted RBD fragment against its clade anchor RBD.

    NEVER pads or infers missing flanking residues. Fragments shorter than the
    locked canonical DEC-08 anchor span are preserved verbatim and flagged REVIEW.
    """
    if anchor_id not in REFERENCE_ANCHORS:
        raise ValueError(
            f"Unknown reference_anchor_id {anchor_id!r}; expected one of {sorted(REFERENCE_ANCHORS)}"
        )

    anchor = REFERENCE_ANCHORS[anchor_id]
    profile = CLADE_COORDINATE_PROFILES[anchor_id]
    anchor_seq = anchor_spikes[anchor_id]
    anchor_rbd = anchor_seq[anchor.rbd_start - 1 : anchor.rbd_end]
    q_raw = fragment_seq.strip().upper()

    if not q_raw:
        return CoordinateMappingResult(
            reference_anchor_id=anchor_id,
            numbering_convention=anchor.numbering_convention,
            full_spike_or_fragment="rbd_fragment",
            rbd_start=None,
            rbd_end=None,
            rbd_sequence="",
            rbd_length=0,
            anchor_coverage=0.0,
            anchor_identity=0.0,
            start_boundary_shift=None,
            end_boundary_shift=None,
            n_cysteines=0,
            alphabet_clean=False,
            alphabet_issues=("empty_sequence",),
            mapping_status="FAILED",
            status_reason="empty_fragment_sequence",
        )

    aligner = _build_semiglobal_fragment_aligner()
    q_for_aln = _sanitize_for_alignment_only(q_raw)
    aln = aligner.align(anchor_rbd, q_for_aln)[0]
    a_blocks, q_blocks = aln.aligned

    if len(a_blocks) == 0:
        return CoordinateMappingResult(
            reference_anchor_id=anchor_id,
            numbering_convention=anchor.numbering_convention,
            full_spike_or_fragment="rbd_fragment",
            rbd_start=None,
            rbd_end=None,
            rbd_sequence=q_raw,
            rbd_length=len(q_raw),
            anchor_coverage=0.0,
            anchor_identity=0.0,
            start_boundary_shift=None,
            end_boundary_shift=None,
            n_cysteines=q_raw.count("C"),
            alphabet_clean=False,
            alphabet_issues=("unmappable_fragment",),
            mapping_status="FAILED",
            status_reason="fragment_alignment_failed",
        )

    aligned_pairs = 0
    matches = 0
    for (a_s, a_e), (q_s, q_e) in zip(a_blocks, q_blocks):
        for offset in range(a_e - a_s):
            aligned_pairs += 1
            if anchor_rbd[a_s + offset] == q_raw[q_s + offset]:
                matches += 1

    first_a = int(a_blocks[0][0])
    last_a = int(a_blocks[-1][1]) - 1
    mapped_anchor_start = anchor.rbd_start + first_a
    mapped_anchor_end = anchor.rbd_start + last_a
    start_shift = first_a
    end_shift = (len(anchor_rbd) - 1) - last_a

    coverage = aligned_pairs / len(anchor_rbd)
    identity = (matches / aligned_pairs) if aligned_pairs > 0 else 0.0
    alphabet_clean, alphabet_issues = check_sequence_alphabet(q_raw)
    n_cys = q_raw.count("C")

    if coverage < 0.50 or identity < 0.25 or len(q_raw) < 50:
        return CoordinateMappingResult(
            reference_anchor_id=anchor_id,
            numbering_convention=f"anchor_mapped_{anchor.numbering_convention}",
            full_spike_or_fragment="rbd_fragment",
            rbd_start=mapped_anchor_start,
            rbd_end=mapped_anchor_end,
            rbd_sequence=q_raw,
            rbd_length=len(q_raw),
            anchor_coverage=round(coverage, 4),
            anchor_identity=round(identity, 4),
            start_boundary_shift=start_shift,
            end_boundary_shift=end_shift,
            n_cysteines=n_cys,
            alphabet_clean=alphabet_clean,
            alphabet_issues=alphabet_issues,
            mapping_status="FAILED",
            status_reason=(
                f"poor_fragment_alignment(cov={coverage:.3f},id={identity:.3f},len={len(q_raw)})"
            ),
        )

    review_reasons: list[str] = []
    if not alphabet_clean:
        review_reasons.extend(alphabet_issues)
    if identity < profile.min_anchor_identity:
        review_reasons.append(
            f"low_anchor_identity({identity:.3f}<{profile.min_anchor_identity})"
        )
    if start_shift > profile.max_boundary_shift or end_shift > profile.max_boundary_shift:
        review_reasons.append(
            f"rbd_fragment_partial_canonical_span(mapped_anchor={mapped_anchor_start}-{mapped_anchor_end} "
            f"vs canonical={anchor.rbd_start}-{anchor.rbd_end})"
        )
    elif coverage < profile.min_anchor_coverage:
        review_reasons.append(
            f"low_anchor_coverage({coverage:.3f}<{profile.min_anchor_coverage})"
        )

    if not review_reasons:
        if q_raw == anchor_rbd and start_shift == 0 and end_shift == 0:
            mapping_status = "EXACT"
            status_reason = "exact_match_to_locked_reference_anchor_rbd"
        else:
            mapping_status = "ALIGNED_VERIFIED"
            status_reason = (
                f"fragment_aligned_verified(cov={coverage:.3f},id={identity:.3f},len={len(q_raw)})"
            )
    else:
        mapping_status = "REVIEW"
        status_reason = "; ".join(review_reasons)

    return CoordinateMappingResult(
        reference_anchor_id=anchor_id,
        numbering_convention=f"anchor_mapped_{anchor.numbering_convention}",
        full_spike_or_fragment="rbd_fragment",
        rbd_start=mapped_anchor_start,
        rbd_end=mapped_anchor_end,
        rbd_sequence=q_raw,
        rbd_length=len(q_raw),
        anchor_coverage=round(coverage, 4),
        anchor_identity=round(identity, 4),
        start_boundary_shift=start_shift,
        end_boundary_shift=end_shift,
        n_cysteines=n_cys,
        alphabet_clean=alphabet_clean,
        alphabet_issues=alphabet_issues,
        mapping_status=mapping_status,
        status_reason=status_reason,
    )


def validate_sequence_rows(
    rows: Sequence[Mapping[str, str]],
    anchor_spikes: Mapping[str, str],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Validate and map RBD coordinates across a batch of extracted sequence rows.

    Expects each row to contain the locked SEQUENCE_METADATA_COLUMNS plus optional
    ``source_input_sequence`` (used as the full Spike or raw RBD input when present).
    Returns (validated_metadata_rows, coordinate_report_rows).
    """
    validated_rows: list[dict[str, str]] = []
    report_rows: list[dict[str, str]] = []

    for row in rows:
        out = {col: str(row.get(col, "")).strip() for col in SEQUENCE_METADATA_COLUMNS}
        anchor_id = out["reference_anchor_id"]
        mode = out["full_spike_or_fragment"]
        input_seq = str(row.get("source_input_sequence", "")).strip() or out["rbd_sequence"]

        if not input_seq:
            # Missing local sequence file (e.g., pending NCBI fetch); never fabricate
            out["mapping_status"] = "REVIEW"
            out["rbd_sequence"] = ""
            out["rbd_length"] = "0"
            if not out["record_status"] or out["record_status"] == "ACCEPTED":
                out["record_status"] = "REVIEW"
            if not out["status_reason"]:
                out["status_reason"] = "missing_local_sequence_for_coordinate_mapping"
            validated_rows.append(out)
            report_rows.append(
                {
                    "record_id": out["record_id"],
                    "source_id": out["source_id"],
                    "virus_name": out["virus_name"],
                    "accession_id": out["accession_id"],
                    "full_spike_or_fragment": mode,
                    "reference_anchor_id": anchor_id,
                    "numbering_convention": out["numbering_convention"],
                    "rbd_start": "",
                    "rbd_end": "",
                    "rbd_length": "0",
                    "anchor_coverage": "0.0",
                    "anchor_identity": "0.0",
                    "start_boundary_shift": "",
                    "end_boundary_shift": "",
                    "n_cysteines": "0",
                    "alphabet_clean": "False",
                    "alphabet_issues": "missing_sequence",
                    "mapping_status": "REVIEW",
                    "status_reason": out["status_reason"],
                    "rbd_n_term_10": "",
                    "rbd_c_term_10": "",
                }
            )
            continue

        if mode == "full_spike":
            res = map_full_spike_rbd(input_seq, anchor_id, anchor_spikes)
        elif mode == "rbd_fragment":
            res = map_rbd_fragment(input_seq, anchor_id, anchor_spikes)
        else:
            raise ValueError(
                f"Unsupported full_spike_or_fragment {mode!r} for {out['record_id']}; "
                "expected 'full_spike' or 'rbd_fragment'"
            )

        out["rbd_start"] = str(res.rbd_start) if res.rbd_start is not None else ""
        out["rbd_end"] = str(res.rbd_end) if res.rbd_end is not None else ""
        out["numbering_convention"] = res.numbering_convention
        out["mapping_status"] = res.mapping_status
        out["rbd_sequence"] = res.rbd_sequence
        out["rbd_length"] = str(res.rbd_length)

        # Preserve prior governance flags (e.g., GISAID DEC-10 quarantine/review)
        prior_status = out["record_status"]
        prior_reason = out["status_reason"]
        if res.mapping_status == "FAILED":
            out["record_status"] = "QUARANTINED"
            out["status_reason"] = (
                f"{prior_reason}; {res.status_reason}" if prior_reason else res.status_reason
            )
        elif res.mapping_status == "REVIEW":
            if prior_status != "QUARANTINED":
                out["record_status"] = "REVIEW"
            out["status_reason"] = (
                f"{prior_reason}; {res.status_reason}" if prior_reason else res.status_reason
            )
        else:
            if not prior_status:
                out["record_status"] = "ACCEPTED"
            if not prior_reason:
                out["status_reason"] = res.status_reason

        validated_rows.append(out)
        report_rows.append(
            {
                "record_id": out["record_id"],
                "source_id": out["source_id"],
                "virus_name": out["virus_name"],
                "accession_id": out["accession_id"],
                "full_spike_or_fragment": res.full_spike_or_fragment,
                "reference_anchor_id": res.reference_anchor_id,
                "numbering_convention": res.numbering_convention,
                "rbd_start": str(res.rbd_start) if res.rbd_start is not None else "",
                "rbd_end": str(res.rbd_end) if res.rbd_end is not None else "",
                "rbd_length": str(res.rbd_length),
                "anchor_coverage": f"{res.anchor_coverage:.4f}",
                "anchor_identity": f"{res.anchor_identity:.4f}",
                "start_boundary_shift": (
                    str(res.start_boundary_shift)
                    if res.start_boundary_shift is not None
                    else ""
                ),
                "end_boundary_shift": (
                    str(res.end_boundary_shift)
                    if res.end_boundary_shift is not None
                    else ""
                ),
                "n_cysteines": str(res.n_cysteines),
                "alphabet_clean": str(res.alphabet_clean),
                "alphabet_issues": "; ".join(res.alphabet_issues),
                "mapping_status": res.mapping_status,
                "status_reason": res.status_reason,
                "rbd_n_term_10": res.rbd_sequence[:10],
                "rbd_c_term_10": res.rbd_sequence[-10:] if len(res.rbd_sequence) >= 10 else res.rbd_sequence,
            }
        )

    return validated_rows, report_rows


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("curation.validate_coordinates")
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


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Validate clade-specific RBD coordinates against DEC-08 Reference Anchors."
    )
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("data/intermediate/extracted_sequences_v1.0.csv"),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("data/intermediate/validated_coordinates_v1.0.csv"),
    )
    parser.add_argument(
        "--report",
        type=Path,
        default=Path("data/intermediate/coordinate_validation_report_v1.0.csv"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint2_3_coordinates.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    anchor_spikes = load_anchor_spikes(args.raw_dir)
    logger.info(
        "Loaded %d DEC-08 Reference Anchor Spike sequences from %s",
        len(anchor_spikes),
        args.raw_dir,
    )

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

    validated, report = validate_sequence_rows(input_rows, anchor_spikes)
    _write_csv(validated, SEQUENCE_METADATA_COLUMNS, args.output, args.allow_overwrite)
    _write_csv(report, COORDINATE_REPORT_COLUMNS, args.report, args.allow_overwrite)

    counts: dict[str, int] = {}
    for r in report:
        st = r["mapping_status"]
        counts[st] = counts.get(st, 0) + 1
    logger.info(
        "Validated %d sequence records -> %s | mapping_status counts: %s",
        len(validated),
        args.output,
        dict(sorted(counts.items())),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
