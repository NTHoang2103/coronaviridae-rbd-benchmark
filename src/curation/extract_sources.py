"""Reproducible offline extractor from immutable data/raw/ to data/intermediate/.

Checkpoint 2.3 implementation strictly adhering to locked Phase 1 decisions:
  - DEC-03: Coronaviridae natural sequences tested directly on hACE2 (Q9BYF1)
            or hDPP4 (P27487) of Homo sapiens only.
  - DEC-04: Exclude ancestral reconstructions, engineered mutants, and DMS
            constructs from the main natural set (logged in excluded_records).
  - DEC-05: Extract SRC-W01..SRC-W15; exclude SRC-W16 (Jiang et al. 2024) per
            verified Gate 2 / user decision (no hDPP4 panel, 293T-AF furin
            co-expression, OC43/HKU1 zero titer across all 17 cell lines).
  - DEC-06 & DEC-07: Preserve every wet-lab measurement separately by assay,
            construct, condition (e.g. +/- trypsin), and unit; never coerce NA
            or non-human ortholog assays to 0/1.
  - DEC-08 & DEC-09: Delegate clade-specific RBD boundary extraction and
            alphabet validation to validate_coordinates.py without universal
            length assumptions or fabricated residues.
  - DEC-10: Flag GISAID-only accessions (EPI_ISL_*) as QUARANTINED for public
            redistribution; extract factual measurements + DOI + public NCBI
            sequences only from CC BY-NC-ND 4.0 sources.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import io
import json
import logging
from pathlib import Path
import re
import statistics
import sys
from typing import Any, Mapping, Sequence
import zipfile

from Bio import SeqIO
from Bio.Seq import Seq
import openpyxl

from .schemas import (
    ALLOWED_ASSAY_CATEGORIES,
    ALLOWED_ASSAY_METHODS,
    ALLOWED_CONSTRUCT_TYPES,
    ALLOWED_REPORTED_CALLS,
    ALLOWED_TARGET_RECEPTORS,
    EXCLUDED_RECORDS_COLUMNS,
    PROJECT_DATASET_VERSION,
    REQUIRED_HUMAN_SPECIES,
    SEQUENCE_METADATA_COLUMNS,
    TARGET_RECEPTOR_UNIPROT,
    WETLAB_MEASUREMENTS_COLUMNS,
)
from .validate_coordinates import (
    COORDINATE_REPORT_COLUMNS,
    load_anchor_spikes,
    validate_sequence_rows,
)

RETRIEVAL_DATE = "2026-12-25"
EXTRACTION_STAGE_COLUMNS: tuple[str, ...] = SEQUENCE_METADATA_COLUMNS + (
    "source_input_sequence",
)


@dataclass
class ExtractionBundle:
    """In-memory accumulator for Checkpoint 2.3 intermediate records."""

    sequences: list[dict[str, str]]
    measurements: list[dict[str, str]]
    excluded: list[dict[str, str]]
    _meas_counter: int = 0

    def add_sequence(
        self,
        *,
        record_id: str,
        source_id: str,
        virus_name: str,
        accession_id: str,
        accession_repository: str,
        taxonomy_genus: str,
        subgenus_or_clade: str,
        host_source_as_reported: str,
        collection_year: str,
        publication_year: str,
        sequence_origin_type: str,
        is_sars2_variant: bool,
        full_spike_or_fragment: str,
        reference_anchor_id: str,
        annotation_source: str,
        source_input_sequence: str,
        source_doi: str,
        source_url: str,
        retrieval_date: str = RETRIEVAL_DATE,
        record_version: str = PROJECT_DATASET_VERSION,
        record_status: str = "",
        status_reason: str = "",
    ) -> dict[str, str]:
        row = {
            "record_id": record_id,
            "unique_rbd_sequence_id": "",
            "source_id": source_id,
            "virus_name": virus_name,
            "accession_id": accession_id,
            "accession_repository": accession_repository,
            "taxonomy_genus": taxonomy_genus,
            "subgenus_or_clade": subgenus_or_clade,
            "host_source_as_reported": host_source_as_reported,
            "collection_year": collection_year,
            "publication_year": publication_year,
            "sequence_origin_type": sequence_origin_type,
            "is_sars2_variant": "TRUE" if is_sars2_variant else "FALSE",
            "full_spike_or_fragment": full_spike_or_fragment,
            "reference_anchor_id": reference_anchor_id,
            "rbd_start": "",
            "rbd_end": "",
            "numbering_convention": "",
            "annotation_source": annotation_source,
            "mapping_status": "",
            "rbd_sequence": "",
            "rbd_length": "",
            "record_status": record_status,
            "status_reason": status_reason,
            "source_doi": source_doi,
            "source_url": source_url,
            "retrieval_date": retrieval_date,
            "record_version": record_version,
            "source_input_sequence": source_input_sequence.strip().upper(),
        }
        self.sequences.append(row)
        return row

    def add_measurement(
        self,
        *,
        record_id: str,
        source_id: str,
        source_doi: str,
        target_receptor: str,
        assay_category: str,
        assay_method: str,
        construct_type: str,
        experimental_conditions: str,
        quantitative_value: str,
        unit: str,
        reported_call: str,
        threshold_as_reported: str,
        notes: str = "",
    ) -> dict[str, str]:
        if target_receptor not in ALLOWED_TARGET_RECEPTORS:
            raise ValueError(f"Invalid target_receptor: {target_receptor!r}")
        if assay_category not in ALLOWED_ASSAY_CATEGORIES:
            raise ValueError(f"Invalid assay_category: {assay_category!r}")
        if assay_method not in ALLOWED_ASSAY_METHODS:
            raise ValueError(f"Invalid assay_method: {assay_method!r}")
        if construct_type not in ALLOWED_CONSTRUCT_TYPES:
            raise ValueError(f"Invalid construct_type: {construct_type!r}")
        if reported_call not in ALLOWED_REPORTED_CALLS:
            raise ValueError(f"Invalid reported_call: {reported_call!r}")

        self._meas_counter += 1
        row = {
            "measurement_id": f"MEAS-{self._meas_counter:05d}",
            "record_id": record_id,
            "unique_rbd_sequence_id": "",
            "source_id": source_id,
            "source_doi": source_doi,
            "target_receptor": target_receptor,
            "target_receptor_species": REQUIRED_HUMAN_SPECIES,
            "target_receptor_uniprot": TARGET_RECEPTOR_UNIPROT[target_receptor],
            "assay_category": assay_category,
            "assay_method": assay_method,
            "construct_type": construct_type,
            "experimental_conditions": experimental_conditions,
            "quantitative_value": quantitative_value,
            "unit": unit,
            "reported_call": reported_call,
            "threshold_as_reported": threshold_as_reported,
            "notes": notes,
        }
        self.measurements.append(row)
        return row

    def add_excluded(
        self,
        *,
        record_id: str,
        source_id: str,
        virus_name: str,
        exclusion_rule_id: str,
        exclusion_reason: str,
        source_doi: str,
    ) -> dict[str, str]:
        row = {
            "record_id": record_id,
            "source_id": source_id,
            "virus_name": virus_name,
            "exclusion_rule_id": exclusion_rule_id,
            "exclusion_reason": exclusion_reason,
            "source_doi": source_doi,
        }
        self.excluded.append(row)
        return row


# ---------------------------------------------------------------------------
# Sequence Utility & Local Raw Spike Library
# ---------------------------------------------------------------------------


def _slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_")


def _safe_mean(values: Sequence[Any]) -> float | None:
    nums: list[float] = []
    for v in values:
        if v is None:
            continue
        try:
            nums.append(float(str(v).replace("*", "").strip()))
        except ValueError:
            continue
    return statistics.mean(nums) if nums else None


def extract_spike_orf_from_nt(
    nt_seq: str, min_aa: int = 1100, max_aa: int = 1550
) -> str | None:
    """Translate positive-sense CoV nucleotide sequence and locate the Spike ORF.

    Supports IUPAC ambiguity codes (translated to 'X' if ambiguous, which
    validate_coordinates.py then transparently flags under DEC-09).
    """
    clean = re.sub(r"[^ACGTUNRYKMSWBDHV]", "", nt_seq.upper()).replace("U", "T")
    candidates: list[tuple[int, int, str]] = []
    for frame in range(3):
        sub = clean[frame:]
        rem = len(sub) % 3
        if rem:
            sub = sub[:-rem]
        prot = str(Seq(sub).translate(table=1))
        for orf in prot.split("*"):
            idx = orf.find("M")
            while idx != -1:
                cand = orf[idx:]
                if min_aa <= len(cand) <= max_aa:
                    score = 0
                    if any(
                        m in cand
                        for m in ("IEDLLF", "IEDILF", "VEDLLF", "LEELLF", "IEDALF")
                    ):
                        score += 100
                    if any(
                        m in cand
                        for m in (
                            "KWPWY",
                            "WPWYIW",
                            "WPWYVW",
                            "YIWLGFI",
                            "YVWLGFI",
                            "WPWYV",
                        )
                    ):
                        score += 100
                    if score > 0:
                        candidates.append((score, len(cand), cand))
                        break
                idx = orf.find("M", idx + 1)
    if not candidates:
        return None
    candidates.sort(key=lambda x: (x[0], x[1]), reverse=True)
    return candidates[0][2]


def _load_fasta_spike(path: Path) -> str:
    with path.open("r", encoding="utf-8") as handle:
        rec = next(SeqIO.parse(handle, "fasta"))
    raw = str(rec.seq).strip().upper()
    if len(raw) > 2500 and (
        sum(ch in "ACGTUNRYKMSWBDHV-" for ch in raw) / len(raw) > 0.99
    ):
        orf = extract_spike_orf_from_nt(raw)
        if orf is None:
            raise ValueError(f"Could not locate Spike ORF in nucleotide FASTA: {path}")
        return orf
    return raw


@dataclass(frozen=True)
class LocalSequenceEntry:
    sequence: str
    full_spike_or_fragment: str  # "full_spike" or "rbd_fragment"
    source_path: str
    accession_id: str


def build_local_sequence_library(raw_dir: Path) -> dict[str, LocalSequenceEntry]:
    """Index verified protein sequences already present under immutable data/raw/."""
    lib: dict[str, LocalSequenceEntry] = {}

    def register(key: str, entry: LocalSequenceEntry) -> None:
        lib[key] = entry
        lib[key.upper()] = entry

    # 1. Locked NCBI Anchor Spikes
    anchor_files = [
        ("SARS-CoV-2", "YP_009724390.1", "ANCHORS_20261225/ncbi/SARS2_Spike_YP_009724390.1.fasta"),
        ("SARS-CoV-1", "NP_828851.1", "ANCHORS_20261225/ncbi/SARS1_Spike_NP_828851.1.fasta"),
        ("MERS-CoV", "YP_009047204.1", "ANCHORS_20261225/ncbi/MERS_Spike_YP_009047204.1.fasta"),
        ("HCoV-NL63", "YP_003767.1", "ANCHORS_20261225/ncbi/NL63_Spike_YP_003767.1.fasta"),
        ("HCoV-229E", "NP_073551.1", "ANCHORS_20261225/ncbi/HCoV229E_Spike_NP_073551.1.fasta"),
        ("HKU4-1", "YP_001039953.1", "ANCHORS_20261225/ncbi/HKU4_Spike_YP_001039953.1.fasta"),
        ("HKU5-1", "YP_001039962.1", "ANCHORS_20261225/ncbi/HKU5_Spike_YP_001039962.1.fasta"),
        ("NeoCoV", "AGY29650.2", "ANCHORS_20261225/ncbi/NeoCoV_Spike_AGY29650.2.fasta"),
    ]
    for name, acc, rel in anchor_files:
        p = raw_dir / rel
        if p.exists():
            seq = _load_fasta_spike(p)
            ent = LocalSequenceEntry(seq, "full_spike", rel, acc)
            register(name, ent)
            register(acc, ent)
            register(acc.split(".")[0], ent)

    # 2. SRC-W01 master zip full-length Sarbecovirus Spikes (53 natural strains)
    w01_zip = raw_dir / "SRC-W01_20261225/SARSr-CoV_homolog_survey_master.zip"
    w01_member = "SARSr-CoV_homolog_survey-master/RBD_ASR/add_new_RBDs/add_more_new_RBDs/spike/spikes_aa_unaligned_v3.fasta"
    if w01_zip.exists():
        with zipfile.ZipFile(w01_zip) as zf:
            if w01_member in zf.namelist():
                txt = zf.read(w01_member).decode("utf-8")
                for rec in SeqIO.parse(io.StringIO(txt), "fasta"):
                    seq = str(rec.seq).strip().upper()
                    # IDs look like "WIV1_KF367457", "Khosta-2_MZ190138", "PRD-0038_726045"
                    rid = rec.id.strip()
                    parts = rid.rsplit("_", 1)
                    acc = parts[1] if len(parts) == 2 else rid
                    if acc == "726045":
                        acc = "MT726045"
                    elif acc == "NC014470":
                        acc = "NC_014470"
                    ent = LocalSequenceEntry(
                        seq, "full_spike", f"SRC-W01_20261225/SARSr-CoV_homolog_survey_master.zip::{w01_member}", acc
                    )
                    register(rid, ent)
                    register(parts[0], ent)
                    register(acc, ent)

    # 3. SRC-W04 Hu 2017 full genomes (translated Spike ORFs)
    w04_fas = raw_dir / "SRC-W04_20261225/ppat.1006698.s012.fas"
    if w04_fas.exists():
        for rec in SeqIO.parse(str(w04_fas), "fasta"):
            orf = extract_spike_orf_from_nt(str(rec.seq))
            if orf:
                short = rec.id.replace("Bat_SARSr-CoV_", "")
                ent = LocalSequenceEntry(
                    orf, "full_spike", "SRC-W04_20261225/ppat.1006698.s012.fas", short
                )
                register(f"W04:{short}", ent)

    # 4. SRC-W10 Chen 2025 BtHKU5-CoV-2-441 complete genome
    w10_fas = raw_dir / "SRC-W10_20261225/C_AA085194.1.fasta"
    if w10_fas.exists():
        seq = _load_fasta_spike(w10_fas)
        ent = LocalSequenceEntry(
            seq, "full_spike", "SRC-W10_20261225/C_AA085194.1.fasta", "C_AA085194.1"
        )
        register("BtHKU5-CoV-2-441", ent)
        register("C_AA085194.1", ent)

    # 5. SRC-W11 Catanzaro 2025 35 local NCBI FASTAs
    w11_dir = raw_dir / "SRC-W11_20261225"
    if w11_dir.exists():
        for fp in sorted(w11_dir.glob("*.fasta")):
            acc_full = fp.stem
            acc_base = acc_full.split(".")[0]
            seq = _load_fasta_spike(fp)
            ent = LocalSequenceEntry(
                seq, "full_spike", f"SRC-W11_20261225/{fp.name}", acc_full
            )
            register(f"W11:{acc_base}", ent)
            register(acc_full, ent)
            register(acc_base, ent)

    # 6. SRC-W12 Liu 2025 MOESM4_ESM.xlsx (152 full-length Spikes)
    w12_xlsx = raw_dir / "SRC-W12_20261225/41564_2025_2152_MOESM4_ESM.xlsx"
    if w12_xlsx.exists():
        wb = openpyxl.load_workbook(w12_xlsx, read_only=True, data_only=True)
        ws = wb["Supplementary_Table1"]
        for row in ws.iter_rows(min_row=2, values_only=True):
            if not row or not row[0] or not row[1]:
                continue
            label = str(row[0]).strip()
            seq = str(row[1]).strip().upper()
            m = re.match(r"^([A-Z]{2,3}_?[0-9]+(?:\.[0-9]+)?)", label)
            acc = m.group(1) if m else label
            ent = LocalSequenceEntry(
                seq,
                "full_spike",
                "SRC-W12_20261225/41564_2025_2152_MOESM4_ESM.xlsx::Supplementary_Table1",
                acc,
            )
            register(f"W12:{label}", ent)
            register(acc, ent)
            register(acc.split(".")[0], ent)
            if "_" in label:
                tail = label.split("_", 1)[1]
                if tail.startswith("1_"):
                    tail = tail[2:]
                register(f"W12:{tail}", ent)
        wb.close()

    # 7. SRC-W09 MERSr_phylo-main.zip extant Merbecovirus RBD fragments (for VsCoV-1 fallback)
    w09_zip = raw_dir / "SRC-W09_20261225/MERSr_phylo-main.zip"
    w09_member = "MERSr_phylo-main/RBD_ASR/parsed_sequences/AncMerbeco_MAP_alt_extant_seq_WT.fasta"
    if w09_zip.exists():
        with zipfile.ZipFile(w09_zip) as zf:
            if w09_member in zf.namelist():
                txt = zf.read(w09_member).decode("utf-8-sig")
                for rec in SeqIO.parse(io.StringIO(txt), "fasta"):
                    rid = rec.id.strip()
                    if rid.startswith("Anc"):
                        continue
                    seq = str(rec.seq).replace("-", "").strip().upper()
                    parts = rid.rsplit("_", 1)
                    acc = parts[1] if len(parts) == 2 else rid
                    ent = LocalSequenceEntry(
                        seq,
                        "rbd_fragment",
                        f"SRC-W09_20261225/MERSr_phylo-main.zip::{w09_member}",
                        acc,
                    )
                    register(f"W09_FRAG:{rid}", ent)
                    register(f"W09_FRAG:{parts[0]}", ent)
                    register(f"W09_FRAG:{acc}", ent)

    # 8. SRC-W05 & SRC-W06 public GenBank/NGDC full-genome FASTAs (v1.1, retrieved 2026-12-26)
    v1_1_public_fastas = [
        ("SRC-W05_20261226/MZ937000.1.fasta", "MZ937000.1", "BANAL-52"),
        ("SRC-W05_20261226/MZ937001.1.fasta", "MZ937001.1", "BANAL-103"),
        ("SRC-W05_20261226/MZ937003.2.fasta", "MZ937003.2", "BANAL-236"),
        ("SRC-W06_20261226/MT121216.1.fasta", "MT121216.1", "Pangolin-CoV-GD"),
        ("SRC-W06_20261226/MT072864.1.fasta", "MT072864.1", "Pangolin-CoV-GX"),
        ("SRC-W06_20261226/GWHBAUP01000000.fasta", "GWHBAUP01000000", "RaTG15"),
    ]
    for rel, acc, label in v1_1_public_fastas:
        fp = raw_dir / rel
        if fp.exists():
            seq = _load_fasta_spike(fp)
            ent = LocalSequenceEntry(seq, "full_spike", rel, acc)
            register(acc, ent)
            register(acc.split(".")[0], ent)
            register(label, ent)

    return lib


# ---------------------------------------------------------------------------
# Source-Specific Extractors (SRC-W01 .. SRC-W16)
# ---------------------------------------------------------------------------


def _sarbeco_anchor_for_name(name: str) -> tuple[str, str]:
    """Return (subgenus_or_clade, reference_anchor_id) for Sarbecovirus strains."""
    low = name.lower()
    if any(
        k in low
        for k in (
            "sars-cov-2",
            "sars2",
            "wuhan",
            "ratg13",
            "pangolin",
            "banal",
            "ratg15",
            "raccs203",
            "rmyn02",
        )
    ):
        return ("Sarbecovirus (Clade 1b)", "SARBECO_CLADE1B_SARS2")
    if any(k in low for k in ("bm48", "btky72", "khosta", "uganda", "rwanda", "pdf-2370", "prd-0038")):
        return ("Sarbecovirus (Clade 3)", "SARBECO_CLADE1A_SARS1")
    if any(
        k in low
        for k in (
            "sars-cov-1",
            "sars1",
            "sars-s",
            "wiv1",
            "wiv16",
            "rs7327",
            "lyra11",
            "rs4231",
            "shc014",
            "rs4084",
            "rs4874",
            "rs3367",
        )
    ):
        return ("Sarbecovirus (Clade 1a)", "SARBECO_CLADE1A_SARS1")
    return ("Sarbecovirus (Clade 2)", "SARBECO_CLADE1A_SARS1")


def extract_src_w01(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W01: Starr et al. (2022) Nature — Sarbecovirus RBD yeast-display survey."""
    doi = "10.1038/s41586-022-04464-z"
    url = "https://github.com/jbloomlab/SARSr-CoV_homolog_survey"
    base = raw_dir / "SRC-W01_20261225/github"

    with (base / "RBD_accessions.csv").open("r", encoding="utf-8-sig", newline="") as f:
        acc_rows = list(csv.DictReader(f))
    acc_by_id = {r["ID"].strip(): r for r in acc_rows}
    acc_by_acc = {r["accession"].strip(): r for r in acc_rows}

    with (base / "wt_variant_scores.csv").open("r", encoding="utf-8-sig", newline="") as f:
        score_rows = list(csv.DictReader(f))
    score_by_target = {r["target"].strip(): r for r in score_rows}

    # Build lookup of full-length spikes in W01 zip for exact substring verification
    w01_full_spikes: list[tuple[str, LocalSequenceEntry]] = []
    seen_seqs: set[str] = set()
    for key, ent in lib.items():
        if ent.full_spike_or_fragment == "full_spike" and ent.sequence not in seen_seqs:
            seen_seqs.add(ent.sequence)
            w01_full_spikes.append((key, ent))

    with (base / "RBD_sequence_set_annotated.csv").open(
        "r", encoding="utf-8-sig", newline=""
    ) as f:
        seq_rows = list(csv.DictReader(f))

    # Map annotated name -> wt_variant_scores target
    def match_score_target(ann_name: str) -> dict[str, str] | None:
        if ann_name in score_by_target:
            return score_by_target[ann_name]
        if ann_name.startswith("Pangolin_GD"):
            return score_by_target.get("GD-Pangolin")
        if ann_name.startswith("Pangolin_GX"):
            return score_by_target.get("GX-Pangolin")
        if "_EPI_ISL_" in ann_name:
            epi_stem = ann_name.split("_EPI_ISL_", 1)[0]
            if epi_stem in score_by_target:
                return score_by_target[epi_stem]
        # Strip trailing accession token (e.g., "WIV1_KF367457" -> "WIV1")
        stem = ann_name.rsplit("_", 1)[0]
        if stem in score_by_target:
            return score_by_target[stem]
        return None

    for row in seq_rows:
        ann_name = row["name"].strip()
        idx_str = row["index"].strip()
        rbd_frag = row["seq_wo_gaps"].strip().upper()

        if ann_name.startswith("Anc"):
            bundle.add_excluded(
                record_id=f"W01-ANC-{idx_str.zfill(2)}",
                source_id="SRC-W01",
                virus_name=ann_name,
                exclusion_rule_id="DEC-04",
                exclusion_reason="Ancestral reconstructed sarbecovirus RBD excluded from natural benchmark.",
                source_doi=doi,
            )
            continue

        # Parse accession & host metadata from RBD_accessions.csv
        acc_token = ann_name.rsplit("_", 1)[-1]
        if "EPI_ISL_" in ann_name:
            m = re.search(r"(EPI_ISL_\d+)", ann_name)
            acc_token = m.group(1) if m else acc_token
        elif ann_name == "Pangolin_GD-consensus_Lam2020":
            acc_token = "Lam_et_al_2020_consensus"

        meta = acc_by_acc.get(acc_token)
        if meta is None:
            stem = ann_name.rsplit("_", 1)[0]
            meta = acc_by_id.get(stem) or acc_by_id.get(stem.replace("HP03L", "HP03"))
        host_reported = meta["species"].strip() if meta else "UNKNOWN"
        if acc_token == "NC014470":
            acc_token = "NC_014470"

        if acc_token.startswith("EPI_ISL_"):
            repo = "GISAID"
            gov_status = "QUARANTINED"
            gov_reason = "DEC-10_gisaid_restricted_sequence_do_not_redistribute"
        elif acc_token == "Lam_et_al_2020_consensus":
            repo = "LITERATURE_CONSENSUS"
            gov_status = "REVIEW"
            gov_reason = "literature_consensus_construct_verify_single_accession"
        else:
            repo = "GenBank"
            gov_status = ""
            gov_reason = ""

        # Check exact substring presence in any verified full-length Spike on disk
        matched_full: LocalSequenceEntry | None = None
        for _, ent in w01_full_spikes:
            if rbd_frag in ent.sequence:
                matched_full = ent
                break

        clade, anchor_id = _sarbeco_anchor_for_name(ann_name)
        rec_id = f"W01-{idx_str.zfill(2)}-{_slug(ann_name)[:28]}"

        if matched_full is not None:
            mode = "full_spike"
            in_seq = matched_full.sequence
            ann_src = f"SRC-W01_construct_exact_substr_in_{matched_full.source_path}"
        else:
            mode = "rbd_fragment"
            in_seq = rbd_frag
            ann_src = "SRC-W01_github/RBD_sequence_set_annotated.csv"

        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W01",
            virus_name=ann_name,
            accession_id=acc_token,
            accession_repository=repo,
            taxonomy_genus="Betacoronavirus",
            subgenus_or_clade=clade,
            host_source_as_reported=host_reported,
            collection_year="UNKNOWN",
            publication_year="2022",
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment=mode,
            reference_anchor_id=anchor_id,
            annotation_source=ann_src,
            source_input_sequence=in_seq,
            source_doi=doi,
            source_url=url,
            record_status=gov_status,
            status_reason=gov_reason,
        )

        sc = match_score_target(ann_name)
        hu_val = sc.get("huACE2", "").strip() if sc else ""
        expr_val = sc.get("expression", "").strip() if sc else ""
        if hu_val in ("", "NA", "nan"):
            call = "NA"
            quant = "NA"
            note = f"No valid huACE2 titration fit (expression={expr_val or 'NA'}); kept NA per DEC-07."
        else:
            val_f = float(hu_val)
            quant = f"{val_f:.4f}"
            if val_f >= 6.0:
                call = "1"
            elif val_f <= 5.5:
                call = "0"
            else:
                call = "AMBIGUOUS"
            note = f"Yeast-display construct (SARS2 331-531 equivalent); expression={expr_val}; same_as={row.get('same_as','').strip()}"

        bundle.add_measurement(
            record_id=rec_id,
            source_id="SRC-W01",
            source_doi=doi,
            target_receptor="hACE2",
            assay_category="biochemical_binding",
            assay_method="yeast_display",
            construct_type="soluble_RBD",
            experimental_conditions="S. cerevisiae surface-displayed RBD titration with monomeric hACE2",
            quantitative_value=quant,
            unit="-log10(KD_app_M)",
            reported_call=call,
            threshold_as_reported="Assay LOD floor 5.0 (KD=1e-5 M); binders >=6.0, non-binders <=5.5 (observed gap 5.16 vs 6.67)",
            notes=note,
        )


def extract_src_w02(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W02: Letko, Marzi & Munster (2020) Nat Microbiol — BHK-hACE2/hDPP4 panel."""
    doi = "10.1038/s41564-020-0688-y"
    url = f"https://doi.org/{doi}"
    xlsx = raw_dir / "SRC-W02_20261225/41564_2020_688_MOESM6_ESM.xlsx"

    # Canonical accession & local-library key mapping for Letko's 29 + 2 viruses
    name_to_meta: dict[str, tuple[str, str, str]] = {
        # letko_name -> (lib_key, accession_id, host_as_reported)
        "BM48-31": ("BM48-31", "NC_014470", "Rhinolophus blasii"),
        "Rs4231": ("Rs4231", "KY417146", "Rhinolophus sinicus"),
        "Rs4084": ("Rs4084", "KY417144", "Rhinolophus sinicus"),
        "LYRa11": ("LYRa11", "KF569996", "Rhinolophus affinis"),
        "Rs7327": ("Rs7327", "KY417151", "Rhinolophus sinicus"),
        "Shaanxi2011": ("Shaanxi2011", "JX993987", "Rhinolophus pusillus"),
        "Yunnan2011": ("Yunnan2011", "JX993988", "Chaerephon plicata"),
        "YN2013": ("YN2013", "KJ473816", "Rhinolophus sinicus"),
        "Rf4092": ("Rf4092", "KY417145", "Rhinolophus ferrumequinum"),
        "ZXC21": ("ZXC21", "MG772934", "Rhinolophus sinicus"),
        "ZC45": ("ZC45", "MG772933", "Rhinolophus sinicus"),
        "JL2012": ("JL2012", "KJ473811", "Rhinolophus ferrumequinum"),
        "273-2005": ("273-2005", "DQ648856", "Rhinolophus ferrumequinum"),
        "Rf1": ("Rf1", "DQ412042", "Rhinolophus ferrumequinum"),
        "HeB2013": ("HeB2013", "KJ473812", "Rhinolophus ferrumequinum"),
        "As6526": ("As6526", "KY417142", "Aselliscus stoliczkanus"),
        "Rs4081": ("Rs4081", "KY417143", "Rhinolophus sinicus"),
        "Rs4237": ("Rs4237", "KY417147", "Rhinolophus sinicus"),
        "Rp3": ("Rp3", "DQ071615", "Rhinolophus pearsonii"),
        "279-2005": ("279-2005", "DQ648857", "Rhinolophus macrotis"),
        "Rs4247": ("Rs4247", "KY417148", "Rhinolophus sinicus"),
        "HuB2013": ("HuB2013", "KJ473814", "Rhinolophus sinicus"),
        "HKU3-8": ("HKU3-8", "GQ153543", "Rhinolophus sinicus"),
        "GX2013": ("GX2013", "KJ473815", "Rhinolophus sinicus"),
        "Longquan-140": ("Longquan-140", "KF294457", "Rhinolophus monoceros"),
        "HKU3-13": ("HKU3-13", "GQ153548", "Rhinolophus sinicus"),
        "SARS-S WT": ("SARS-CoV-1", "NP_828851.1", "Homo sapiens"),
        "SARS-S": ("SARS-CoV-1", "NP_828851.1", "Homo sapiens"),
        "WIV1": ("WIV1", "KF367457", "Rhinolophus sinicus"),
        "SHC014": ("RsSHC014", "KC881005", "Rhinolophus sinicus"),
        "Wuhan": ("SARS-CoV-2", "YP_009724390.1", "Homo sapiens"),
        "229E": ("HCoV-229E", "NP_073551.1", "Homo sapiens"),
    }

    wb = openpyxl.load_workbook(xlsx, data_only=True)
    ws3b = wb["3b"]
    rows3b = list(ws3b.iter_rows(values_only=True))

    created_recs: dict[str, str] = {}

    def ensure_seq(vname: str) -> str:
        clean_name = vname.strip()
        if clean_name == "SARS-S":
            clean_name = "SARS-S WT"
        if clean_name in created_recs:
            return created_recs[clean_name]
        lib_key, acc, host = name_to_meta[clean_name]
        ent = lib.get(lib_key) or lib.get(acc)
        if clean_name == "229E":
            genus, clade, anchor_id = "Alphacoronavirus", "Duvinacovirus (HCoV-229E)", "ALPHA_NL63"
        else:
            genus = "Betacoronavirus"
            clade, anchor_id = _sarbeco_anchor_for_name(lib_key)
        rec_id = f"W02-{_slug(clean_name)}"
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W02",
            virus_name=clean_name,
            accession_id=acc,
            accession_repository="GenBank" if not acc.startswith(("NP_", "YP_")) else "RefSeq",
            taxonomy_genus=genus,
            subgenus_or_clade=clade,
            host_source_as_reported=host,
            collection_year="UNKNOWN",
            publication_year="2020",
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment=ent.full_spike_or_fragment if ent else "full_spike",
            reference_anchor_id=anchor_id,
            annotation_source=ent.source_path if ent else "MISSING_LOCAL_SEQUENCE",
            source_input_sequence=ent.sequence if ent else "",
            source_doi=doi,
            source_url=url,
        )
        created_recs[clean_name] = rec_id
        return rec_id

    def classify_letko_fold(mean_val: float | None, empty_val: float | None) -> str:
        if mean_val is None:
            return "NA"
        base = max(empty_val or 1.0, 1.0)
        ratio = mean_val / base
        if mean_val >= 10.0 and ratio >= 3.0:
            return "1"
        if mean_val < 3.0 or ratio < 2.0:
            return "0"
        return "WEAK"

    # Sheet 3b: rows 5..33 (0-based 4..32) = 29 lineage B RBDs
    # Exact 0-based columns: col 2 = virus name; [3:6] = +trypsin reps 1-3; [9:12] = no trypsin reps 1-3
    for i in range(4, 33):
        r_ace = rows3b[i]
        r_dpp = rows3b[i + 70]
        r_emp = rows3b[i + 105]
        vname = str(r_ace[2]).strip()
        rec_id = ensure_seq(vname)
        construct = "full_length_spike" if vname == "SARS-S WT" else "chimeric_spike_RBD"

        emp_tryp = _safe_mean(r_emp[3:6])
        emp_notryp = _safe_mean(r_emp[9:12])

        for receptor, row_block in (("hACE2", r_ace), ("hDPP4", r_dpp)):
            for cond_label, vals, emp_bg in (
                ("BHK-21 transfected with human receptor; no trypsin (Fig 3b)", row_block[9:12], emp_notryp),
                ("BHK-21 transfected with human receptor; +trypsin (Fig 3b)", row_block[3:6], emp_tryp),
            ):
                mval = _safe_mean(vals)
                call = classify_letko_fold(mval, emp_bg)
                bundle.add_measurement(
                    record_id=rec_id,
                    source_id="SRC-W02",
                    source_doi=doi,
                    target_receptor=receptor,
                    assay_category="functional_entry",
                    assay_method="VSV_pseudotype",
                    construct_type=construct,
                    experimental_conditions=cond_label,
                    quantitative_value=f"{mval:.2f}" if mval is not None else "NA",
                    unit="fold_RLU_over_no_spike",
                    reported_call=call,
                    threshold_as_reported=">=10x no-spike & >=3x BHK-empty -> 1; <3x or <2x empty -> 0; intermediate -> WEAK",
                    notes=f"BHK-empty_mean={emp_bg:.2f}" if emp_bg is not None else "",
                )

    # Sheet 3d: Wuhan (SARS-CoV-2), WIV1, SHC014, SARS-S, 229E
    # Exact 0-based columns: col 2 = virus name; [3:6] = Rep1..Rep3
    ws3d = wb["3d"]
    rows3d = list(ws3d.iter_rows(values_only=True))
    # R5..R9 (0-based 4..8) = BHK-ACE2; R23..R27 (22..26) = BHK-DPP4; R32..R36 (31..35) = BHK-Empty
    for offset in range(5):
        r_ace = rows3d[4 + offset]
        r_dpp = rows3d[22 + offset]
        r_emp = rows3d[31 + offset]
        vname = str(r_ace[2]).strip()
        rec_id = ensure_seq(vname)
        construct = "full_length_spike" if vname in ("SARS-S", "229E") else "chimeric_spike_RBD"
        emp_m = _safe_mean(r_emp[3:6])
        for receptor, r_blk in (("hACE2", r_ace), ("hDPP4", r_dpp)):
            mval = _safe_mean(r_blk[3:6])
            # Use median alongside mean to avoid single-outlier false positives in 3d DPP4
            nums = [float(x) for x in r_blk[3:6] if x is not None]
            med = statistics.median(nums) if nums else None
            if receptor == "hDPP4" and med is not None and med < 5.0:
                call = "0" if (mval is not None and mval < 5.0) else "WEAK"
            else:
                call = classify_letko_fold(mval, emp_m)
            bundle.add_measurement(
                record_id=rec_id,
                source_id="SRC-W02",
                source_doi=doi,
                target_receptor=receptor,
                assay_category="functional_entry",
                assay_method="VSV_pseudotype",
                construct_type=construct,
                experimental_conditions="BHK-21 transfected with human receptor; no trypsin (Fig 3d)",
                quantitative_value=f"{mval:.2f}" if mval is not None else "NA",
                unit="fold_RLU_over_no_spike",
                reported_call=call,
                threshold_as_reported=">=10x no-spike & >=3x BHK-empty -> 1; <3x -> 0; intermediate -> WEAK",
                notes=f"median={med:.2f}; BHK-empty_mean={emp_m:.2f}" if (med is not None and emp_m is not None) else "",
            )
    wb.close()


def extract_src_w03(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W03: Seifert et al. (2022) PLOS Pathogens — Khosta-1/2 & Clade 3 panel."""
    doi = "10.1371/journal.ppat.1010828"
    url = f"https://doi.org/{doi}"
    xlsx = raw_dir / "SRC-W03_20261225/ppat.1010828.s001.xlsx"

    # Exact mappings from Seifert et al. 2022 Table 1
    strain_map: dict[str, tuple[str, str, str, str, str, str]] = {
        # label -> (canonical_name, lib_key, accession, genus, host, construct_type)
        "SARS1-S": ("SARS-CoV-1 Urbani", "SARS-CoV-1", "AY278741", "Betacoronavirus", "Homo sapiens", "full_length_spike"),
        "BM48-31 RBD": ("BM48-31", "BM48-31", "NC_014470", "Betacoronavirus", "Rhinolophus blasii", "chimeric_spike_RBD"),
        "BM48-31-S": ("BM48-31", "BM48-31", "NC_014470", "Betacoronavirus", "Rhinolophus blasii", "full_length_spike"),
        "Uganda RBD": ("Uganda (PDF-2370)", "PDF-2370", "MT726044", "Betacoronavirus", "Rhinolophus ferrumequinum", "chimeric_spike_RBD"),
        "Rwanda RBD": ("Rwanda (PRD-0038)", "PRD-0038", "MT726045", "Betacoronavirus", "Rhinolophus ferrumequinum", "chimeric_spike_RBD"),
        "Khosta 1 RBD": ("Khosta-1", "Khosta-1", "MZ190137", "Betacoronavirus", "Rhinolophus ferrumequinum", "chimeric_spike_RBD"),
        "Khosta 2 RBD": ("Khosta-2", "Khosta-2", "MZ190138", "Betacoronavirus", "Rhinolophus hipposideros", "chimeric_spike_RBD"),
        "RatG13 RBD": ("RaTG13", "RaTG13", "MN996532", "Betacoronavirus", "Rhinolophus affinis", "chimeric_spike_RBD"),
        "SARS2 RBD": ("SARS-CoV-2 Wuhan-Hu-1", "SARS-CoV-2", "MN908947", "Betacoronavirus", "Homo sapiens", "chimeric_spike_RBD"),
        "MERS-CoV-S": ("MERS-CoV", "MERS-CoV", "YP_009047204.1", "Betacoronavirus", "Homo sapiens", "full_length_spike"),
        "HCoV-229E-S": ("HCoV-229E", "HCoV-229E", "NP_073551.1", "Alphacoronavirus", "Homo sapiens", "full_length_spike"),
    }

    wb = openpyxl.load_workbook(xlsx, data_only=True)
    ws = wb["Figure 1E"]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()

    # Rows 2..12 = ACE2, Rows 26..36 = DPP4, Rows 38..48 = No rec (1-based)
    created: dict[str, str] = {}
    for idx in range(11):
        r_ace = rows[1 + idx]
        r_dpp = rows[25 + idx]
        r_no = rows[37 + idx]
        label = str(r_ace[1]).strip()
        if label not in strain_map:
            continue
        cname, lib_key, acc, genus, host, ctype = strain_map[label]
        if cname not in created:
            ent = lib.get(lib_key) or lib.get(acc)
            if genus == "Alphacoronavirus":
                clade, anchor_id = "Duvinacovirus (HCoV-229E)", "ALPHA_NL63"
            elif "MERS" in cname:
                clade, anchor_id = "Merbecovirus", "MERBECO_MERS"
            else:
                clade, anchor_id = _sarbeco_anchor_for_name(cname)
            rec_id = f"W03-{_slug(cname)}"
            bundle.add_sequence(
                record_id=rec_id,
                source_id="SRC-W03",
                virus_name=cname,
                accession_id=acc,
                accession_repository="RefSeq" if acc.startswith(("NP_", "YP_")) else "GenBank",
                taxonomy_genus=genus,
                subgenus_or_clade=clade,
                host_source_as_reported=host,
                collection_year="UNKNOWN",
                publication_year="2022",
                sequence_origin_type="natural_wildtype",
                is_sars2_variant=False,
                full_spike_or_fragment=ent.full_spike_or_fragment if ent else "full_spike",
                reference_anchor_id=anchor_id,
                annotation_source=ent.source_path if ent else "MISSING_LOCAL_SEQUENCE",
                source_input_sequence=ent.sequence if ent else "",
                source_doi=doi,
                source_url=url,
            )
            created[cname] = rec_id
        rec_id = created[cname]
        no_m = _safe_mean(r_no[2:6])

        for receptor, r_blk in (("hACE2", r_ace), ("hDPP4", r_dpp)):
            mval = _safe_mean(r_blk[2:6])
            ratio = (mval / max(no_m or 1.0, 1.0)) if mval is not None else None
            if mval is None:
                call = "NA"
            elif mval >= 10.0 and (ratio is None or ratio >= 5.0):
                call = "1"
            elif mval < 3.0:
                call = "0"
            else:
                call = "WEAK"
            bundle.add_measurement(
                record_id=rec_id,
                source_id="SRC-W03",
                source_doi=doi,
                target_receptor=receptor,
                assay_category="functional_entry",
                assay_method="VSV_pseudotype",
                construct_type=ctype,
                experimental_conditions=f"BHK-21 transfected with human receptor; untreated (Fig 1E, construct={label})",
                quantitative_value=f"{mval:.2f}" if mval is not None else "NA",
                unit="fold_RLU_over_no_spike",
                reported_call=call,
                threshold_as_reported=">=10x no-spike & >=5x no-receptor -> 1; <3x -> 0; intermediate -> WEAK",
                notes=f"no_receptor_mean={no_m:.2f}" if no_m is not None else "",
            )


def extract_src_w04(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W04: Hu et al. (2017) PLoS Pathogens — rescued bat SARSr-CoVs on HeLa-hACE2."""
    doi = "10.1371/journal.ppat.1006698"
    url = f"https://doi.org/{doi}"

    tested = [
        ("WIV1", "KF367457", "WIV1", "live_virus", "full_length_spike"),
        ("Rs4874", "KY417150", "W04:Rs4874", "live_virus", "full_length_spike"),
        ("Rs4231", "KY417146", "W04:Rs4231", "live_virus", "chimeric_spike_RBD"),
        ("Rs7327", "KY417151", "W04:Rs7327", "live_virus", "chimeric_spike_RBD"),
    ]
    for vname, acc, lib_key, method, ctype in tested:
        ent = lib.get(lib_key) or lib.get(vname)
        rec_id = f"W04-{_slug(vname)}"
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W04",
            virus_name=vname,
            accession_id=acc,
            accession_repository="GenBank",
            taxonomy_genus="Betacoronavirus",
            subgenus_or_clade="Sarbecovirus (Clade 1a)",
            host_source_as_reported="Rhinolophus sinicus",
            collection_year="UNKNOWN",
            publication_year="2017",
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment="full_spike",
            reference_anchor_id="SARBECO_CLADE1A_SARS1",
            annotation_source=ent.source_path if ent else "MISSING_LOCAL_SEQUENCE",
            source_input_sequence=ent.sequence if ent else "",
            source_doi=doi,
            source_url=url,
        )
        bundle.add_measurement(
            record_id=rec_id,
            source_id="SRC-W04",
            source_doi=doi,
            target_receptor="hACE2",
            assay_category="functional_entry",
            assay_method=method,
            construct_type=ctype,
            experimental_conditions="HeLa cells stably expressing hACE2 vs mock HeLa; MOI=1.0 (IFA + qRT-PCR)",
            quantitative_value="positive_replication",
            unit="qualitative_replication",
            reported_call="1",
            threshold_as_reported="Published positive viral replication in HeLa-hACE2 and absent in mock HeLa",
            notes="WIV1-backbone chimeric BAC clone for Rs4231/Rs7327; authentic isolate for Rs4874/WIV1.",
        )

    for unrescued in ("Rf4075", "Rs4081", "Rs4085", "Rs4235", "As6526", "Rp3"):
        bundle.add_excluded(
            record_id=f"W04-UNRESCUED-{unrescued}",
            source_id="SRC-W04",
            virus_name=unrescued,
            exclusion_rule_id="DEC-07",
            exclusion_reason="BAC clone failed to rescue in Vero E6; never directly measured for hACE2 binding/entry in Hu 2017.",
            source_doi=doi,
        )


def extract_src_w05(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W05: Temmam et al. (2022) Nature + Author Correction (BANAL Laotian CoVs)."""
    doi = "10.1038/s41586-022-04532-4"
    url = f"https://doi.org/{doi}"
    # Author Correction (10.1038/s41586-022-05048-7) verified: affiliation footnote only.
    banals = [
        ("BANAL-52", "MZ937000.1", "Rhinolophus malayanus", False),
        ("BANAL-103", "MZ937001.1", "Rhinolophus pusillus", False),
        ("BANAL-236", "MZ937003.2", "Rhinolophus marshalli", True),
    ]
    for vname, acc, host, has_entry in banals:
        ent = lib.get(acc) or lib.get(vname)
        rec_id = f"W05-{_slug(vname)}"
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W05",
            virus_name=vname,
            accession_id=acc,
            accession_repository="GenBank",
            taxonomy_genus="Betacoronavirus",
            subgenus_or_clade="Sarbecovirus (Clade 1b)",
            host_source_as_reported=host,
            collection_year="2020",
            publication_year="2022",
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment="full_spike",
            reference_anchor_id="SARBECO_CLADE1B_SARS2",
            annotation_source=ent.source_path if ent else "PENDING_NCBI_FASTA_FETCH",
            source_input_sequence=ent.sequence if ent else "",
            source_doi=doi,
            source_url=url,
            retrieval_date="2026-12-26" if ent else RETRIEVAL_DATE,
            record_status="" if ent else "REVIEW",
            status_reason="" if ent else "missing_local_sequence_file_pending_ncbi_fetch",
        )
        bundle.add_measurement(
            record_id=rec_id,
            source_id="SRC-W05",
            source_doi=doi,
            target_receptor="hACE2",
            assay_category="biochemical_binding",
            assay_method="BLI",
            construct_type="soluble_RBD",
            experimental_conditions="BLI binding of soluble RBD to hACE2 (HAL Fig 3A; BANAL-52/103 share identical RBD)",
            quantitative_value="low_nanomolar_comparable_to_SARS2",
            unit="qualitative_BLI_from_manuscript",
            reported_call="1",
            threshold_as_reported="Author-reported high-affinity hACE2 binding in low nanomolar range (Correction 10.1038/s41586-022-05048-7 verified affiliation-only)",
            notes="Exact numeric KD table pending published Nature source data (manual_download_required.csv).",
        )
        if has_entry:
            bundle.add_measurement(
                record_id=rec_id,
                source_id="SRC-W05",
                source_doi=doi,
                target_receptor="hACE2",
                assay_category="functional_entry",
                assay_method="lentivirus_pseudotype",
                construct_type="full_length_spike",
                experimental_conditions="HEK293T-hACE2 vs control HEK293T (19-aa CT truncation, Fig 4A)",
                quantitative_value="positive_hACE2_dependent_entry",
                unit="qualitative_entry",
                reported_call="1",
                threshold_as_reported="Author-reported hACE2-dependent lentivirus pseudotype entry",
                notes="Verified against HAL manuscript hal-03417488v1.",
            )

    for untested in (("BANAL-116", "MZ937002"), ("BANAL-247", "MZ937004")):
        bundle.add_excluded(
            record_id=f"W05-UNTESTED-{_slug(untested[0])}",
            source_id="SRC-W05",
            virus_name=untested[0],
            exclusion_rule_id="DEC-07",
            exclusion_reason="Genomic sequence reported in Temmam 2022 without direct hACE2 wet-lab assay.",
            source_doi=doi,
        )


def extract_src_w06(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W06: Guo et al. (2021) EMI & Yan et al. (2021) Nat Ecol Evol."""
    doi_guo = "10.1080/22221751.2021.1956373"
    url_guo = f"https://doi.org/{doi_guo}"

    guo_entries = [
        ("SARS-CoV-2", "MN996528", "GenBank", "SARS-CoV-2", "Homo sapiens", "UNKNOWN", "1", "1", "Strong BLI & VSV-pseudotype entry on hACE2."),
        ("SARS-CoV-1", "AY278488", "GenBank", "SARS-CoV-1", "Homo sapiens", "UNKNOWN", "1", "1", "Strong BLI & VSV-pseudotype entry on hACE2."),
        ("RaTG13", "MN996532", "GenBank", "RaTG13", "Rhinolophus affinis", "UNKNOWN", "WEAK", "WEAK", "Guo 2021 verbatim: very weak binding/usage on hACE2 relative to SARS-CoV-2."),
        ("Pangolin-CoV-GD", "MT121216.1", "GenBank", "MT121216.1", "Manis javanica", "UNKNOWN", "1", "1", "Guo 2021 verbatim: comparable hACE2 binding affinity to SARS-CoV-2 (GenBank MT121216.1)."),
        ("Pangolin-CoV-GX", "MT072864.1", "GenBank", "MT072864.1", "Manis javanica", "UNKNOWN", "1", "1", "Strong hACE2 binding/entry; GenBank MT072864.1 (distinct from GISAID EPI_ISL_410542)."),
        ("RaTG15", "GWHBAUP01000000", "NGDC_GWH", "GWHBAUP01000000", "Rhinolophus affinis", "2015", "0", "0", "Guo 2021 verbatim: sample 7909 (NGDC GWHBAUP01000000) binds R. affinis/pangolin ACE2 except for ACE2 from humans."),
    ]
    for vname, acc, repo, lib_key, host, coll_year, bli_call, psv_call, note in guo_entries:
        ent = lib.get(lib_key) if lib_key else None
        clade, anchor_id = _sarbeco_anchor_for_name(vname)
        rec_id = f"W06-GUO-{_slug(vname)}"
        is_v1_1_fetch = bool(ent and "20261226" in ent.source_path)
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W06",
            virus_name=vname,
            accession_id=acc,
            accession_repository=repo,
            taxonomy_genus="Betacoronavirus",
            subgenus_or_clade=clade,
            host_source_as_reported=host,
            collection_year=coll_year,
            publication_year="2021",
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment="full_spike",
            reference_anchor_id=anchor_id,
            annotation_source=ent.source_path if ent else "PENDING_EXTERNAL_FASTA_FETCH",
            source_input_sequence=ent.sequence if ent else "",
            source_doi=doi_guo,
            source_url=url_guo,
            retrieval_date="2026-12-26" if is_v1_1_fetch else RETRIEVAL_DATE,
            record_status="" if ent else "REVIEW",
            status_reason="" if ent else f"missing_local_sequence_file({repo}:{acc})",
        )
        bundle.add_measurement(
            record_id=rec_id,
            source_id="SRC-W06",
            source_doi=doi_guo,
            target_receptor="hACE2",
            assay_category="biochemical_binding",
            assay_method="BLI",
            construct_type="soluble_RBD",
            experimental_conditions="Octet RED BLI biotinylated RBD vs soluble hACE2 ectodomain (aa 19-615, Fig 3)",
            quantitative_value="reported_qualitative_from_PMC8344244",
            unit="qualitative_BLI",
            reported_call=bli_call,
            threshold_as_reported="Author-reported detectable vs no obvious binding to hACE2 (Fig 3)",
            notes=note,
        )
        bundle.add_measurement(
            record_id=rec_id,
            source_id="SRC-W06",
            source_doi=doi_guo,
            target_receptor="hACE2",
            assay_category="functional_entry",
            assay_method="VSV_pseudotype",
            construct_type="full_length_spike",
            experimental_conditions="HEK293T/17 transiently expressing hACE2 vs empty vector (Fig 3)",
            quantitative_value="reported_qualitative_from_PMC8344244",
            unit="qualitative_entry",
            reported_call=psv_call,
            threshold_as_reported="Author-reported VSV-S pseudotype entry in HEK293T-hACE2",
            notes=note,
        )

    # Yan et al. (2021) Nat Ecol Evol — hACE2 controls only (bat ACE2 orthologs excluded per DEC-07)
    doi_yan = "10.1038/s41559-021-01407-1"
    url_yan = f"https://doi.org/{doi_yan}"
    for vname, acc, lib_key in (
        ("SARS-CoV-2", "MN908947", "SARS-CoV-2"),
        ("SARS-CoV-1", "AY278554.2", "SARS-CoV-1"),
    ):
        ent = lib[lib_key]
        clade, anchor_id = _sarbeco_anchor_for_name(vname)
        rec_id = f"W06-YAN-{_slug(vname)}"
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W06",
            virus_name=vname,
            accession_id=acc,
            accession_repository="GenBank",
            taxonomy_genus="Betacoronavirus",
            subgenus_or_clade=clade,
            host_source_as_reported="Homo sapiens",
            collection_year="UNKNOWN",
            publication_year="2021",
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment="full_spike",
            reference_anchor_id=anchor_id,
            annotation_source=ent.source_path,
            source_input_sequence=ent.sequence,
            source_doi=doi_yan,
            source_url=url_yan,
        )
        bundle.add_measurement(
            record_id=rec_id,
            source_id="SRC-W06",
            source_doi=doi_yan,
            target_receptor="hACE2",
            assay_category="biochemical_binding",
            assay_method="flow_cytometry",
            construct_type="soluble_RBD",
            experimental_conditions="RBD-hFc binding to HEK293T-hACE2 cells (preprint Fig 2C-D)",
            quantitative_value="strong_positive",
            unit="qualitative_binding",
            reported_call="1",
            threshold_as_reported="Author-reported strong RBD-hFc binding on 293T-hACE2 vs mock",
            notes="Preprint fallback 2020.09.08.284737; bat ACE2 orthologs excluded per DEC-07.",
        )


def extract_src_w07(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W07: Landmark Sarbecovirus papers (Li 2003, Li 2005, Ge 2013, Lan 2020)."""
    landmarks = [
        (
            "W07-LI2003-SARS1",
            "SARS-CoV-1 (Tor2/Urbani)",
            "NP_828851.1",
            "RefSeq",
            "SARS-CoV-1",
            "Homo sapiens",
            "2003",
            "10.1038/nature02145",
            "biochemical_binding",
            "co_IP",
            "soluble_RBD",
            "S1-Ig co-immunoprecipitation with hACE2 on Vero E6 / 293T-hACE2",
            "positive_co_IP",
            "qualitative_binding",
        ),
        (
            "W07-LI2005-SARS1",
            "SARS-CoV-1 (Tor2, PDB 2AJF)",
            "NP_828851.1",
            "RefSeq",
            "SARS-CoV-1",
            "Homo sapiens",
            "2005",
            "10.1126/science.1116480",
            "biochemical_binding",
            "co_IP",
            "soluble_RBD",
            "Crystallized SARS-CoV-1 RBD (306-527) complex with hACE2 peptidase domain (PDB 2AJF)",
            "complex_resolved_2.9A",
            "structural_complex",
        ),
        (
            "W07-GE2013-WIV1",
            "Bat SL-CoV-WIV1",
            "KF367457",
            "GenBank",
            "WIV1",
            "Rhinolophus sinicus",
            "2013",
            "10.1038/nature12711",
            "functional_entry",
            "live_virus",
            "full_length_spike",
            "Authentic live WIV1 infection of HeLa cells expressing hACE2 vs mock HeLa",
            "positive_live_virus_entry",
            "qualitative_replication",
        ),
        (
            "W07-LAN2020-SARS2",
            "SARS-CoV-2 (Wuhan-Hu-1, PDB 6M0J)",
            "YP_009724390.1",
            "RefSeq",
            "SARS-CoV-2",
            "Homo sapiens",
            "2020",
            "10.1038/s41586-020-2180-5",
            "biochemical_binding",
            "SPR",
            "soluble_RBD",
            "Biacore SPR binding of SARS-CoV-2 RBD (319-541) to hACE2 peptidase domain (PDB 6M0J)",
            "15.2",
            "nM",
        ),
    ]
    for (
        rec_id,
        vname,
        acc,
        repo,
        lib_key,
        host,
        pub_year,
        doi,
        cat,
        method,
        ctype,
        cond,
        qval,
        unit,
    ) in landmarks:
        ent = lib[lib_key]
        clade, anchor_id = _sarbeco_anchor_for_name(lib_key)
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W07",
            virus_name=vname,
            accession_id=acc,
            accession_repository=repo,
            taxonomy_genus="Betacoronavirus",
            subgenus_or_clade=clade,
            host_source_as_reported=host,
            collection_year="UNKNOWN",
            publication_year=pub_year,
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment="full_spike",
            reference_anchor_id=anchor_id,
            annotation_source=ent.source_path,
            source_input_sequence=ent.sequence,
            source_doi=doi,
            source_url=f"https://doi.org/{doi}",
        )
        bundle.add_measurement(
            record_id=rec_id,
            source_id="SRC-W07",
            source_doi=doi,
            target_receptor="hACE2",
            assay_category=cat,
            assay_method=method,
            construct_type=ctype,
            experimental_conditions=cond,
            quantitative_value=qval,
            unit=unit,
            reported_call="1",
            threshold_as_reported="Landmark published positive hACE2 interaction",
            notes="Lan 2020 preprint cites 15.2 nM RBD-hACE2 affinity; published Nature PDF in manual_download_required.csv."
            if "LAN2020" in rec_id
            else "",
        )


def extract_src_w08(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W08: Ma et al. (2025) Cell — MOW15-22 and PnNL2018B on hACE2 & hDPP4."""
    doi = "10.1016/j.cell.2024.12.031"
    url = f"https://doi.org/{doi}"
    strains = [
        ("MOW15-22", "USL83011.1", "Pipistrellus nathusii", "2015"),
        ("PnNL2018B", "WDE20340.1", "Pipistrellus nathusii", "2018"),
    ]
    for vname, acc, host, cyear in strains:
        ent = lib[acc]
        rec_id = f"W08-{_slug(vname)}"
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W08",
            virus_name=vname,
            accession_id=acc,
            accession_repository="GenBank",
            taxonomy_genus="Betacoronavirus",
            subgenus_or_clade="Merbecovirus (MOW15-22 clade)",
            host_source_as_reported=host,
            collection_year=cyear,
            publication_year="2025",
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment="full_spike",
            reference_anchor_id="MERBECO_MERS",
            annotation_source=ent.source_path,
            source_input_sequence=ent.sequence,
            source_doi=doi,
            source_url=url,
        )
        for receptor in ("hACE2", "hDPP4"):
            bundle.add_measurement(
                record_id=rec_id,
                source_id="SRC-W08",
                source_doi=doi,
                target_receptor=receptor,
                assay_category="functional_entry",
                assay_method="VSV_pseudotype",
                construct_type="full_length_spike",
                experimental_conditions=f"HEK293T transiently expressing wild-type {receptor} (Fig 2B-E; PMC12360793)",
                quantitative_value="no_detectable_entry",
                unit="qualitative_entry",
                reported_call="0",
                threshold_as_reported="Ma 2025 verbatim: P.nat ACE2, but not hACE2, hDPP4, or P.nat DPP4 promoted pseudovirus entry",
                notes="Engineered hACE2-3M / N432C mutant receptor assays excluded per DEC-03.",
            )
            bundle.add_measurement(
                record_id=rec_id,
                source_id="SRC-W08",
                source_doi=doi,
                target_receptor=receptor,
                assay_category="biochemical_binding",
                assay_method="flow_cytometry",
                construct_type="soluble_RBD",
                experimental_conditions=f"RBD-hFc / S1-hFc binding to HEK293T expressing wild-type {receptor} (Fig 2B-E)",
                quantitative_value="no_detectable_binding",
                unit="qualitative_binding",
                reported_call="0",
                threshold_as_reported="Ma 2025 verbatim: no detectable RBD/S1 binding to wild-type hACE2 or hDPP4",
                notes="PDB structural cross-check: 9C6O (MOW15-22), 9DAK (PnNL2018B).",
            )


def extract_src_w09(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W09: Park et al. (2025) Cell — HKU5 wild-type hACE2 negative controls & DEC-04 ASR exclusions."""
    doi = "10.1016/j.cell.2024.12.032"
    url = f"https://doi.org/{doi}"

    # Log all 52 ancestral reconstructed RBDs in MERSr_phylo-main.zip under DEC-04
    w09_zip = raw_dir / "SRC-W09_20261225/MERSr_phylo-main.zip"
    w09_member = "MERSr_phylo-main/RBD_ASR/parsed_sequences/AncMerbeco_MAP_alt_extant_seq_WT.fasta"
    if w09_zip.exists():
        with zipfile.ZipFile(w09_zip) as zf:
            if w09_member in zf.namelist():
                txt = zf.read(w09_member).decode("utf-8-sig")
                for idx, rec in enumerate(SeqIO.parse(io.StringIO(txt), "fasta"), 1):
                    rid = rec.id.strip()
                    if rid.startswith("Anc"):
                        bundle.add_excluded(
                            record_id=f"W09-ANC-{idx:03d}",
                            source_id="SRC-W09",
                            virus_name=rid,
                            exclusion_rule_id="DEC-04",
                            exclusion_reason="Ancestral reconstructed Merbecovirus RBD in Park 2025 MERSr_phylo excluded from natural benchmark.",
                            source_doi=doi,
                        )

    bundle.add_excluded(
        record_id="W09-ENG-HKU5-MUTANTS",
        source_id="SRC-W09",
        virus_name="HKU5 engineered hACE2-adapting mutants (Park 2025)",
        exclusion_rule_id="DEC-04",
        exclusion_reason="Engineered HKU5 point mutants designed to gain hACE2 binding excluded from natural benchmark.",
        source_doi=doi,
    )

    # Wild-type HKU5-1 and HKU5-19s evaluated against wild-type hACE2
    for vname, acc, lib_key, note in (
        (
            "HKU5-1",
            "YP_001039962.1",
            "HKU5-1",
            "Wild-type HKU5-1 RBD lacks detectable/efficient binding to wild-type hACE2 (Park 2025 Fig 3).",
        ),
        (
            "HKU5-19s",
            "AGP04932.1",
            "AGP04932.1",
            "Wild-type HKU5-19s RBD (PDB 9D32) lacks efficient wild-type hACE2 binding/entry without engineered mutations.",
        ),
    ):
        ent = lib[lib_key]
        rec_id = f"W09-{_slug(vname)}"
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W09",
            virus_name=vname,
            accession_id=acc,
            accession_repository="RefSeq" if acc.startswith("YP_") else "GenBank",
            taxonomy_genus="Betacoronavirus",
            subgenus_or_clade="Merbecovirus (HKU5 lineage 1)",
            host_source_as_reported="Pipistrellus abramus",
            collection_year="UNKNOWN",
            publication_year="2025",
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment="full_spike",
            reference_anchor_id="MERBECO_MERS",
            annotation_source=ent.source_path,
            source_input_sequence=ent.sequence,
            source_doi=doi,
            source_url=url,
        )
        bundle.add_measurement(
            record_id=rec_id,
            source_id="SRC-W09",
            source_doi=doi,
            target_receptor="hACE2",
            assay_category="biochemical_binding",
            assay_method="BLI",
            construct_type="soluble_RBD",
            experimental_conditions="Wild-type HKU5 RBD vs wild-type hACE2 ectodomain (Park 2025 Fig 3)",
            quantitative_value="no_detectable_wt_binding",
            unit="qualitative_BLI",
            reported_call="0",
            threshold_as_reported="Park 2025 verbatim: lack of efficient hACE2 binding / no detectable wild-type hACE2 binding",
            notes=note,
        )


def extract_src_w10(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W10: Chen et al. (2025) Cell — BtHKU5-CoV-2-441 hACE2 usage & Fig 2 controls."""
    doi = "10.1016/j.cell.2025.01.042"
    url = f"https://doi.org/{doi}"

    # 1. BtHKU5-CoV-2-441 (C_AA085194.1, PDB 9JJ6)
    ent_441 = lib["C_AA085194.1"]
    rec_441 = "W10-BtHKU5-CoV-2-441"
    bundle.add_sequence(
        record_id=rec_441,
        source_id="SRC-W10",
        virus_name="BtHKU5-CoV-2-441",
        accession_id="C_AA085194.1",
        accession_repository="GenBase",
        taxonomy_genus="Betacoronavirus",
        subgenus_or_clade="Merbecovirus (HKU5 lineage 2)",
        host_source_as_reported="Pipistrellus spp.",
        collection_year="UNKNOWN",
        publication_year="2025",
        sequence_origin_type="natural_wildtype",
        is_sars2_variant=False,
        full_spike_or_fragment="full_spike",
        reference_anchor_id="MERBECO_MERS",
        annotation_source=ent_441.source_path,
        source_input_sequence=ent_441.sequence,
        source_doi=doi,
        source_url=url,
    )
    bundle.add_measurement(
        record_id=rec_441,
        source_id="SRC-W10",
        source_doi=doi,
        target_receptor="hACE2",
        assay_category="functional_entry",
        assay_method="VSV_pseudotype",
        construct_type="full_length_spike",
        experimental_conditions="HEK293 transiently expressing hACE2; with trypsin treatment (Fig 2A)",
        quantitative_value="positive_efficient_entry",
        unit="qualitative_entry",
        reported_call="1",
        threshold_as_reported="Chen 2025 verbatim: HEK293-hACE2 supported efficient BtHKU5-CoV-2-441 pseudovirus entry",
        notes="Confirmed with authentic isolated virus infection of hACE2-expressing human cells and organoids.",
    )
    bundle.add_measurement(
        record_id=rec_441,
        source_id="SRC-W10",
        source_doi=doi,
        target_receptor="hACE2",
        assay_category="biochemical_binding",
        assay_method="BLI",
        construct_type="soluble_RBD",
        experimental_conditions="BtHKU5-CoV-2-441 RBD binding to human ACE2 (Fig 3A; cryo-EM PDB 9JJ6)",
        quantitative_value="6.55e-6",
        unit="M",
        reported_call="1",
        threshold_as_reported="Chen 2025 Fig 3A: KD = 6.55 x 10^-6 M (6.55 uM)",
        notes="Cryo-EM complex resolved at 2.90 A (PDB 9JJ6 / EMD-61517).",
    )
    bundle.add_measurement(
        record_id=rec_441,
        source_id="SRC-W10",
        source_doi=doi,
        target_receptor="hDPP4",
        assay_category="functional_entry",
        assay_method="VSV_pseudotype",
        construct_type="full_length_spike",
        experimental_conditions="HEK293 transiently expressing hDPP4; with trypsin treatment (Fig 2A)",
        quantitative_value="no_entry",
        unit="qualitative_entry",
        reported_call="0",
        threshold_as_reported="Chen 2025 Fig 2A: BtHKU5-CoV-2-441 uses hACE2, not hDPP4/hAPN/hCEACAM1",
        notes="",
    )

    # 2. Fig 2B-D panel controls (HKU5-CoV-1, MERS-CoV, SARS-CoV-1)
    controls = [
        ("HKU5-CoV-1", "YP_001039962.1", "RefSeq", "HKU5-1", "Merbecovirus (HKU5 lineage 1)", "MERBECO_MERS", "Pipistrellus abramus", "0", "0", "Fig 2B"),
        ("MERS-CoV", "YP_009047204.1", "RefSeq", "MERS-CoV", "Merbecovirus", "MERBECO_MERS", "Homo sapiens", "0", "1", "Fig 2C"),
        ("SARS-CoV-1", "NP_828851.1", "RefSeq", "SARS-CoV-1", "Sarbecovirus (Clade 1a)", "SARBECO_CLADE1A_SARS1", "Homo sapiens", "1", "0", "Fig 2D"),
    ]
    for vname, acc, repo, lib_key, clade, anchor_id, host, ace2_c, dpp4_c, fig in controls:
        ent = lib[lib_key]
        rec_id = f"W10-{_slug(vname)}"
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W10",
            virus_name=vname,
            accession_id=acc,
            accession_repository=repo,
            taxonomy_genus="Betacoronavirus",
            subgenus_or_clade=clade,
            host_source_as_reported=host,
            collection_year="UNKNOWN",
            publication_year="2025",
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment="full_spike",
            reference_anchor_id=anchor_id,
            annotation_source=ent.source_path,
            source_input_sequence=ent.sequence,
            source_doi=doi,
            source_url=url,
        )
        for rec_t, call in (("hACE2", ace2_c), ("hDPP4", dpp4_c)):
            bundle.add_measurement(
                record_id=rec_id,
                source_id="SRC-W10",
                source_doi=doi,
                target_receptor=rec_t,
                assay_category="functional_entry",
                assay_method="VSV_pseudotype",
                construct_type="full_length_spike",
                experimental_conditions=f"HEK293 transiently expressing {rec_t}; trypsin treatment ({fig})",
                quantitative_value="positive_control" if call == "1" else "no_entry",
                unit="qualitative_entry",
                reported_call=call,
                threshold_as_reported=f"Chen 2025 {fig} four-receptor human panel (hACE2, hDPP4, hAPN, hCEACAM1)",
                notes="",
            )


def extract_src_w11(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W11: Catanzaro et al. (2025) Nat Commun (CC BY-NC-ND 4.0).

    Per DEC-10, extracts factual measurements + DOI + public NCBI FASTAs only.
    """
    doi = "10.1038/s41467-025-60286-3"
    url = f"https://doi.org/{doi}"
    xlsx = raw_dir / "SRC-W11_20261225/41467_2025_60286_MOESM4_ESM.xlsx"

    # Exact Table 1 mapping (35 Merbecoviruses + 2 human controls in FIGURE 2F)
    panel_meta: dict[str, tuple[str, str, str, str, str]] = {
        # fig2f_name -> (acc_base, lib_key, genus, clade, host)
        "MERS-CoV": ("JX869059.1", "W11:JX869059", "Betacoronavirus", "Merbecovirus (Clade 1)", "Homo sapiens"),
        "PDF2180": ("KX574227.1", "W11:KX574227", "Betacoronavirus", "Merbecovirus (Clade 3)", "Pipistrellus hesperidus"),
        "HKU4-SM3A": ("MW218395.1", "W11:MW218395", "Betacoronavirus", "Merbecovirus (Clade 1)", "Tylonycteris pachypus"),
        "Bt-CoV-SC2013": ("KJ473821.1", "W11:KJ473821", "Betacoronavirus", "Merbecovirus (Clade 2)", "Vespertilio superans"),
        "ErinCoV-11-19": ("MW246799.1", "W11:MW246799", "Betacoronavirus", "Merbecovirus (Clade 4)", "Erinaceus europaeus"),
        "HeB-MO1": ("OM451213.1", "W11:OM451213", "Betacoronavirus", "Merbecovirus (Clade 4)", "Erinaceus amurensis"),
        "ErinCoV-15-19": ("MW246802.1", "W11:MW246802", "Betacoronavirus", "Merbecovirus (Clade 4)", "Erinaceus europaeus"),
        "ErinCoV-12-19": ("MW246800.1", "W11:MW246800", "Betacoronavirus", "Merbecovirus (Clade 4)", "Erinaceus europaeus"),
        "ErinCoV-17-18": ("MW246798.1", "W11:MW246798", "Betacoronavirus", "Merbecovirus (Clade 4)", "Erinaceus europaeus"),
        "ErinCoV-1-18": ("MW246797.1", "W11:MW246797", "Betacoronavirus", "Merbecovirus (Clade 4)", "Erinaceus europaeus"),
        "ErinCoV-19-18": ("MW246796.1", "W11:MW246796", "Betacoronavirus", "Merbecovirus (Clade 4)", "Erinaceus europaeus"),
        "ErinCoV-88-1-18": ("MW246795.1", "W11:MW246795", "Betacoronavirus", "Merbecovirus (Clade 4)", "Erinaceus europaeus"),
        "PML-PHE1-2011": ("KC869678.1", "W11:KC869678", "Betacoronavirus", "Merbecovirus (Clade 3)", "Neoromicia capensis"),
        "PKhuli-2011": ("MG596803.1", "W11:MG596803", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus kuhlii"),
        "HSavi-2011": ("MG596802.1", "W11:MG596802", "Betacoronavirus", "Merbecovirus (Clade 2)", "Hypsugo savii"),
        "HKU5-1-LMH03f": ("NC_009020.1", "W11:NC009020", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "HKU5-32s": ("AGP04942.1", "W11:AGP04942", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "HKU5-31s": ("AGP04941.1", "W11:AGP04941", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "HKU5-30s": ("AGP04940.1", "W11:AGP04940", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "HKU5-21s": ("AGP04934.1", "W11:AGP04934", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "HKU5-19s": ("AGP04932.1", "W11:AGP04932", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "HKU5-22s": ("AGP04935.1", "W11:AGP04935", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "HKU5-33s": ("KC522104.1", "W11:KC522104", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "HKU5-28s": ("AGP04939.1", "W11:AGP04939", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "HKU5-20s": ("AGP04933.1", "W11:AGP04933", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "HKU5-17s": ("AGP04930.1", "W11:AGP04930", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "HKU5-27s": ("AGP04938.1", "W11:AGP04938", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "HKU5-24s": ("AGP04936.1", "W11:AGP04936", "Betacoronavirus", "Merbecovirus (Clade 2)", "Pipistrellus abramus"),
        "NL13845": ("MG021451.1", "W11:MG021451", "Betacoronavirus", "Merbecovirus (Clade 1)", "Tylonycteris pachypus"),
        "Bt-CoV 422": ("MG021452.1", "W11:MG021452", "Betacoronavirus", "Merbecovirus (Clade 1)", "Tylonycteris pachypus"),
        "HKU4-10s": ("AGP04924.1", "W11:AGP04924", "Betacoronavirus", "Merbecovirus (Clade 1)", "Tylonycteris pachypus"),
        "HKU4-3s": ("AGP04917.1", "W11:AGP04917", "Betacoronavirus", "Merbecovirus (Clade 1)", "Tylonycteris pachypus"),
        "HKU4-2s": ("AGP04916.1", "W11:AGP04916", "Betacoronavirus", "Merbecovirus (Clade 1)", "Tylonycteris pachypus"),
        "MjHKU4r-CoV-1": ("OQ786862.1", "W11:OQ786862", "Betacoronavirus", "Merbecovirus (Clade 1)", "Manis javanica"),
        "HKU4-1-B04f": ("NC_009019.1", "W11:NC009019", "Betacoronavirus", "Merbecovirus (Clade 1)", "Tylonycteris pachypus"),
        "229E": ("NP_073551.1", "HCoV-229E", "Alphacoronavirus", "Duvinacovirus (HCoV-229E)", "Homo sapiens"),
        "SARS2": ("YP_009724390.1", "SARS-CoV-2", "Betacoronavirus", "Sarbecovirus (Clade 1b)", "Homo sapiens"),
    }

    wb = openpyxl.load_workbook(xlsx, data_only=True)
    ws = wb["FIGURE 2F"]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()

    # Rows 4..40 (0-based 3..39) = UNTREATED; Rows 46..82 (0-based 45..81) = TRYPSIN
    # Columns: 2..5 = hDPP4, 8..11 = hACE2, 14..17 = hAPN, 38..41 = NO RECEPTOR
    for idx in range(37):
        ru = rows[3 + idx]
        rt = rows[45 + idx]
        vname = str(ru[1]).strip()
        if vname not in panel_meta:
            continue
        acc, lib_key, genus, clade, host = panel_meta[vname]
        ent = lib[lib_key]
        if genus == "Alphacoronavirus":
            anchor_id = "ALPHA_NL63"
        elif "Sarbecovirus" in clade:
            anchor_id = "SARBECO_CLADE1B_SARS2"
        else:
            anchor_id = "MERBECO_MERS"

        rec_id = f"W11-{_slug(vname)}"
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W11",
            virus_name=vname,
            accession_id=acc,
            accession_repository="RefSeq" if acc.startswith(("NC_", "NP_", "YP_")) else "GenBank",
            taxonomy_genus=genus,
            subgenus_or_clade=clade,
            host_source_as_reported=host,
            collection_year="UNKNOWN",
            publication_year="2025",
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment="full_spike",
            reference_anchor_id=anchor_id,
            annotation_source=ent.source_path,
            source_input_sequence=ent.sequence,
            source_doi=doi,
            source_url=url,
        )

        construct = "full_length_spike" if vname in ("MERS-CoV", "229E", "SARS2") else "chimeric_spike_RBD"
        no_rec_u = _safe_mean(ru[38:42])
        no_rec_t = _safe_mean(rt[38:42])
        apn_t = _safe_mean(rt[14:18])

        # Untreated hDPP4 & hACE2
        for receptor, vals in (("hDPP4", ru[2:6]), ("hACE2", ru[8:12])):
            mval = _safe_mean(vals)
            ratio = mval / max(no_rec_u or 1.0, 1.0) if mval is not None else None
            if mval is None:
                call = "NA"
            elif mval >= 10.0 and (ratio is None or ratio >= 5.0):
                call = "1"
            elif mval < 5.0 or (ratio is not None and ratio < 2.0):
                call = "0"
            else:
                call = "WEAK"
            bundle.add_measurement(
                record_id=rec_id,
                source_id="SRC-W11",
                source_doi=doi,
                target_receptor=receptor,
                assay_category="functional_entry",
                assay_method="VSV_pseudotype",
                construct_type=construct,
                experimental_conditions=f"HEK293T stably transduced with {receptor}; untreated (Fig 2F)",
                quantitative_value=f"{mval:.2f}" if mval is not None else "NA",
                unit="fold_RLU_over_no_spike",
                reported_call=call,
                threshold_as_reported="Catanzaro 2025: <10-fold borderline; >=10x & >=5x no-receptor -> 1; <5x or <2x no-rec -> 0; else WEAK",
                notes=f"no_receptor_untreated={no_rec_u:.2f}" if no_rec_u is not None else "",
            )

        # Trypsin (100 ug/mL) hDPP4 & hACE2 — guard against endogenous 293T background!
        for receptor, vals in (("hDPP4", rt[2:6]), ("hACE2", rt[8:12])):
            mval = _safe_mean(vals)
            ratio = mval / max(no_rec_t or 1.0, 1.0) if mval is not None else None
            # Per Catanzaro 2025: trypsin increases entry in untransduced 293T for MERS-CoV, SARS2, MjHKU4r
            if mval is None:
                call = "NA"
                note_extra = ""
            elif (no_rec_t is not None and no_rec_t >= 25.0) and (
                (receptor == "hACE2" and vname in ("MERS-CoV", "MjHKU4r-CoV-1"))
                or (receptor == "hDPP4" and vname == "SARS2")
            ):
                call = "NA"
                note_extra = f"Confounded by endogenous 293T receptor under trypsin (no_rec_tryp={no_rec_t:.2f}, apn_tryp={apn_t:.2f}); kept NA per Catanzaro text."
            elif mval >= 10.0 and (ratio is None or ratio >= 5.0):
                call = "1"
                note_extra = f"no_rec_tryp={no_rec_t:.2f}"
            elif mval < 5.0 or (ratio is not None and ratio < 2.0):
                call = "0"
                note_extra = f"no_rec_tryp={no_rec_t:.2f}"
            else:
                call = "WEAK"
                note_extra = f"no_rec_tryp={no_rec_t:.2f}"
            bundle.add_measurement(
                record_id=rec_id,
                source_id="SRC-W11",
                source_doi=doi,
                target_receptor=receptor,
                assay_category="functional_entry",
                assay_method="VSV_pseudotype",
                construct_type=construct,
                experimental_conditions=f"HEK293T stably transduced with {receptor}; +100 ug/mL trypsin (Fig 2F)",
                quantitative_value=f"{mval:.2f}" if mval is not None else "NA",
                unit="fold_RLU_over_no_spike",
                reported_call=call,
                threshold_as_reported="Catanzaro 2025: <10-fold borderline; endogenous 293T trypsin background >=25x guarded",
                notes=note_extra,
            )


def extract_src_w12(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W12: Liu et al. (2025) Nat Microbiol (CC BY-NC-ND 4.0) — HKU25 clade panel."""
    doi = "10.1038/s41564-025-02152-y"
    url = f"https://doi.org/{doi}"
    xlsx7 = raw_dir / "SRC-W12_20261225/41564_2025_2152_MOESM7_ESM.xlsx"

    hku25_meta: dict[str, tuple[str, str, str]] = {
        # strain -> (accession, lib_key, host)
        "HKU25-305": ("ASL68941.1", "W12:HKU25-305", "Hypsugo pulveratus"),
        "EjCoV-3": ("BDD37132.1", "W12:EjCoV-3", "Eptesicus japonensis"),
        "SC2013": ("AHY61337.1", "W12:SC2013", "Vespertilio superans"),
        "HsItaly2011": ("AUM60014.1", "W12:HsItaly2011", "Hypsugo savii"),
        "VsCoV-a7": ("BDI08829.1", "W12:VsCoV-a7", "Vespertilio sinensis"),
        "VmSL2020": ("USF97409.1", "W12:VmSL2020", "Vespertilio murinus"),
        "VsCoV-1": ("LC469308", "W09_FRAG:VsCoV1", "Vespertilio sinensis"),
        "PaGB01": ("WDQ26963.1", "W12:PaGB01", "Plecotus auritus"),
        "HKU25-462": ("ASL68953.1", "W12:HKU25-462", "Hypsugo pulveratus"),
    }

    rec_ids: dict[str, str] = {}
    for vname, (acc, lib_key, host) in hku25_meta.items():
        ent = lib[lib_key]
        rec_id = f"W12-{_slug(vname)}"
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W12",
            virus_name=vname,
            accession_id=acc,
            accession_repository="GenBank",
            taxonomy_genus="Betacoronavirus",
            subgenus_or_clade="Merbecovirus (HKU25 clade)",
            host_source_as_reported=host,
            collection_year="UNKNOWN",
            publication_year="2025",
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment=ent.full_spike_or_fragment,
            reference_anchor_id="MERBECO_MERS",
            annotation_source=ent.source_path,
            source_input_sequence=ent.sequence,
            source_doi=doi,
            source_url=url,
        )
        rec_ids[vname] = rec_id

    wb = openpyxl.load_workbook(xlsx7, data_only=True)
    for sheet_name, h_col, v_col, r_start in (("Fig_2a", 178, 181, 3), ("Fig_2b", 175, 178, 2)):
        ws = wb[sheet_name]
        rows = list(ws.iter_rows(values_only=True))
        for r in rows[r_start : r_start + 8]:
            vname = str(r[0]).strip()
            if vname not in rec_ids:
                continue
            hm = _safe_mean(r[h_col : h_col + 3])
            vm = _safe_mean(r[v_col : v_col + 3])
            fold = (hm / vm) if (hm is not None and vm and vm > 0) else None
            # Liu 2025 verbatim: "EjCoV-3 ... was the only HKU25 clade coronavirus capable of utilizing hACE2 for entry"
            if fold is None:
                call = "NA"
            elif fold >= 10.0:
                call = "1"
            elif fold < 3.5:
                call = "0"
            else:
                call = "WEAK"
            bundle.add_measurement(
                record_id=rec_ids[vname],
                source_id="SRC-W12",
                source_doi=doi,
                target_receptor="hACE2",
                assay_category="functional_entry",
                assay_method="VSV_pseudotype",
                construct_type="full_length_spike",
                experimental_conditions=f"HEK293T transiently expressing hACE2 vs Vector ({sheet_name} PSV entry panel)",
                quantitative_value=f"{fold:.2f}" if fold is not None else "NA",
                unit="fold_RLU_over_Vector",
                reported_call=call,
                threshold_as_reported=">=10x Vector -> 1 (EjCoV-3 only per Liu 2025 text); <3.5x Vector -> 0",
                notes=f"human_RLU={hm:.1f}; vector_RLU={vm:.1f}" if (hm is not None and vm is not None) else "",
            )
    wb.close()

    # Fig 2g BLI: no binding of dimeric hACE2 ectodomain detected for HsItaly2011, VsCoV-a7, HKU25-462, EjCoV-3
    for vname in ("HsItaly2011", "VsCoV-a7", "HKU25-462", "EjCoV-3"):
        bundle.add_measurement(
            record_id=rec_ids[vname],
            source_id="SRC-W12",
            source_doi=doi,
            target_receptor="hACE2",
            assay_category="biochemical_binding",
            assay_method="BLI",
            construct_type="soluble_RBD",
            experimental_conditions="Octet Red96 BLI immobilized RBD vs soluble dimeric hACE2 ectodomain (Fig 2g)",
            quantitative_value="no_detectable_binding",
            unit="qualitative_BLI",
            reported_call="0",
            threshold_as_reported="Liu 2025 verbatim: No binding of the dimeric hACE2 ectodomain to these RBDs was detected (Fig 2g)",
            notes="Note: EjCoV-3 shows functional entry (Fig 2a/2b) despite no detectable BLI binding -> surfaces assay divergence under DEC-07.",
        )

    # Extended Data Fig 3c: no detectable binding to hDPP4
    for vname in ("HKU25-305", "EjCoV-3", "SC2013", "HsItaly2011", "VsCoV-a7", "HKU25-462"):
        bundle.add_measurement(
            record_id=rec_ids[vname],
            source_id="SRC-W12",
            source_doi=doi,
            target_receptor="hDPP4",
            assay_category="biochemical_binding",
            assay_method="flow_cytometry",
            construct_type="soluble_RBD",
            experimental_conditions="RBD-hFc binding to HEK293T expressing hDPP4 (Extended Data Fig 3c)",
            quantitative_value="no_detectable_binding",
            unit="qualitative_flow_cytometry",
            reported_call="0",
            threshold_as_reported="Liu 2025 verbatim: no binding to hDPP4 (ED Fig 3c), contradicting prior report",
            notes="Engineered hACE2 mutant chimeras (ED Fig 7) excluded per DEC-03.",
        )


def extract_src_w13(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W13: Xiong et al. (2022) Nature — NeoCoV & PDF-2180 Merbecovirus panel."""
    doi = "10.1038/s41586-022-05513-3"
    url = f"https://doi.org/{doi}"

    # Explicitly log NeoCoV T510F engineered mutant exclusion (DEC-04)
    bundle.add_excluded(
        record_id="W13-ENG-NeoCoV-T510F",
        source_id="SRC-W13",
        virus_name="NeoCoV T510F (engineered mutant, MOESM12)",
        exclusion_rule_id="DEC-04",
        exclusion_reason="Engineered single-point mutant NeoCoV T510F excluded from natural benchmark.",
        source_doi=doi,
    )

    strain_meta: dict[str, tuple[str, str, str, str]] = {
        "MERS-CoV": ("YP_009047204.1", "MERS-CoV", "Merbecovirus", "Homo sapiens"),
        "HKU4": ("YP_001039953.1", "HKU4-1", "Merbecovirus (HKU4)", "Tylonycteris pachypus"),
        "NeoCoV": ("AGY29650.2", "NeoCoV", "Merbecovirus (NeoCoV)", "Neoromicia capensis"),
        "PDF-2180": ("YP_009361857.1", "YP_009361857.1", "Merbecovirus (NeoCoV)", "Pipistrellus hesperidus"),
        "HKU5": ("YP_001039962.1", "HKU5-1", "Merbecovirus (HKU5)", "Pipistrellus abramus"),
        "HKU31": ("QGA70692.1", "QGA70692.1", "Merbecovirus (ErinCoV/HKU31)", "Erinaceus amurensis"),
    }
    rec_ids: dict[str, str] = {}
    for vname, (acc, lib_key, clade, host) in strain_meta.items():
        ent = lib[lib_key]
        rec_id = f"W13-{_slug(vname)}"
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W13",
            virus_name=vname,
            accession_id=acc,
            accession_repository="RefSeq" if acc.startswith("YP_") else "GenBank",
            taxonomy_genus="Betacoronavirus",
            subgenus_or_clade=clade,
            host_source_as_reported=host,
            collection_year="UNKNOWN",
            publication_year="2022",
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment="full_spike",
            reference_anchor_id="MERBECO_MERS",
            annotation_source=ent.source_path,
            source_input_sequence=ent.sequence,
            source_doi=doi,
            source_url=url,
        )
        rec_ids[vname] = rec_id

    # Helper to dynamically locate header columns in Xiong's Excel source data
    def parse_xiong_block(
        rows: list[tuple[Any, ...]],
        hdr_row_idx: int,
        data_start_idx: int,
        n_rows: int,
        n_reps: int,
        cond_desc: str,
        include_vector: bool = True,
    ) -> None:
        hdr = rows[hdr_row_idx]
        col_map: dict[str, int] = {}
        for c_idx, val in enumerate(hdr):
            if isinstance(val, str) and val.strip() in ("hDPP4", "hACE2", "Vector"):
                col_map[val.strip()] = c_idx
        for offset in range(n_rows):
            r = rows[data_start_idx + offset]
            vname = str(r[1]).strip()
            if vname not in rec_ids:
                continue
            vec_m = (
                _safe_mean(r[col_map["Vector"] : col_map["Vector"] + n_reps])
                if (include_vector and "Vector" in col_map)
                else None
            )
            for receptor in ("hDPP4", "hACE2"):
                if receptor not in col_map:
                    continue
                c0 = col_map[receptor]
                mval = _safe_mean(r[c0 : c0 + n_reps])
                bg = max(vec_m or 500.0, 500.0)
                fold = (mval / bg) if mval is not None else None
                if mval is None:
                    call = "NA"
                elif fold is not None and fold >= 10.0:
                    call = "1"
                elif fold is not None and fold < 3.0:
                    call = "0"
                else:
                    call = "WEAK"
                bundle.add_measurement(
                    record_id=rec_ids[vname],
                    source_id="SRC-W13",
                    source_doi=doi,
                    target_receptor=receptor,
                    assay_category="functional_entry",
                    assay_method="VSV_pseudotype",
                    construct_type="full_length_spike",
                    experimental_conditions=cond_desc,
                    quantitative_value=f"{mval:.1f}" if mval is not None else "NA",
                    unit="RLU",
                    reported_call=call,
                    threshold_as_reported=">=10x Vector/background -> 1; <3x -> 0; intermediate -> WEAK",
                    notes=f"fold_over_bg={fold:.2f}; vector_mean={vec_m:.1f}" if (fold is not None and vec_m is not None) else (f"fold_over_bg={fold:.2f}" if fold is not None else ""),
                )

    wb4 = openpyxl.load_workbook(
        raw_dir / "SRC-W13_20261225/41586_2022_5513_MOESM4_ESM.xlsx", data_only=True
    )
    rows4 = list(wb4["Figure 1"].iter_rows(values_only=True))
    wb4.close()
    # Fig 1d: VSV pseudotyped virus entry in BHK-21 transiently expressing hDPP4/hACE2/hAPN/Vector (n=3 reps)
    # Note: Fig 1f-g in the same sheet is a Dual Split Protein (DSP) cell-cell syncytia fusion assay
    # (10 ug/mL TPCK-trypsin, no Vector control, HEK293T endogenous hDPP4 background), NOT a VSV
    # pseudotype entry assay under DEC-06 ALLOWED_ASSAY_METHODS; excluded from extraction in v1.1.
    parse_xiong_block(rows4, 1, 2, 6, 3, "BHK-21 transiently expressing human receptor; untreated (Fig 1d)", True)

    wb9 = openpyxl.load_workbook(
        raw_dir / "SRC-W13_20261225/41586_2022_5513_MOESM9_ESM.xlsx", data_only=True
    )
    rows9 = list(wb9["Sheet1"].iter_rows(values_only=True))
    wb9.close()
    # Extended Data Fig 1b: stable HEK293T (n=4 reps)
    parse_xiong_block(rows9, 1, 2, 6, 4, "HEK293T stably expressing human receptor; untreated (ED Fig 1b)", True)


def extract_src_w14(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W14: Classic Merbecovirus hDPP4 papers (Raj 2013, Lu 2013, Yang 2014, Wang 2014, Luo 2018)."""
    entries = [
        ("W14-RAJ2013-MERS", "MERS-CoV (EMC/2012)", "YP_009047204.1", "RefSeq", "MERS-CoV", "Merbecovirus", "Homo sapiens", "2013", "10.1038/nature12005", "hDPP4", "biochemical_binding", "co_IP", "soluble_RBD", "S1-Fc pull-down & Huh-7/COS-7 hDPP4 functional entry", "positive", "qualitative", "1"),
        ("W14-LU2013-MERS", "MERS-CoV (EMC/2012, PDB 4KR0)", "YP_009047204.1", "RefSeq", "MERS-CoV", "Merbecovirus", "Homo sapiens", "2013", "10.1038/nature12328", "hDPP4", "biochemical_binding", "SPR", "soluble_RBD", "SPR MERS-CoV RBD (367-606) vs hCD26/hDPP4 (PDB 4KR0)", "16.7", "nM", "1"),
        ("W14-YANG2014-HKU4", "Bat CoV HKU4-1", "YP_001039953.1", "RefSeq", "HKU4-1", "Merbecovirus (HKU4)", "Tylonycteris pachypus", "2014", "10.1073/pnas.1405889111", "hDPP4", "biochemical_binding", "pull_down", "soluble_RBD", "AlphaScreen & pull-down HKU4 S1/RBD vs hDPP4", "positive", "qualitative", "1"),
        ("W14-YANG2014-HKU5", "Bat CoV HKU5-1", "YP_001039962.1", "RefSeq", "HKU5-1", "Merbecovirus (HKU5)", "Pipistrellus abramus", "2014", "10.1073/pnas.1405889111", "hDPP4", "biochemical_binding", "pull_down", "soluble_RBD", "AlphaScreen & pull-down HKU5 S1/RBD vs hDPP4", "no_binding", "qualitative", "0"),
        ("W14-WANG2014-HKU4", "Bat CoV HKU4-1 (PDB 4QZV)", "YP_001039953.1", "RefSeq", "HKU4-1", "Merbecovirus (HKU4)", "Tylonycteris pachypus", "2014", "10.1016/j.chom.2014.08.009", "hDPP4", "biochemical_binding", "SPR", "soluble_RBD", "SPR & flow cytometry HKU4 RBD vs hCD26/hDPP4 (Fig 3C; PDB 4QZV)", "35.7", "uM", "1"),
        ("W14-WANG2014-HKU5", "Bat CoV HKU5-1", "YP_001039962.1", "RefSeq", "HKU5-1", "Merbecovirus (HKU5)", "Pipistrellus abramus", "2014", "10.1016/j.chom.2014.08.009", "hDPP4", "biochemical_binding", "SPR", "soluble_RBD", "SPR & flow cytometry HKU5 RBD vs hCD26/hDPP4", "no_binding", "qualitative", "0"),
        ("W14-LUO2018-422", "BtCoV/Ii/GD/2014-422", "MG021452.1", "GenBank", "W11:MG021452", "Merbecovirus (Clade 1)", "Ia io", "2018", "10.1128/JVI.00116-18", "hDPP4", "biochemical_binding", "pull_down", "soluble_RBD", "AlphaScreen & dot-blot BtCoV/Ii/GD/2014-422 RBD vs hDPP4 (Fig 4B-C)", "positive", "qualitative", "1"),
    ]
    for rec_id, vname, acc, repo, lib_key, clade, host, pyear, doi, receptor, cat, method, ctype, cond, qval, unit, call in entries:
        ent = lib[lib_key]
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W14",
            virus_name=vname,
            accession_id=acc,
            accession_repository=repo,
            taxonomy_genus="Betacoronavirus",
            subgenus_or_clade=clade,
            host_source_as_reported=host,
            collection_year="2014" if "422" in vname else "UNKNOWN",
            publication_year=pyear,
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment="full_spike",
            reference_anchor_id="MERBECO_MERS",
            annotation_source=ent.source_path,
            source_input_sequence=ent.sequence,
            source_doi=doi,
            source_url=f"https://doi.org/{doi}",
        )
        bundle.add_measurement(
            record_id=rec_id,
            source_id="SRC-W14",
            source_doi=doi,
            target_receptor=receptor,
            assay_category=cat,
            assay_method=method,
            construct_type=ctype,
            experimental_conditions=cond,
            quantitative_value=qval,
            unit=unit,
            reported_call=call,
            threshold_as_reported="Author-reported positive/negative binding in published paper",
            notes="",
        )

    # Also add Luo 2018 Fig 4C dot-blot negative control of BtCoV/Ii/GD/2014-422 on hACE2
    bundle.add_measurement(
        record_id="W14-LUO2018-422",
        source_id="SRC-W14",
        source_doi="10.1128/JVI.00116-18",
        target_receptor="hACE2",
        assay_category="biochemical_binding",
        assay_method="pull_down",
        construct_type="soluble_RBD",
        experimental_conditions="Dot-blot hybridization of BtCoV/Ii/GD/2014-422 RBD against immobilized His8-hACE2 (Fig 4C)",
        quantitative_value="no_binding",
        unit="qualitative",
        reported_call="0",
        threshold_as_reported="Luo 2018 Fig 4C: negative hACE2 dot-blot control alongside positive hDPP4",
        notes="",
    )
    bundle.add_excluded(
        record_id="W14-LUO2018-845-UNTESTED",
        source_id="SRC-W14",
        virus_name="BtCoV/Ii/GD/2013-845 (MG021451.1)",
        exclusion_rule_id="DEC-07",
        exclusion_reason="Sequenced in Luo 2018 without direct RBD binding assay (only 2014-422 was expressed in Luo 2018; 845/NL13845 is tested directly in SRC-W11).",
        source_doi="10.1128/JVI.00116-18",
    )


def extract_src_w15(
    raw_dir: Path,
    lib: Mapping[str, LocalSequenceEntry],
    bundle: ExtractionBundle,
) -> None:
    """SRC-W15: Alphacoronavirus papers (Hofmann 2005, Wu 2009, Huynh 2012, Tao 2017)."""
    tested = [
        ("W15-HOFMANN2005-NL63", "HCoV-NL63", "YP_003767.1", "RefSeq", "HCoV-NL63", "Alphacoronavirus", "Setracovirus (HCoV-NL63)", "ALPHA_NL63", "Homo sapiens", "2005", "10.1073/pnas.0409465102", "functional_entry", "lentivirus_pseudotype", "full_length_spike", "293T cells transfected with hACE2 vs empty vector", "positive_entry", "qualitative", "1"),
        ("W15-HOFMANN2005-229E", "HCoV-229E", "NP_073551.1", "RefSeq", "HCoV-229E", "Alphacoronavirus", "Duvinacovirus (HCoV-229E)", "ALPHA_NL63", "Homo sapiens", "2005", "10.1073/pnas.0409465102", "functional_entry", "lentivirus_pseudotype", "full_length_spike", "293T cells transfected with hACE2 vs hAPN/CD13 control", "no_hACE2_entry", "qualitative", "0"),
        ("W15-HOFMANN2005-SARS1", "SARS-CoV-1", "NP_828851.1", "RefSeq", "SARS-CoV-1", "Betacoronavirus", "Sarbecovirus (Clade 1a)", "SARBECO_CLADE1A_SARS1", "Homo sapiens", "2005", "10.1073/pnas.0409465102", "functional_entry", "lentivirus_pseudotype", "full_length_spike", "293T cells transfected with hACE2 positive control", "positive_entry", "qualitative", "1"),
        ("W15-WU2009-NL63", "HCoV-NL63 (PDB 3KBH)", "YP_003767.1", "RefSeq", "HCoV-NL63", "Alphacoronavirus", "Setracovirus (HCoV-NL63)", "ALPHA_NL63", "Homo sapiens", "2009", "10.1073/pnas.0908837106", "biochemical_binding", "SPR", "soluble_RBD", "SPR HCoV-NL63 RBD (481-616) vs hACE2 peptidase domain (PDB 3KBH)", "34.9", "nM", "1"),
    ]
    for rec_id, vname, acc, repo, lib_key, genus, clade, anchor_id, host, pyear, doi, cat, method, ctype, cond, qval, unit, call in tested:
        ent = lib[lib_key]
        bundle.add_sequence(
            record_id=rec_id,
            source_id="SRC-W15",
            virus_name=vname,
            accession_id=acc,
            accession_repository=repo,
            taxonomy_genus=genus,
            subgenus_or_clade=clade,
            host_source_as_reported=host,
            collection_year="UNKNOWN",
            publication_year=pyear,
            sequence_origin_type="natural_wildtype",
            is_sars2_variant=False,
            full_spike_or_fragment="full_spike",
            reference_anchor_id=anchor_id,
            annotation_source=ent.source_path,
            source_input_sequence=ent.sequence,
            source_doi=doi,
            source_url=f"https://doi.org/{doi}",
        )
        bundle.add_measurement(
            record_id=rec_id,
            source_id="SRC-W15",
            source_doi=doi,
            target_receptor="hACE2",
            assay_category=cat,
            assay_method=method,
            construct_type=ctype,
            experimental_conditions=cond,
            quantitative_value=qval,
            unit=unit,
            reported_call=call,
            threshold_as_reported="Published primary experimental evidence on hACE2",
            notes="",
        )

    # Huynh 2012 (bat RdRp fragments JX537911-JX537914) & Tao 2017 (surveillance KY073744-KY073748)
    for acc in ("JX537911", "JX537912", "JX537913", "JX537914"):
        bundle.add_excluded(
            record_id=f"W15-HUYNH2012-{acc}",
            source_id="SRC-W15",
            virus_name=f"ARCoV/NeCoV bat fragment ({acc})",
            exclusion_rule_id="DEC-07",
            exclusion_reason="Huynh 2012 bat sequences are replicase/RdRp fragments without Spike RBD or direct hACE2 assay.",
            source_doi="10.1128/JVI.00906-12",
        )
    for acc in ("KY073744", "KY073745", "KY073746", "KY073747", "KY073748"):
        bundle.add_excluded(
            record_id=f"W15-TAO2017-{acc}",
            source_id="SRC-W15",
            virus_name=f"Kenyan bat NL63/229E-like ({acc})",
            exclusion_rule_id="DEC-07",
            exclusion_reason="Tao 2017 is genomic surveillance only; no direct hACE2/hDPP4 wet-lab assay (cannot infer label from taxonomy).",
            source_doi="10.1128/JVI.01953-16",
        )


def log_src_w16_exclusion(bundle: ExtractionBundle) -> None:
    """DEC-05: Record formal exclusion of candidate source SRC-W16 (Jiang et al. 2024)."""
    bundle.add_excluded(
        record_id="W16-CANDIDATE-EXCLUDED",
        source_id="SRC-W16",
        virus_name="Jiang et al. 2024 HCoV pseudovirus panel (all 7 HCoVs)",
        exclusion_rule_id="DEC-05",
        exclusion_reason=(
            "Excluded after G2 full-text verification (PMC11894997) & user confirmation: "
            "no hDPP4 panel (0 mentions of DPP4/CD26); 293T-AF co-expresses furin; "
            "HCoV-OC43 and HCoV-HKU1 yielded zero infectious titer across all 17 cell lines "
            "(cannot serve as valid negative receptor controls); remaining 5 HCoVs are already "
            "covered by primary sources SRC-W07, SRC-W14, and SRC-W15."
        ),
        source_doi="10.1016/j.bsheal.2024.09.002",
    )


def run_extraction_pipeline(
    raw_dir: Path,
) -> tuple[
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
]:
    """Run offline extraction across SRC-W01..SRC-W16 and validate DEC-08 RBD coordinates."""
    lib = build_local_sequence_library(raw_dir)
    anchors = load_anchor_spikes(raw_dir)
    bundle = ExtractionBundle(sequences=[], measurements=[], excluded=[])

    extract_src_w01(raw_dir, lib, bundle)
    extract_src_w02(raw_dir, lib, bundle)
    extract_src_w03(raw_dir, lib, bundle)
    extract_src_w04(raw_dir, lib, bundle)
    extract_src_w05(raw_dir, lib, bundle)
    extract_src_w06(raw_dir, lib, bundle)
    extract_src_w07(raw_dir, lib, bundle)
    extract_src_w08(raw_dir, lib, bundle)
    extract_src_w09(raw_dir, lib, bundle)
    extract_src_w10(raw_dir, lib, bundle)
    extract_src_w11(raw_dir, lib, bundle)
    extract_src_w12(raw_dir, lib, bundle)
    extract_src_w13(raw_dir, lib, bundle)
    extract_src_w14(raw_dir, lib, bundle)
    extract_src_w15(raw_dir, lib, bundle)
    log_src_w16_exclusion(bundle)

    validated_seqs, coord_report = validate_sequence_rows(bundle.sequences, anchors)
    return (
        bundle.sequences,
        validated_seqs,
        coord_report,
        bundle.measurements,
        bundle.excluded,
    )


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
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("curation.extract_sources")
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
        description="Extract Checkpoint 2.3 intermediate sequences, wet-lab measurements, and DEC-08 RBD coordinates."
    )
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument(
        "--out-dir", type=Path, default=Path("data/intermediate")
    )
    parser.add_argument(
        "--log-file", type=Path, default=Path("logs/checkpoint2_3_extract.log")
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    raw_seqs, validated_seqs, coord_report, measurements, excluded = (
        run_extraction_pipeline(args.raw_dir)
    )

    v = PROJECT_DATASET_VERSION
    paths = {
        "extracted_sequences": args.out_dir / f"extracted_sequences_{v}.csv",
        "validated_coordinates": args.out_dir / f"validated_coordinates_{v}.csv",
        "coordinate_report": args.out_dir / f"coordinate_validation_report_{v}.csv",
        "extracted_measurements": args.out_dir / f"extracted_measurements_{v}.csv",
        "excluded_stage1": args.out_dir / f"excluded_records_stage1_{v}.csv",
        "summary_json": args.out_dir / f"checkpoint2_3_summary_{v}.json",
    }

    _write_csv(raw_seqs, EXTRACTION_STAGE_COLUMNS, paths["extracted_sequences"], args.allow_overwrite)
    _write_csv(validated_seqs, SEQUENCE_METADATA_COLUMNS, paths["validated_coordinates"], args.allow_overwrite)
    _write_csv(coord_report, COORDINATE_REPORT_COLUMNS, paths["coordinate_report"], args.allow_overwrite)
    _write_csv(measurements, WETLAB_MEASUREMENTS_COLUMNS, paths["extracted_measurements"], args.allow_overwrite)
    _write_csv(excluded, EXCLUDED_RECORDS_COLUMNS, paths["excluded_stage1"], args.allow_overwrite)

    # Compute exact summary metrics from actual output rows
    def count_by(rows: Sequence[Mapping[str, str]], key: str) -> dict[str, int]:
        counts: dict[str, int] = {}
        for r in rows:
            val = str(r.get(key, "")).strip()
            counts[val] = counts.get(val, 0) + 1
        return dict(sorted(counts.items()))

    unique_rbds = {
        r["rbd_sequence"]
        for r in validated_seqs
        if r["rbd_sequence"] and r["mapping_status"] in ("EXACT", "ALIGNED_VERIFIED")
    }
    summary = {
        "dataset_version": v,
        "total_sequence_records": len(validated_seqs),
        "unique_verified_canonical_rbd_sequences": len(unique_rbds),
        "total_wetlab_measurements": len(measurements),
        "total_excluded_stage1_records": len(excluded),
        "sequences_by_source": count_by(validated_seqs, "source_id"),
        "sequences_by_mapping_status": count_by(validated_seqs, "mapping_status"),
        "sequences_by_record_status": count_by(validated_seqs, "record_status"),
        "sequences_by_anchor": count_by(validated_seqs, "reference_anchor_id"),
        "measurements_by_source": count_by(measurements, "source_id"),
        "measurements_by_receptor": count_by(measurements, "target_receptor"),
        "measurements_by_assay_category": count_by(measurements, "assay_category"),
        "measurements_by_reported_call": count_by(measurements, "reported_call"),
        "excluded_by_rule": count_by(excluded, "exclusion_rule_id"),
    }
    if paths["summary_json"].exists() and not args.allow_overwrite:
        raise FileExistsError(
            f"Refusing to overwrite existing file without --allow-overwrite: {paths['summary_json']}"
        )
    paths["summary_json"].write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    logger.info("Checkpoint 2.3 extraction & coordinate mapping complete (%s).", v)
    logger.info(
        "Sequences: %d (unique verified RBDs: %d) | Measurements: %d | Excluded(stage1): %d",
        summary["total_sequence_records"],
        summary["unique_verified_canonical_rbd_sequences"],
        summary["total_wetlab_measurements"],
        summary["total_excluded_stage1_records"],
    )
    logger.info("mapping_status: %s", summary["sequences_by_mapping_status"])
    logger.info("record_status: %s", summary["sequences_by_record_status"])
    logger.info("measurements_by_receptor: %s", summary["measurements_by_receptor"])
    logger.info("measurements_by_call: %s", summary["measurements_by_reported_call"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
