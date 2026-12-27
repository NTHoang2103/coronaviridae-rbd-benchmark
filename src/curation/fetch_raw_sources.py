"""Reproducible downloader for open-access Phase 2 raw sources (Checkpoint 2.2).

Fetches ONLY sanctioned public / open-access endpoints:
  - NCBI E-utilities (Public Domain)
  - UniProt REST API (CC BY 4.0)
  - RCSB PDB FASTA API (CC0)
  - Pinned GitHub commit of jbloomlab/SARSr-CoV_homolog_survey (SRC-W01)
  - Europe PMC Open Access fullTextXML and bounded supplementaryFiles (<= 50 MB)

Preserves data/raw/ immutability (never overwrites existing raw files), computes
SHA-256 checksums for every downloaded file, records strict DEC-10 licensing &
redistribution flags in data/processed/source_manifest.csv, and logs all non-OA
or oversized supplements to data/processed/manual_download_required.csv.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import logging
from pathlib import Path
import sys
import time
from typing import Sequence

import requests

from .inspect_sources import compute_sha256
from .schemas import (
    PROJECT_DATASET_VERSION,
    SOURCE_MANIFEST_COLUMNS,
    validate_source_manifest_row,
)

USER_AGENT = "CoronaviridaeRBDBenchmark/1.0 (Retrospective Bioinformatics Audit; Python requests)"
MAX_SUPPL_BYTES = 50 * 1024 * 1024  # 50 MB safety cap per archive
REQUEST_DELAY_SEC = 0.6
RETRIEVAL_DATE_ISO = "2026-12-25"
RETRIEVAL_YYYYMMDD = "20261225"

SRC_W01_COMMIT = "52db008d423a17d622950d6311fd89392cdc5e1d"


@dataclass(frozen=True)
class DownloadSpec:
    """Single immutable raw file download specification."""

    source_id: str
    source_doi: str
    source_pmid: str
    url: str
    subdir_filename: str
    record_version: str
    source_license: str
    redistribution_allowed: str  # "TRUE" or "FALSE"
    notes: str
    max_bytes: int | None = None


@dataclass(frozen=True)
class ManualRecord:
    """Non-OA or skipped item requiring optional manual institutional download."""

    source_id: str
    source_doi: str
    source_pmid: str
    pmcid: str
    url: str
    reason: str
    license_note: str


def build_download_specs() -> tuple[list[DownloadSpec], list[ManualRecord]]:
    """Return all open-access download targets and explicit manual-only items."""
    specs: list[DownloadSpec] = []
    manual: list[ManualRecord] = []

    # ------------------------------------------------------------------
    # 1. ANCHORS: NCBI RefSeq, UniProtKB, and RCSB PDB (DEC-08 & Receptors)
    # ------------------------------------------------------------------
    ncbi_proteins = [
        ("YP_009724390.1", "SARS2_Spike_YP_009724390.1.fasta", "SARS-CoV-2 Spike RefSeq (Clade 1b anchor)"),
        ("NP_828851.1", "SARS1_Spike_NP_828851.1.fasta", "SARS-CoV-1 Tor2 Spike RefSeq (Clade 1a/2/3 anchor)"),
        ("YP_009047204.1", "MERS_Spike_YP_009047204.1.fasta", "MERS-CoV EMC/2012 Spike RefSeq (Merbecovirus anchor)"),
        ("YP_003767.1", "NL63_Spike_YP_003767.1.fasta", "HCoV-NL63 Spike RefSeq (Alphacoronavirus anchor)"),
        ("NP_073551.1", "HCoV229E_Spike_NP_073551.1.fasta", "HCoV-229E Spike RefSeq (Alphacoronavirus negative control)"),
        ("YP_001039953.1", "HKU4_Spike_YP_001039953.1.fasta", "Bat CoV HKU4-1 Spike RefSeq (Merbecovirus hDPP4)"),
        ("YP_001039962.1", "HKU5_Spike_YP_001039962.1.fasta", "Bat CoV HKU5-1 Spike RefSeq (Merbecovirus reference)"),
        ("AGY29650.2", "NeoCoV_Spike_AGY29650.2.fasta", "NeoCoV (KC869678.4) Spike protein GenPept"),
    ]
    for acc, fname, note in ncbi_proteins:
        specs.append(
            DownloadSpec(
                source_id="ANCHORS",
                source_doi="N/A",
                source_pmid="N/A",
                url=(
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                    f"?db=protein&id={acc}&rettype=fasta&retmode=text"
                ),
                subdir_filename=f"ncbi/{fname}",
                record_version=acc,
                source_license="NCBI Public Domain",
                redistribution_allowed="TRUE",
                notes=note,
            )
        )

    uniprot_entries = [
        ("P0DTC2", "SARS2_Spike_P0DTC2", "SARS-CoV-2 Spike UniProt"),
        ("P59594", "SARS1_Spike_P59594", "SARS-CoV-1 Spike UniProt"),
        ("K9N5Q8", "MERS_Spike_K9N5Q8", "MERS-CoV Spike UniProt"),
        ("Q6Q1S2", "NL63_Spike_Q6Q1S2", "HCoV-NL63 Spike UniProt"),
        ("P15423", "HCoV229E_Spike_P15423", "HCoV-229E Spike UniProt"),
        ("Q9BYF1", "Human_ACE2_Q9BYF1", "Target receptor hACE2 (Homo sapiens)"),
        ("P27487", "Human_DPP4_P27487", "Target receptor hDPP4 (Homo sapiens)"),
    ]
    for acc, stem, note in uniprot_entries:
        specs.append(
            DownloadSpec(
                source_id="ANCHORS",
                source_doi="N/A",
                source_pmid="N/A",
                url=f"https://rest.uniprot.org/uniprotkb/{acc}.fasta",
                subdir_filename=f"uniprot/{stem}.fasta",
                record_version=acc,
                source_license="CC BY 4.0 (UniProt)",
                redistribution_allowed="TRUE",
                notes=note,
            )
        )

    pdb_entries = [
        ("6M0J", "SARS-CoV-2 RBD-hACE2 (Lan et al. 2020)"),
        ("2AJF", "SARS-CoV-1 RBD-hACE2 (Li et al. 2005)"),
        ("4KR0", "MERS-CoV RBD-hDPP4 (Lu et al. 2013)"),
        ("4QZV", "HKU4 RBD-hDPP4 (Wang et al. 2014)"),
        ("7WPO", "NeoCoV RBD-batACE2 (Xiong et al. 2022)"),
        ("3KBH", "HCoV-NL63 RBD-hACE2 (Wu et al. 2009)"),
        ("9C6O", "Merbecovirus RBD complex (2025 Cell companion)"),
        ("9D32", "Merbecovirus RBD complex (2025 Cell companion)"),
        ("9JJ6", "HKU5-CoV-2 RBD-hACE2 (Chen et al. 2025)"),
    ]
    for pdb_id, note in pdb_entries:
        specs.append(
            DownloadSpec(
                source_id="ANCHORS",
                source_doi="N/A",
                source_pmid="N/A",
                url=f"https://www.rcsb.org/fasta/entry/{pdb_id}",
                subdir_filename=f"pdb/{pdb_id}.fasta",
                record_version=pdb_id,
                source_license="CC0 1.0 Universal (RCSB PDB)",
                redistribution_allowed="TRUE",
                notes=note,
            )
        )

    # ------------------------------------------------------------------
    # 2. SRC-W01: Pinned GitHub data tables from Starr et al. (2022)
    # ------------------------------------------------------------------
    gh_base = (
        f"https://raw.githubusercontent.com/jbloomlab/SARSr-CoV_homolog_survey/{SRC_W01_COMMIT}"
    )
    src_w01_files = [
        ("README.md", "github/README.md", "Repository documentation and attribution"),
        (
            "results/final_variant_scores/wt_variant_scores.csv",
            "github/wt_variant_scores.csv",
            "Wild-type & ancestral sarbecovirus RBD yeast-display scores (filter extant only per DEC-04)",
        ),
        (
            "results/binding_Kds/binding_Kds.csv",
            "github/binding_Kds.csv",
            "Raw titration Kd estimates per target/ACE2 ortholog",
        ),
        (
            "RBD_ASR/RBD_accessions.csv",
            "github/RBD_accessions.csv",
            "GenBank/GISAID accession metadata for extant sarbecovirus RBDs",
        ),
        (
            "RBD_ASR/parsed_sequences/RBD_sequence_set_annotated.csv",
            "github/RBD_sequence_set_annotated.csv",
            "Annotated RBD sequence table (distinguishes extant vs ancestral)",
        ),
        (
            "RBD_ASR/parsed_sequences/RBDs_extant_unique.fasta",
            "github/RBDs_extant_unique.fasta",
            "Unique extant natural sarbecovirus RBD amino acid sequences",
        ),
    ]
    for repo_path, out_rel, note in src_w01_files:
        specs.append(
            DownloadSpec(
                source_id="SRC-W01",
                source_doi="10.1038/s41586-022-04464-z",
                source_pmid="35114688",
                url=f"{gh_base}/{repo_path}",
                subdir_filename=out_rel,
                record_version=f"git:{SRC_W01_COMMIT[:12]}",
                source_license="CC BY 4.0 (article; repo has no root LICENSE file — verify attribution)",
                redistribution_allowed="FALSE",
                notes=note,
            )
        )

    # ------------------------------------------------------------------
    # 3. Europe PMC Open Access (OA=Y) fullTextXML & bounded supplementaryFiles
    # ------------------------------------------------------------------
    epmc_oa_articles = [
        # (source_id, doi, pmid, pmcid, has_suppl, license_str, redist_allowed, label)
        ("SRC-W01", "10.1038/s41586-022-04464-z", "35114688", "PMC8967715", True, "CC BY 4.0", "TRUE", "Starr2022"),
        ("SRC-W02", "10.1038/s41564-020-0688-y", "32094589", "PMC7095430", True, "Springer Nature PMC OA / TDM", "FALSE", "Letko2020"),
        ("SRC-W03", "10.1371/journal.ppat.1010828", "36136995", "PMC9498966", True, "CC BY 4.0", "TRUE", "Seifert2022"),
        ("SRC-W04", "10.1371/journal.ppat.1006698", "29190287", "PMC5708621", True, "CC BY 4.0", "TRUE", "Hu2017"),
        ("SRC-W05", "10.1038/s41586-022-05048-7", "35798954", "PMC9263033", False, "Springer Nature PMC OA / TDM", "FALSE", "Temmam2022_Correction"),
        ("SRC-W06", "10.1080/22221751.2021.1956373", "34263709", "PMC8344244", True, "CC BY-NC 4.0", "FALSE", "Guo2021"),
        ("SRC-W07", "10.1038/nature02145", "14647384", "PMC7095016", True, "Springer Nature PMC OA / TDM", "FALSE", "Li2003"),
        ("SRC-W08", "10.1016/j.cell.2024.12.031", "39922191", "PMC12360793", True, "CC BY 4.0", "TRUE", "Ma2025"),
        ("SRC-W11", "10.1038/s41467-025-60286-3", "40436893", "PMC12119886", True, "CC BY-NC-ND 4.0", "FALSE", "Catanzaro2025"),
        ("SRC-W12", "10.1038/s41564-025-02152-y", "41168429", "PMC12578636", True, "CC BY-NC-ND 4.0", "FALSE", "Liu2025"),
        ("SRC-W13", "10.1038/s41586-022-05513-3", "36477529", "PMC9734910", True, "CC BY 4.0", "TRUE", "Xiong2022"),
        ("SRC-W14", "10.1038/nature12005", "23486063", "PMC7095326", True, "Springer Nature PMC OA / TDM", "FALSE", "Raj2013"),
        ("SRC-W14", "10.1038/nature12328", "23831647", "PMC7095341", True, "Springer Nature PMC OA / TDM", "FALSE", "Lu2013"),
        ("SRC-W14", "10.1016/j.chom.2014.08.009", "25211075", "PMC7104937", True, "Elsevier Open Access User License 1.0", "FALSE", "Wang2014"),
        ("SRC-W16", "10.1016/j.bsheal.2024.09.002", "39308945", "PMC11894997", False, "CC BY-NC-ND 4.0", "FALSE", "Jiang2024_Candidate"),
    ]
    for sid, doi, pmid, pmcid, has_suppl, lic, redist, label in epmc_oa_articles:
        specs.append(
            DownloadSpec(
                source_id=sid,
                source_doi=doi,
                source_pmid=pmid,
                url=f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML",
                subdir_filename=f"epmc/{label}_{pmcid}_fulltext.xml",
                record_version=pmcid,
                source_license=lic,
                redistribution_allowed=redist,
                notes=f"Europe PMC Open Access JATS fullTextXML ({label})",
            )
        )
        if has_suppl:
            specs.append(
                DownloadSpec(
                    source_id=sid,
                    source_doi=doi,
                    source_pmid=pmid,
                    url=f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles",
                    subdir_filename=f"epmc/{label}_{pmcid}_suppl.zip",
                    record_version=pmcid,
                    source_license=lic,
                    redistribution_allowed=redist,
                    notes=f"Europe PMC Open Access supplementaryFiles archive ({label}, cap {MAX_SUPPL_BYTES // (1024*1024)} MB)",
                    max_bytes=MAX_SUPPL_BYTES,
                )
            )

    # ------------------------------------------------------------------
    # 4. Non-OA articles documented cleanly as MANUAL_DOWNLOAD_REQUIRED
    # ------------------------------------------------------------------
    non_oa = [
        ("SRC-W05", "10.1038/s41586-022-04532-4", "35172317", "", "Europe PMC OA=N (inPMC=N); GenBank BANAL accessions are public", "Springer TDM"),
        ("SRC-W06", "10.1038/s41559-021-01407-1", "33649547", "", "Europe PMC OA=N (inPMC=N)", "Springer TDM"),
        ("SRC-W07", "10.1126/science.1116480", "16166518", "", "Europe PMC OA=N; PDB 2AJF fetched in ANCHORS", "AAAS"),
        ("SRC-W07", "10.1038/nature12711", "24270812", "PMC5389864", "Europe PMC OA=N (author manuscript/restricted subset)", "Springer TDM"),
        ("SRC-W07", "10.1038/s41586-020-2180-5", "32225176", "", "Europe PMC OA=N; PDB 6M0J fetched in ANCHORS", "Springer TDM"),
        ("SRC-W09", "10.1016/j.cell.2024.12.032", "39922192", "PMC12237432", "Europe PMC OA=N (CrossRef lists CC BY 4.0; download directly from Cell/PMC if needed)", "CC BY 4.0 (CrossRef)"),
        ("SRC-W10", "10.1016/j.cell.2025.01.042", "39970913", "", "Europe PMC OA=N (inPMC=N); PDB 9JJ6 fetched in ANCHORS", "Elsevier OA User License 1.0"),
        ("SRC-W14", "10.1073/pnas.1405889111", "25114245", "PMC4151778", "Europe PMC OA=N (not in EPMC OA subset)", "PNAS"),
        ("SRC-W14", "10.1128/JVI.00116-18", "29669833", "PMC6002729", "Europe PMC OA=N (not in EPMC OA subset)", "ASM Non-Commercial TDM"),
        ("SRC-W15", "10.1073/pnas.0409465102", "15899971", "PMC1142358", "Europe PMC OA=N (not in EPMC OA subset)", "PNAS"),
        ("SRC-W15", "10.1073/pnas.0908837106", "19901337", "PMC2785276", "Europe PMC OA=N; PDB 3KBH fetched in ANCHORS", "PNAS"),
        ("SRC-W15", "10.1128/JVI.00906-12", "22993147", "PMC3497669", "Europe PMC OA=N (not in EPMC OA subset)", "ASM Non-Commercial TDM"),
        ("SRC-W15", "10.1128/JVI.01953-16", "28077633", "PMC5309958", "Europe PMC OA=N (surveillance paper; verify wet-lab presence)", "ASM Non-Commercial TDM"),
    ]
    for sid, doi, pmid, pmcid, reason, lic_note in non_oa:
        manual.append(
            ManualRecord(
                source_id=sid,
                source_doi=doi,
                source_pmid=pmid,
                pmcid=pmcid,
                url=f"https://doi.org/{doi}",
                reason=reason,
                license_note=lic_note,
            )
        )

    return specs, manual


def _configure_logging(log_file: Path) -> logging.Logger:
    logger = logging.getLogger("curation.fetch_raw_sources")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")

    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(formatter)
    logger.addHandler(sh)

    log_file.parent.mkdir(parents=True, exist_ok=True)
    fh = logging.FileHandler(log_file, encoding="utf-8")
    fh.setFormatter(formatter)
    logger.addHandler(fh)
    return logger


def fetch_one(
    session: requests.Session,
    spec: DownloadSpec,
    raw_dir: Path,
    logger: logging.Logger,
) -> tuple[dict[str, str] | None, ManualRecord | None]:
    """Download one immutable raw file with streaming size check and SHA-256."""
    rel_path = f"{spec.source_id}_{RETRIEVAL_YYYYMMDD}/{spec.subdir_filename}"
    dest = raw_dir / rel_path

    if dest.exists():
        size = dest.stat().st_size
        sha = compute_sha256(dest)
        logger.info("SKIP_EXISTS | %s (%d bytes, sha256=%s)", rel_path, size, sha[:12])
        return (
            {
                "source_id": spec.source_id,
                "source_doi": spec.source_doi,
                "source_pmid": spec.source_pmid,
                "source_url": spec.url,
                "retrieval_date": RETRIEVAL_DATE_ISO,
                "record_version": spec.record_version,
                "relative_path": rel_path,
                "file_size_bytes": str(size),
                "file_sha256": sha,
                "source_license": spec.source_license,
                "redistribution_allowed": spec.redistribution_allowed,
                "notes": spec.notes,
            },
            None,
        )

    time.sleep(REQUEST_DELAY_SEC)
    try:
        resp = session.get(spec.url, stream=True, timeout=60)
    except requests.RequestException as exc:
        logger.warning("DOWNLOAD_ERROR | %s | %s", rel_path, exc)
        return (
            None,
            ManualRecord(
                source_id=spec.source_id,
                source_doi=spec.source_doi,
                source_pmid=spec.source_pmid,
                pmcid=spec.record_version if spec.record_version.startswith("PMC") else "",
                url=spec.url,
                reason=f"Network error during sanctioned API fetch: {exc}",
                license_note=spec.source_license,
            ),
        )

    if resp.status_code != 200:
        logger.warning("HTTP_%d | %s | %s", resp.status_code, rel_path, spec.url)
        return (
            None,
            ManualRecord(
                source_id=spec.source_id,
                source_doi=spec.source_doi,
                source_pmid=spec.source_pmid,
                pmcid=spec.record_version if spec.record_version.startswith("PMC") else "",
                url=spec.url,
                reason=f"HTTP {resp.status_code} from public API endpoint",
                license_note=spec.source_license,
            ),
        )

    content_len = resp.headers.get("Content-Length")
    if spec.max_bytes is not None and content_len and content_len.isdigit():
        if int(content_len) > spec.max_bytes:
            mb = int(content_len) / (1024 * 1024)
            logger.warning("SKIP_OVERSIZED | %s (%.1f MB > cap)", rel_path, mb)
            resp.close()
            return (
                None,
                ManualRecord(
                    source_id=spec.source_id,
                    source_doi=spec.source_doi,
                    source_pmid=spec.source_pmid,
                    pmcid=spec.record_version if spec.record_version.startswith("PMC") else "",
                    url=spec.url,
                    reason=f"Supplementary archive size {mb:.1f} MB exceeds {spec.max_bytes // (1024*1024)} MB cap",
                    license_note=spec.source_license,
                ),
            )

    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest.with_suffix(dest.suffix + ".part")
    total_written = 0
    try:
        with tmp_path.open("wb") as out:
            for chunk in resp.iter_content(chunk_size=65536):
                if not chunk:
                    continue
                total_written += len(chunk)
                if spec.max_bytes is not None and total_written > spec.max_bytes:
                    out.close()
                    tmp_path.unlink(missing_ok=True)
                    resp.close()
                    logger.warning(
                        "ABORT_OVERSIZED | %s (> %d MB while streaming)",
                        rel_path,
                        spec.max_bytes // (1024 * 1024),
                    )
                    return (
                        None,
                        ManualRecord(
                            source_id=spec.source_id,
                            source_doi=spec.source_doi,
                            source_pmid=spec.source_pmid,
                            pmcid=spec.record_version if spec.record_version.startswith("PMC") else "",
                            url=spec.url,
                            reason=f"Streamed archive exceeded {spec.max_bytes // (1024*1024)} MB cap",
                            license_note=spec.source_license,
                        ),
                    )
                out.write(chunk)
    except Exception as exc:
        tmp_path.unlink(missing_ok=True)
        logger.warning("WRITE_ERROR | %s | %s", rel_path, exc)
        return (
            None,
            ManualRecord(
                source_id=spec.source_id,
                source_doi=spec.source_doi,
                source_pmid=spec.source_pmid,
                pmcid=spec.record_version if spec.record_version.startswith("PMC") else "",
                url=spec.url,
                reason=f"Stream write failure: {exc}",
                license_note=spec.source_license,
            ),
        )

    if total_written == 0:
        tmp_path.unlink(missing_ok=True)
        logger.warning("EMPTY_RESPONSE | %s", rel_path)
        return (
            None,
            ManualRecord(
                source_id=spec.source_id,
                source_doi=spec.source_doi,
                source_pmid=spec.source_pmid,
                pmcid=spec.record_version if spec.record_version.startswith("PMC") else "",
                url=spec.url,
                reason="Endpoint returned 0 bytes",
                license_note=spec.source_license,
            ),
        )

    tmp_path.rename(dest)
    sha = compute_sha256(dest)
    logger.info("DOWNLOADED | %s (%d bytes, sha256=%s)", rel_path, total_written, sha[:12])
    row = {
        "source_id": spec.source_id,
        "source_doi": spec.source_doi,
        "source_pmid": spec.source_pmid,
        "source_url": spec.url,
        "retrieval_date": RETRIEVAL_DATE_ISO,
        "record_version": spec.record_version,
        "relative_path": rel_path,
        "file_size_bytes": str(total_written),
        "file_sha256": sha,
        "source_license": spec.source_license,
        "redistribution_allowed": spec.redistribution_allowed,
        "notes": spec.notes,
    }
    return row, None


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Fetch sanctioned public/OA Phase 2 raw files and generate source_manifest.csv."
    )
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument(
        "--manifest-out", type=Path, default=Path("data/processed/source_manifest.csv")
    )
    parser.add_argument(
        "--manual-out",
        type=Path,
        default=Path("data/processed/manual_download_required.csv"),
    )
    parser.add_argument(
        "--log-file", type=Path, default=Path("logs/checkpoint2_2_fetch.log")
    )
    parser.add_argument(
        "--allow-overwrite-manifest",
        action="store_true",
        help="Allow overwriting existing manifest/manual CSV files.",
    )
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    if not args.allow_overwrite_manifest:
        for out_p in (args.manifest_out, args.manual_out):
            if out_p.exists():
                raise FileExistsError(
                    f"Refusing to overwrite existing file without --allow-overwrite-manifest: {out_p}"
                )

    specs, manual_records = build_download_specs()
    logger.info(
        "Starting Checkpoint 2.2 fetch (%s): %d OA/public targets, %d known non-OA manual items",
        PROJECT_DATASET_VERSION,
        len(specs),
        len(manual_records),
    )

    session = requests.Session()
    session.headers.update({"User-Agent": USER_AGENT})

    manifest_rows: list[dict[str, str]] = []
    for spec in specs:
        row, manual_item = fetch_one(session, spec, args.raw_dir, logger)
        if row is not None:
            errs, warns = validate_source_manifest_row(row)
            if errs:
                logger.error("SCHEMA_ERROR | %s | %s", row["relative_path"], "; ".join(errs))
                return 2
            for w in warns:
                logger.warning("LICENSE_GUARD | %s | %s", row["relative_path"], w)
            manifest_rows.append(row)
        if manual_item is not None:
            manual_records.append(manual_item)

    args.manifest_out.parent.mkdir(parents=True, exist_ok=True)
    with args.manifest_out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SOURCE_MANIFEST_COLUMNS)
        writer.writeheader()
        writer.writerows(manifest_rows)

    manual_cols = (
        "source_id",
        "source_doi",
        "source_pmid",
        "pmcid",
        "url",
        "reason",
        "license_note",
    )
    with args.manual_out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=manual_cols)
        writer.writeheader()
        for item in manual_records:
            writer.writerow(
                {
                    "source_id": item.source_id,
                    "source_doi": item.source_doi,
                    "source_pmid": item.source_pmid,
                    "pmcid": item.pmcid,
                    "url": item.url,
                    "reason": item.reason,
                    "license_note": item.license_note,
                }
            )

    total_bytes = sum(int(r["file_size_bytes"]) for r in manifest_rows)
    logger.info(
        "COMPLETE | Manifest rows: %d (%.2f MB total) | Manual/skipped items: %d",
        len(manifest_rows),
        total_bytes / (1024 * 1024),
        len(manual_records),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
