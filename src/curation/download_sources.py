"""Download immutable raw sources and build a SHA-256 provenance manifest.

The default command is a dry run. Use --execute to retrieve files. Reference
files are downloaded from NCBI/UniProt; priority literature sources are
retrieved from their DOI landing pages or the Starr 2022 GitHub archive.
Failures are written to a manual-download report instead of being silent.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from datetime import date
import hashlib
from html import unescape
import logging
from pathlib import Path
import re
import sys
from typing import Mapping, Sequence
from urllib.parse import urljoin
from urllib.request import Request, urlopen

from .schemas import (
    APPROVED_SOURCES,
    SOURCE_MANIFEST_COLUMNS,
    validate_source_manifest_row,
)


@dataclass(frozen=True)
class SourceSpec:
    source_id: str
    source_doi: str
    source_pmid: str
    source_url: str
    source_license: str
    redistribution_allowed: str
    record_version: str
    relative_path: str
    notes: str


@dataclass(frozen=True)
class ManualOutcome:
    spec: SourceSpec
    reason: str


MANUAL_REPORT_COLUMNS: tuple[str, ...] = (
    "source_id",
    "source_doi",
    "source_pmid",
    "source_url",
    "status",
    "reason",
    "suggested_action",
)

SOURCE_PMIDS: dict[str, str] = {
    "SRC-W01": "35114688",
    "SRC-W02": "32094589",
    "SRC-W03": "36136995",
    "SRC-W04": "29190287",
    "SRC-W08": "39922191",
    "SRC-W09": "39922192",
    "SRC-W10": "39970913",
    "SRC-W11": "40436893",
    "SRC-W12": "41168429",
    "SRC-W13": "36477529",
    "SRC-W16": "39308945",
}

DOI_PMIDS: dict[str, str] = {
    "10.1038/s41586-022-04532-4": "35172317",
    "10.1038/s41586-022-05048-7": "35798954",
    "10.1080/22221751.2021.1956373": "34263709",
    "10.1038/s41559-021-01407-1": "33649547",
    "10.1038/nature02145": "14647384",
    "10.1038/nature12711": "24270812",
    "10.1038/s41586-020-2180-5": "32225176",
    "10.1038/nature12005": "23486063",
    "10.1038/nature12328": "23831647",
    "10.1016/j.chom.2014.08.009": "25211075",
}

SOURCE_LICENSES: dict[str, str] = {
    "SRC-W03": "CC BY 4.0",
    "SRC-W04": "CC BY 4.0",
    "SRC-W11": "CC BY-NC-ND 4.0",
}

REDISTRIBUTION: dict[str, str] = {
    "SRC-W03": "TRUE",
    "SRC-W04": "TRUE",
    "SRC-W11": "FALSE",
}

REFERENCE_SPECS: tuple[SourceSpec, ...] = (
    SourceSpec(
        "DB-01",
        "N/A",
        "",
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
        "db=protein&id=YP_009724390.1&rettype=fasta&retmode=text",
        "Public Domain",
        "TRUE",
        "NCBI-20261225",
        "DB-01_20261225/SARS-CoV-2_Wuhan-Hu-1_YP_009724390.1.fasta",
        "SARS-CoV-2 Wuhan-Hu-1 spike reference anchor.",
    ),
    SourceSpec(
        "DB-01",
        "N/A",
        "",
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
        "db=protein&id=NP_828851.1&rettype=fasta&retmode=text",
        "Public Domain",
        "TRUE",
        "NCBI-20261225",
        "DB-01_20261225/SARS-CoV-1_Tor2_NP_828851.1.fasta",
        "SARS-CoV-1 Tor2 spike reference anchor.",
    ),
    SourceSpec(
        "DB-01",
        "N/A",
        "",
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
        "db=protein&id=YP_009047204.1&rettype=fasta&retmode=text",
        "Public Domain",
        "TRUE",
        "NCBI-20261225",
        "DB-01_20261225/MERS-CoV_EMC-2012_YP_009047204.1.fasta",
        "MERS-CoV EMC/2012 spike reference anchor.",
    ),
    SourceSpec(
        "DB-01",
        "N/A",
        "",
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
        "db=protein&id=YP_003767.1&rettype=fasta&retmode=text",
        "Public Domain",
        "TRUE",
        "NCBI-20261225",
        "DB-01_20261225/HCoV-NL63_YP_003767.1.fasta",
        "HCoV-NL63 spike reference anchor.",
    ),
    SourceSpec(
        "DB-02",
        "N/A",
        "",
        "https://rest.uniprot.org/uniprotkb/Q9BYF1.fasta",
        "CC BY 4.0",
        "TRUE",
        "UniProt-20261225",
        "DB-02_20261225/hACE2_Q9BYF1.fasta",
        "Human ACE2 receptor reference protein.",
    ),
    SourceSpec(
        "DB-02",
        "N/A",
        "",
        "https://rest.uniprot.org/uniprotkb/P27487.fasta",
        "CC BY 4.0",
        "TRUE",
        "UniProt-20261225",
        "DB-02_20261225/hDPP4_P27487.fasta",
        "Human DPP4 receptor reference protein.",
    ),
    SourceSpec(
        "DB-03",
        "N/A",
        "",
        "https://files.rcsb.org/download/6M0J.cif",
        "CC0",
        "TRUE",
        "RCSB-20261225",
        "DB-03_20261225/6M0J.cif",
        "SARS-CoV-2 RBD structural anchor (PDB 6M0J).",
    ),
    SourceSpec(
        "DB-03",
        "N/A",
        "",
        "https://files.rcsb.org/download/2AJF.cif",
        "CC0",
        "TRUE",
        "RCSB-20261225",
        "DB-03_20261225/2AJF.cif",
        "SARS-CoV-1 RBD structural anchor (PDB 2AJF).",
    ),
    SourceSpec(
        "DB-03",
        "N/A",
        "",
        "https://files.rcsb.org/download/4KR0.cif",
        "CC0",
        "TRUE",
        "RCSB-20261225",
        "DB-03_20261225/4KR0.cif",
        "MERS-CoV RBD structural anchor (PDB 4KR0).",
    ),
    SourceSpec(
        "DB-03",
        "N/A",
        "",
        "https://files.rcsb.org/download/3KBH.cif",
        "CC0",
        "TRUE",
        "RCSB-20261225",
        "DB-03_20261225/3KBH.cif",
        "HCoV-NL63 RBD structural anchor (PDB 3KBH).",
    ),
)


def _safe_doi_filename(doi: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", doi).strip("_")


def priority_source_specs(retrieval_date: str) -> tuple[SourceSpec, ...]:
    """Build source specs for all registered wet-lab sources."""
    specs: list[SourceSpec] = []
    for source_id in sorted(APPROVED_SOURCES):
        entry = APPROVED_SOURCES[source_id]
        source_license = SOURCE_LICENSES.get(
            source_id, entry.license_status
        )
        redistribution = REDISTRIBUTION.get(source_id, "FALSE")

        for doi in entry.primary_dois:
            pmid = DOI_PMIDS.get(doi, SOURCE_PMIDS.get(source_id, ""))
            if source_id == "SRC-W01":
                url = (
                    "https://github.com/jbloomlab/SARSr-CoV_homolog_survey/"
                    "archive/refs/heads/master.zip"
                )
                relative_path = (
                    f"SRC-W01_{retrieval_date.replace('-', '')}/"
                    "SARSr-CoV_homolog_survey_master.zip"
                )
                notes = "GitHub archive for Starr 2022; verify LICENSE/commit."
            else:
                url = f"https://doi.org/{doi}"
                relative_path = (
                    f"{source_id}_{retrieval_date.replace('-', '')}/"
                    f"{_safe_doi_filename(doi)}.html"
                )
                notes = (
                    "DOI landing page. Supplementary files requiring "
                    "publisher-specific retrieval are reported separately."
                )

            specs.append(
                SourceSpec(
                    source_id=source_id,
                    source_doi=doi,
                    source_pmid=pmid,
                    source_url=url,
                    source_license=source_license,
                    redistribution_allowed=redistribution,
                    record_version=f"retrieved-{retrieval_date}",
                    relative_path=relative_path,
                    notes=notes,
                )
            )
    return tuple(specs)


def compute_sha256(file_path: Path, chunk_size: int = 65536) -> str:
    digest = hashlib.sha256()
    with file_path.open("rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def download_url(
    url: str,
    output_path: Path,
    timeout_seconds: int = 60,
    allow_overwrite: bool = False,
) -> tuple[int, str]:
    """Download URL atomically and return size and SHA-256."""
    if output_path.exists() and not allow_overwrite:
        return output_path.stat().st_size, compute_sha256(output_path)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    temp_path = output_path.with_name(output_path.name + ".part")
    current_url = url
    try:
        with temp_path.open("wb") as handle:
            for _ in range(4):
                request = Request(
                    current_url,
                    headers={"User-Agent": "virus_coV-checkpoint2.2/1.0"},
                )
                with urlopen(request, timeout=timeout_seconds) as response:
                    headers = getattr(response, "headers", {})
                    content_type = headers.get("Content-Type", "")
                    if not isinstance(content_type, str):
                        content_type = ""
                    response_url = getattr(response, "geturl", lambda: current_url)()
                    if isinstance(response_url, str):
                        current_url = response_url

                    if "html" in content_type.lower():
                        body = response.read()
                        refresh_url = _extract_meta_refresh(body, current_url)
                        if refresh_url is not None:
                            current_url = refresh_url
                            continue
                        handle.write(body)
                    else:
                        while True:
                            chunk = response.read(65536)
                            if not chunk:
                                break
                            handle.write(chunk)
                    break
            else:
                raise RuntimeError("Exceeded meta-refresh redirect limit.")
        temp_path.replace(output_path)
    except Exception:
        if temp_path.exists():
            temp_path.unlink()
        raise

    return output_path.stat().st_size, compute_sha256(output_path)


def _extract_meta_refresh(body: bytes, base_url: str) -> str | None:
    text = body.decode("utf-8", errors="replace")
    match = re.search(
        r'<meta[^>]+http-equiv=(["\'])refresh\1[^>]*content=(["\'])(.*?)\2',
        text,
        flags=re.IGNORECASE,
    )
    if match is None:
        return None
    url_match = re.search(r"url\s*=\s*[\"']?([^\"']+)", match.group(3), re.I)
    if url_match is None:
        return None
    target = unescape(url_match.group(1).strip())
    return urljoin(base_url, target)


def _manifest_row(
    spec: SourceSpec,
    retrieval_date: str,
    file_size_bytes: int,
    file_sha256: str,
) -> dict[str, str]:
    return {
        "source_id": spec.source_id,
        "source_doi": spec.source_doi,
        "source_pmid": spec.source_pmid,
        "source_url": spec.source_url,
        "retrieval_date": retrieval_date,
        "record_version": spec.record_version,
        "relative_path": spec.relative_path,
        "file_size_bytes": str(file_size_bytes),
        "file_sha256": file_sha256,
        "source_license": spec.source_license,
        "redistribution_allowed": spec.redistribution_allowed,
        "notes": spec.notes,
    }


def write_manifest(
    rows: Sequence[Mapping[str, str]],
    output_path: Path,
    allow_overwrite: bool = False,
) -> None:
    if output_path.exists() and not allow_overwrite:
        raise FileExistsError(
            f"Refusing to overwrite existing manifest: {output_path}"
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SOURCE_MANIFEST_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def write_manual_report(
    outcomes: Sequence[ManualOutcome], output_path: Path
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANUAL_REPORT_COLUMNS)
        writer.writeheader()
        for outcome in outcomes:
            writer.writerow(
                {
                    "source_id": outcome.spec.source_id,
                    "source_doi": outcome.spec.source_doi,
                    "source_pmid": outcome.spec.source_pmid,
                    "source_url": outcome.spec.source_url,
                    "status": "MANUAL_REQUIRED",
                    "reason": outcome.reason,
                    "suggested_action": (
                        "Download the source manually, verify license and "
                        "supplementary files, then rerun the raw audit."
                    ),
                }
            )


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("curation.download_sources")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")
    logger.addHandler(logging.StreamHandler(sys.stdout))
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        handler = logging.FileHandler(log_file, encoding="utf-8")
        handler.setFormatter(formatter)
        logger.addHandler(handler)
    return logger


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Download checkpoint 2.2 raw sources with SHA-256 logging."
    )
    parser.add_argument(
        "--scope",
        choices=("reference", "priority", "all"),
        default="reference",
        help="reference=6 anchors/receptors; priority=registered wet-lab sources.",
    )
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/raw/source_manifest.csv"),
    )
    parser.add_argument(
        "--manual-report",
        type=Path,
        default=Path("logs/checkpoint2_2_manual_sources.csv"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint2_2_download.log"),
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Preview source specs without downloading (the default).",
    )
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--allow-overwrite", action="store_true")
    parser.add_argument("--timeout-seconds", type=int, default=60)
    args = parser.parse_args(argv)

    logger = _configure_logging(args.log_file)
    retrieval_date = date.today().isoformat()
    if args.scope == "reference":
        specs = REFERENCE_SPECS
    elif args.scope == "priority":
        specs = priority_source_specs(retrieval_date)
    else:
        specs = REFERENCE_SPECS + priority_source_specs(retrieval_date)

    logger.info("Scope: %s; source specs: %d", args.scope, len(specs))
    if args.dry_run or not args.execute:
        for spec in specs:
            logger.info("DRY-RUN: %s -> %s", spec.source_url, spec.relative_path)
        logger.info("Dry run complete; rerun with --execute to download.")
        return 0

    rows: list[dict[str, str]] = []
    manual: list[ManualOutcome] = []
    for spec in specs:
        output_path = args.raw_dir / spec.relative_path
        try:
            size, sha = download_url(
                spec.source_url,
                output_path,
                timeout_seconds=args.timeout_seconds,
                allow_overwrite=args.allow_overwrite,
            )
            row = _manifest_row(spec, retrieval_date, size, sha)
            errors, warnings = validate_source_manifest_row(row)
            if errors:
                raise ValueError("; ".join(errors))
            rows.append(row)
            logger.info(
                "Downloaded %s | bytes=%d | sha256=%s",
                spec.relative_path,
                size,
                sha,
            )
            for warning in warnings:
                logger.warning("Manifest warning: %s", warning)
        except Exception as exc:
            reason = f"{type(exc).__name__}: {exc}"
            manual.append(ManualOutcome(spec, reason))
            logger.error("Manual required for %s: %s", spec.source_url, reason)

    if not rows:
        logger.error("No sources downloaded; manifest not written.")
        write_manual_report(manual, args.manual_report)
        return 1

    write_manifest(rows, args.manifest, allow_overwrite=args.allow_overwrite)
    write_manual_report(manual, args.manual_report)
    logger.info("Wrote manifest: %s (%d rows)", args.manifest, len(rows))
    logger.info("Wrote manual report: %s (%d rows)", args.manual_report, len(manual))
    return 0 if not manual else 2


if __name__ == "__main__":
    raise SystemExit(main())
