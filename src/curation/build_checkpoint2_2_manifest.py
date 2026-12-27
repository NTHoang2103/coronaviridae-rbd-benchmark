"""Build the immutable Checkpoint 2.2 source manifest from raw files.

The script is offline and derives provenance metadata from locked source
registries plus file-name-specific DOI/PMID overrides. It writes the canonical
data/raw/source_manifest.csv and optional compatibility copies.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path
import re
from typing import Sequence

from .inspect_sources import compute_sha256, scan_raw_directory
from .schemas import SOURCE_MANIFEST_COLUMNS, validate_source_manifest_row


@dataclass(frozen=True)
class ManifestMetadata:
    source_doi: str
    source_pmid: str
    source_url: str
    source_license: str
    redistribution_allowed: str
    notes: str


SOURCE_DEFAULTS: dict[str, ManifestMetadata] = {
    "SRC-W01": ManifestMetadata(
        "10.1038/s41586-022-04464-z",
        "35114688",
        "https://github.com/jbloomlab/SARSr-CoV_homolog_survey",
        "VERIFY_LICENSE_AT_COMMIT",
        "FALSE",
        "Pinned GitHub raw source; repository has no root LICENSE file.",
    ),
    "SRC-W02": ManifestMetadata(
        "10.1038/s41564-020-0688-y",
        "32094589",
        "https://doi.org/10.1038/s41564-020-0688-y",
        "Springer Nature PMC OA / TDM",
        "FALSE",
        "Letko et al. 2020 raw source.",
    ),
    "SRC-W03": ManifestMetadata(
        "10.1371/journal.ppat.1010828",
        "36136995",
        "https://doi.org/10.1371/journal.ppat.1010828",
        "CC BY 4.0",
        "TRUE",
        "Seifert et al. 2022 raw source.",
    ),
    "SRC-W04": ManifestMetadata(
        "10.1371/journal.ppat.1006698",
        "29190287",
        "https://doi.org/10.1371/journal.ppat.1006698",
        "CC BY 4.0",
        "TRUE",
        "Hu et al. 2017 raw source.",
    ),
    "SRC-W05": ManifestMetadata(
        "10.1038/s41586-022-04532-4",
        "35172317",
        "https://doi.org/10.1038/s41586-022-04532-4",
        "VERIFY_LICENSE_AT_RETRIEVAL",
        "FALSE",
        "Temmam et al. 2022 original article or manuscript.",
    ),
    "SRC-W06": ManifestMetadata(
        "10.1080/22221751.2021.1956373",
        "34263709",
        "https://doi.org/10.1080/22221751.2021.1956373",
        "CC BY-NC 4.0",
        "FALSE",
        "Guo et al. 2021 raw source.",
    ),
    "SRC-W07": ManifestMetadata(
        "10.1038/nature02145",
        "14647384",
        "https://doi.org/10.1038/nature02145",
        "Springer Nature PMC OA / TDM",
        "FALSE",
        "Li et al. 2003 raw source.",
    ),
    "SRC-W08": ManifestMetadata(
        "10.1016/j.cell.2024.12.031",
        "39922191",
        "https://doi.org/10.1016/j.cell.2024.12.031",
        "CC BY 4.0",
        "TRUE",
        "Ma et al. 2025 raw source.",
    ),
    "SRC-W09": ManifestMetadata(
        "10.1016/j.cell.2024.12.032",
        "39922192",
        "https://doi.org/10.1016/j.cell.2024.12.032",
        "CC BY 4.0",
        "TRUE",
        "Park et al. 2025 raw source.",
    ),
    "SRC-W10": ManifestMetadata(
        "10.1016/j.cell.2025.01.042",
        "39970913",
        "https://doi.org/10.1016/j.cell.2025.01.042",
        "Elsevier OA User License 1.0",
        "FALSE",
        "Chen et al. 2025 raw source.",
    ),
    "SRC-W11": ManifestMetadata(
        "10.1038/s41467-025-60286-3",
        "40436893",
        "https://doi.org/10.1038/s41467-025-60286-3",
        "CC BY-NC-ND 4.0",
        "FALSE",
        "Catanzaro et al. 2025 raw source.",
    ),
    "SRC-W12": ManifestMetadata(
        "10.1038/s41564-025-02152-y",
        "41168429",
        "https://doi.org/10.1038/s41564-025-02152-y",
        "CC BY-NC-ND 4.0",
        "FALSE",
        "Liu et al. 2025 raw source.",
    ),
    "SRC-W13": ManifestMetadata(
        "10.1038/s41586-022-05513-3",
        "36477529",
        "https://doi.org/10.1038/s41586-022-05513-3",
        "CC BY 4.0",
        "TRUE",
        "Xiong et al. 2022 raw source.",
    ),
    "SRC-W14": ManifestMetadata(
        "10.1038/nature12005",
        "23486063",
        "https://doi.org/10.1038/nature12005",
        "Springer Nature PMC OA / TDM",
        "FALSE",
        "Raj et al. 2013 raw source.",
    ),
    "SRC-W15": ManifestMetadata(
        "10.1073/pnas.0409465102",
        "15897467",
        "https://doi.org/10.1073/pnas.0409465102",
        "PNAS",
        "FALSE",
        "Hofmann et al. 2005 raw source.",
    ),
    "SRC-W16": ManifestMetadata(
        "10.1016/j.bsheal.2024.09.002",
        "40078732",
        "https://doi.org/10.1016/j.bsheal.2024.09.002",
        "CC BY-NC-ND 4.0",
        "FALSE",
        "Jiang et al. 2024 candidate source.",
    ),
}


FILE_OVERRIDES: dict[str, tuple[tuple[str, ManifestMetadata], ...]] = {
    "SRC-W05": (
        (
            "MZ937000.1.fasta",
            ManifestMetadata(
                "10.1038/s41586-022-04532-4",
                "35172317",
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=MZ937000.1&rettype=fasta&retmode=text",
                "NCBI Public Domain",
                "TRUE",
                "Temmam et al. 2022 BANAL-20-52 complete genome (GenBank MZ937000.1).",
            ),
        ),
        (
            "MZ937001.1.fasta",
            ManifestMetadata(
                "10.1038/s41586-022-04532-4",
                "35172317",
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=MZ937001.1&rettype=fasta&retmode=text",
                "NCBI Public Domain",
                "TRUE",
                "Temmam et al. 2022 BANAL-20-103 complete genome (GenBank MZ937001.1).",
            ),
        ),
        (
            "MZ937003.2.fasta",
            ManifestMetadata(
                "10.1038/s41586-022-04532-4",
                "35172317",
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=MZ937003.2&rettype=fasta&retmode=text",
                "NCBI Public Domain",
                "TRUE",
                "Temmam et al. 2022 BANAL-20-236 complete genome (GenBank MZ937003.2).",
            ),
        ),
        (
            "AuthorCorrection",
            ManifestMetadata(
                "10.1038/s41586-022-05048-7",
                "35798954",
                "https://doi.org/10.1038/s41586-022-05048-7",
                "Springer Nature PMC OA / TDM",
                "FALSE",
                "Temmam et al. 2022 author correction.",
            ),
        ),
        (
            "Temmam2022_Correction",
            ManifestMetadata(
                "10.1038/s41586-022-05048-7",
                "35798954",
                "https://doi.org/10.1038/s41586-022-05048-7",
                "Springer Nature PMC OA / TDM",
                "FALSE",
                "Temmam et al. 2022 author correction.",
            ),
        ),
    ),
    "SRC-W06": (
        (
            "MT121216.1.fasta",
            ManifestMetadata(
                "10.1080/22221751.2021.1956373",
                "34263709",
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=MT121216.1&rettype=fasta&retmode=text",
                "NCBI Public Domain",
                "TRUE",
                "Guo et al. 2021 Pangolin-CoV-GD complete genome (GenBank MT121216.1).",
            ),
        ),
        (
            "MT072864.1.fasta",
            ManifestMetadata(
                "10.1080/22221751.2021.1956373",
                "34263709",
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=MT072864.1&rettype=fasta&retmode=text",
                "NCBI Public Domain",
                "TRUE",
                "Guo et al. 2021 Pangolin-CoV-GX complete genome (GenBank MT072864.1).",
            ),
        ),
        (
            "GWHBAUP01000000.fasta",
            ManifestMetadata(
                "10.1080/22221751.2021.1956373",
                "34263709",
                "https://download.cncb.ac.cn/gwh/Viruses/Severe_acute_respiratory_syndrome-related_coronavirus_7909_GWHBAUP01000000/GWHBAUP01000000.genome.fasta.gz",
                "NGDC GWH Open Access",
                "TRUE",
                "Guo et al. 2021 Bat SARSr-CoV RaTG15 (sample 7909) complete genome (NGDC GWHBAUP01000000).",
            ),
        ),
        (
            "2020.09.08",
            ManifestMetadata(
                "10.1038/s41559-021-01407-1",
                "33649547",
                "https://doi.org/10.1038/s41559-021-01407-1",
                "CC BY-NC-ND 4.0",
                "FALSE",
                "Yan et al. 2021 preprint fallback.",
            ),
        ),
    ),
    "SRC-W07": (
        (
            "science.1116480",
            ManifestMetadata(
                "10.1126/science.1116480",
                "16166518",
                "https://doi.org/10.1126/science.1116480",
                "AAAS",
                "FALSE",
                "Li et al. 2005 raw source.",
            ),
        ),
        (
            "41586_2013_Article_BFnature12711",
            ManifestMetadata(
                "10.1038/nature12711",
                "24270812",
                "https://doi.org/10.1038/nature12711",
                "Springer Nature PMC OA / TDM",
                "FALSE",
                "Ge et al. 2013 raw source.",
            ),
        ),
        (
            "2020.02.19",
            ManifestMetadata(
                "10.1038/s41586-020-2180-5",
                "32225176",
                "https://doi.org/10.1038/s41586-020-2180-5",
                "CC BY-NC-ND 4.0",
                "FALSE",
                "Lan et al. 2020 preprint fallback.",
            ),
        ),
    ),
    "SRC-W14": (
        (
            "Lu2013",
            ManifestMetadata(
                "10.1038/nature12328",
                "23831647",
                "https://doi.org/10.1038/nature12328",
                "Springer Nature PMC OA / TDM",
                "FALSE",
                "Lu et al. 2013 raw source.",
            ),
        ),
        (
            "Wang2014",
            ManifestMetadata(
                "10.1016/j.chom.2014.08.009",
                "25211075",
                "https://doi.org/10.1016/j.chom.2014.08.009",
                "Elsevier OA User License 1.0",
                "FALSE",
                "Wang et al. 2014 raw source.",
            ),
        ),
        (
            "supp_111",
            ManifestMetadata(
                "10.1016/j.chom.2014.08.009",
                "25211075",
                "https://doi.org/10.1016/j.chom.2014.08.009",
                "Elsevier OA User License 1.0",
                "FALSE",
                "Wang et al. 2014 supplementary raw source.",
            ),
        ),
        (
            "nature12328",
            ManifestMetadata(
                "10.1038/nature12328",
                "23831647",
                "https://doi.org/10.1038/nature12328",
                "Springer Nature PMC OA / TDM",
                "FALSE",
                "Lu et al. 2013 raw source.",
            ),
        ),
        (
            "pnas.201405889",
            ManifestMetadata(
                "10.1073/pnas.1405889111",
                "25114257",
                "https://doi.org/10.1073/pnas.1405889111",
                "PNAS",
                "FALSE",
                "Yang et al. 2014 raw source.",
            ),
        ),
        (
            "main.pdf",
            ManifestMetadata(
                "10.1016/j.chom.2014.08.009",
                "25211075",
                "https://doi.org/10.1016/j.chom.2014.08.009",
                "Elsevier OA User License 1.0",
                "FALSE",
                "Wang et al. 2014 raw source.",
            ),
        ),
        (
            "mmc",
            ManifestMetadata(
                "10.1016/j.chom.2014.08.009",
                "25211075",
                "https://doi.org/10.1016/j.chom.2014.08.009",
                "Elsevier OA User License 1.0",
                "FALSE",
                "Wang et al. 2014 supplementary raw source.",
            ),
        ),
        (
            "e00116-18",
            ManifestMetadata(
                "10.1128/JVI.00116-18",
                "29669833",
                "https://doi.org/10.1128/JVI.00116-18",
                "ASM Non-Commercial TDM",
                "FALSE",
                "Luo et al. 2018 raw source.",
            ),
        ),
    ),
    "SRC-W15": (
        (
            "zpq19970",
            ManifestMetadata(
                "10.1073/pnas.0908837106",
                "19901337",
                "https://doi.org/10.1073/pnas.0908837106",
                "PNAS",
                "FALSE",
                "Wu et al. 2009 raw source.",
            ),
        ),
        (
            "0908837106",
            ManifestMetadata(
                "10.1073/pnas.0908837106",
                "19901337",
                "https://doi.org/10.1073/pnas.0908837106",
                "PNAS",
                "FALSE",
                "Wu et al. 2009 supplementary raw source.",
            ),
        ),
        (
            "supp_106",
            ManifestMetadata(
                "10.1073/pnas.0908837106",
                "19901337",
                "https://doi.org/10.1073/pnas.0908837106",
                "PNAS",
                "FALSE",
                "Wu et al. 2009 supplementary raw source.",
            ),
        ),
        (
            "zjv12816",
            ManifestMetadata(
                "10.1128/JVI.00906-12",
                "22993147",
                "https://doi.org/10.1128/JVI.00906-12",
                "ASM Non-Commercial TDM",
                "FALSE",
                "Huynh et al. 2012 raw source.",
            ),
        ),
        (
            "JX537",
            ManifestMetadata(
                "10.1128/JVI.00906-12",
                "22993147",
                "https://doi.org/10.1128/JVI.00906-12",
                "ASM Non-Commercial TDM",
                "FALSE",
                "Huynh et al. 2012 sequence.",
            ),
        ),
        (
            "e01953-16",
            ManifestMetadata(
                "10.1128/JVI.01953-16",
                "28077633",
                "https://doi.org/10.1128/JVI.01953-16",
                "ASM Non-Commercial TDM",
                "FALSE",
                "Tao et al. 2017 raw source.",
            ),
        ),
        (
            "JVI.01953-16",
            ManifestMetadata(
                "10.1128/JVI.01953-16",
                "28077633",
                "https://doi.org/10.1128/JVI.01953-16",
                "ASM Non-Commercial TDM",
                "FALSE",
                "Tao et al. 2017 supplementary raw source.",
            ),
        ),
        (
            "supp_91",
            ManifestMetadata(
                "10.1128/JVI.01953-16",
                "28077633",
                "https://doi.org/10.1128/JVI.01953-16",
                "ASM Non-Commercial TDM",
                "FALSE",
                "Tao et al. 2017 supplementary raw source.",
            ),
        ),
        (
            "KY073",
            ManifestMetadata(
                "10.1128/JVI.01953-16",
                "28077633",
                "https://doi.org/10.1128/JVI.01953-16",
                "ASM Non-Commercial TDM",
                "FALSE",
                "Tao et al. 2017 sequence.",
            ),
        ),
    ),
}


def _source_id(relative_path: str) -> str:
    return relative_path.split("/", 1)[0].split("_", 1)[0]


def _metadata_for_path(relative_path: str) -> ManifestMetadata:
    source_id = _source_id(relative_path)
    if source_id in SOURCE_DEFAULTS:
        metadata = SOURCE_DEFAULTS[source_id]
        for match, override in FILE_OVERRIDES.get(source_id, ()):
            if match in relative_path:
                metadata = override
                break
        return metadata

    filename = Path(relative_path).name
    if source_id == "ANCHORS":
        if "/ncbi/" in relative_path:
            acc = re.search(
                r"([A-Z]+_[0-9]+(?:\.[0-9]+)?|[A-Z]{2,}[0-9]+(?:\.[0-9]+)?)",
                filename,
            )
            if acc is None:
                raise ValueError(f"Cannot parse NCBI accession from: {relative_path}")
            return ManifestMetadata(
                "N/A",
                "N/A",
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                f"?db=protein&id={acc.group(1)}&rettype=fasta&retmode=text",
                "NCBI Public Domain",
                "TRUE",
                "Reference anchor NCBI sequence.",
            )
        if "/uniprot/" in relative_path:
            acc = re.search(r"_([A-Z0-9]+)\.fasta$", filename)
            if acc is None:
                raise ValueError(f"Cannot parse UniProt accession from: {relative_path}")
            return ManifestMetadata(
                "N/A",
                "N/A",
                f"https://rest.uniprot.org/uniprotkb/{acc.group(1)}.fasta",
                "CC BY 4.0 (UniProt)",
                "TRUE",
                "Reference anchor UniProt sequence.",
            )
        if "/pdb/" in relative_path:
            pdb_id = re.match(r"([A-Z0-9]+)\.fasta$", filename)
            if pdb_id is None:
                raise ValueError(f"Cannot parse PDB ID from: {relative_path}")
            return ManifestMetadata(
                "N/A",
                "N/A",
                f"https://www.rcsb.org/fasta/entry/{pdb_id.group(1)}",
                "CC0 1.0 Universal (RCSB PDB)",
                "TRUE",
                "Reference anchor PDB sequence.",
            )

    if source_id == "DB-01":
        acc = re.search(r"([A-Z]{2}_[0-9]+(?:\.[0-9]+)?)\.fasta$", filename)
        if acc is None:
            raise ValueError(f"Cannot parse DB-01 accession from: {relative_path}")
        return ManifestMetadata(
            "N/A",
            "N/A",
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=protein&id={acc.group(1)}&rettype=fasta&retmode=text",
            "Public Domain",
            "TRUE",
            "NCBI protein raw source.",
        )
    if source_id == "DB-02":
        acc = re.search(r"_([A-Z0-9]+)\.fasta$", filename)
        if acc is None:
            raise ValueError(f"Cannot parse DB-02 accession from: {relative_path}")
        return ManifestMetadata(
            "N/A",
            "N/A",
            f"https://rest.uniprot.org/uniprotkb/{acc.group(1)}.fasta",
            "CC BY 4.0",
            "TRUE",
            "UniProt receptor raw source.",
        )
    if source_id == "DB-03":
        pdb_id = re.match(r"([A-Z0-9]+)\.cif$", filename)
        if pdb_id is None:
            raise ValueError(f"Cannot parse DB-03 PDB ID from: {relative_path}")
        return ManifestMetadata(
            "N/A",
            "N/A",
            f"https://files.rcsb.org/download/{pdb_id.group(1)}.cif",
            "CC0",
            "TRUE",
            "RCSB PDB raw structure.",
        )

    raise ValueError(f"Unsupported source_id in raw path: {relative_path}")


def build_manifest_rows(raw_dir: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for entry in scan_raw_directory(raw_dir):
        metadata = _metadata_for_path(entry.relative_path)
        source_id = _source_id(entry.relative_path)
        ymd = entry.parsed_retrieval_yyyymmdd
        if len(ymd) == 8 and ymd.isdigit():
            retrieval_date = f"{ymd[:4]}-{ymd[4:6]}-{ymd[6:8]}"
            record_version = f"raw-{ymd}"
        else:
            retrieval_date = "2026-12-25"
            record_version = "raw-20261225"
        row = {
            "source_id": source_id,
            "source_doi": metadata.source_doi,
            "source_pmid": metadata.source_pmid,
            "source_url": metadata.source_url,
            "retrieval_date": retrieval_date,
            "record_version": record_version,
            "relative_path": entry.relative_path,
            "file_size_bytes": str(entry.file_size_bytes),
            "file_sha256": entry.file_sha256,
            "source_license": metadata.source_license,
            "redistribution_allowed": metadata.redistribution_allowed,
            "notes": metadata.notes,
        }
        errors, _ = validate_source_manifest_row(row)
        if errors:
            raise ValueError(
                f"Manifest validation failed for {entry.relative_path}: "
                + "; ".join(errors)
            )
        rows.append(row)
    return rows


def write_manifest(rows: Sequence[dict[str, str]], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SOURCE_MANIFEST_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def write_manual_report(output_path: Path) -> None:
    rows = [
        {
            "source_id": "SRC-W01",
            "source_doi": "10.1038/s41586-022-04464-z",
            "source_pmid": "35114688",
            "pmcid": "PMC8967715",
            "url": "https://github.com/jbloomlab/SARSr-CoV_homolog_survey",
            "reason": "Pinned commit has no root LICENSE/COPYING file.",
            "license_note": "VERIFY_LICENSE_AT_COMMIT",
        },
        {
            "source_id": "SRC-W05",
            "source_doi": "10.1038/s41586-022-04532-4",
            "source_pmid": "35172317",
            "pmcid": "",
            "url": "https://doi.org/10.1038/s41586-022-04532-4",
            "reason": "Published source data are unavailable through PMC/Nature endpoints.",
            "license_note": "Springer Nature TDM",
        },
        {
            "source_id": "SRC-W06",
            "source_doi": "10.1038/s41559-021-01407-1",
            "source_pmid": "33649547",
            "pmcid": "",
            "url": "https://doi.org/10.1038/s41559-021-01407-1",
            "reason": "Published Nature source data remain unavailable; preprint fallback is present.",
            "license_note": "Springer Nature TDM",
        },
        {
            "source_id": "SRC-W07",
            "source_doi": "10.1038/s41586-020-2180-5",
            "source_pmid": "32225176",
            "pmcid": "",
            "url": "https://doi.org/10.1038/s41586-020-2180-5",
            "reason": "Published Nature PDF/source data remain unavailable; preprint fallback is present.",
            "license_note": "Springer Nature TDM",
        },
    ]
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = (
        "source_id",
        "source_doi",
        "source_pmid",
        "pmcid",
        "url",
        "reason",
        "license_note",
    )
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build the canonical Checkpoint 2.2 source manifest."
    )
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument(
        "--manifest-out",
        type=Path,
        default=Path("data/raw/source_manifest.csv"),
    )
    parser.add_argument(
        "--processed-copy",
        type=Path,
        default=Path("data/processed/source_manifest.csv"),
    )
    parser.add_argument(
        "--manual-out",
        type=Path,
        default=Path("data/processed/manual_download_required.csv"),
    )
    args = parser.parse_args(argv)

    rows = build_manifest_rows(args.raw_dir)
    write_manifest(rows, args.manifest_out)
    write_manifest(rows, args.processed_copy)
    write_manual_report(args.manual_out)
    print(f"Wrote {len(rows)} manifest rows to {args.manifest_out}")
    print(f"Wrote compatibility copy to {args.processed_copy}")
    print(f"Wrote manual report to {args.manual_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
