"""Read-only inspector and SHA-256 auditor for data/raw/ (Checkpoint 2.1).

Computes cryptographic hashes of raw source files without modifying data/raw/,
validates DEC-11 directory naming (<source_id>_<YYYYMMDD>), and optionally
cross-checks an existing source_manifest.csv for drift or untracked files.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import hashlib
import logging
from pathlib import Path
import sys
from typing import Sequence

from .schemas import (
    RAW_SOURCE_DIR_PATTERN,
    SOURCE_MANIFEST_COLUMNS,
    validate_source_manifest_row,
)

IGNORED_FILENAMES: frozenset[str] = frozenset(
    {".gitkeep", ".DS_Store", "Thumbs.db", "source_manifest.csv"}
)


@dataclass(frozen=True)
class RawFileEntry:
    """Observed file metadata under data/raw/."""

    relative_path: str
    top_level_dir: str
    parsed_source_id: str
    parsed_retrieval_yyyymmdd: str
    naming_valid: bool
    file_size_bytes: int
    file_sha256: str


@dataclass(frozen=True)
class ManifestAuditResult:
    """Summary of read-only comparison between data/raw/ and a manifest."""

    raw_files_count: int
    non_standard_paths: tuple[str, ...]
    manifest_rows_count: int
    manifest_schema_errors: tuple[str, ...]
    manifest_warnings: tuple[str, ...]
    missing_from_disk: tuple[str, ...]
    untracked_on_disk: tuple[str, ...]
    sha256_mismatches: tuple[str, ...]

    @property
    def is_clean(self) -> bool:
        return (
            not self.non_standard_paths
            and not self.manifest_schema_errors
            and not self.missing_from_disk
            and not self.untracked_on_disk
            and not self.sha256_mismatches
        )


def compute_sha256(file_path: Path, chunk_size: int = 65536) -> str:
    """Compute lowercase hexadecimal SHA-256 digest of a file in chunks."""
    digest = hashlib.sha256()
    with file_path.open("rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def scan_raw_directory(raw_dir: Path) -> list[RawFileEntry]:
    """Recursively scan raw_dir (read-only) and return sorted RawFileEntry records."""
    if not raw_dir.exists():
        raise FileNotFoundError(f"Raw data directory does not exist: {raw_dir}")
    if not raw_dir.is_dir():
        raise NotADirectoryError(f"Expected directory at: {raw_dir}")

    entries: list[RawFileEntry] = []
    for path in sorted(raw_dir.rglob("*")):
        if not path.is_file():
            continue
        if path.name in IGNORED_FILENAMES:
            continue

        rel = path.relative_to(raw_dir)
        rel_posix = rel.as_posix()
        parts = rel.parts
        if len(parts) >= 2:
            top_dir = parts[0]
            match = RAW_SOURCE_DIR_PATTERN.match(top_dir)
            if match:
                source_id, yyyymmdd = match.group(1), match.group(2)
                naming_valid = True
            else:
                source_id, yyyymmdd = "UNKNOWN", "UNKNOWN"
                naming_valid = False
        else:
            top_dir = ""
            source_id, yyyymmdd = "UNKNOWN", "UNKNOWN"
            naming_valid = False

        entries.append(
            RawFileEntry(
                relative_path=rel_posix,
                top_level_dir=top_dir,
                parsed_source_id=source_id,
                parsed_retrieval_yyyymmdd=yyyymmdd,
                naming_valid=naming_valid,
                file_size_bytes=path.stat().st_size,
                file_sha256=compute_sha256(path),
            )
        )
    return entries


def audit_against_manifest(
    raw_dir: Path, manifest_path: Path | None = None
) -> tuple[list[RawFileEntry], ManifestAuditResult]:
    """Audit raw_dir naming/hashes and optionally cross-check a source_manifest.csv."""
    entries = scan_raw_directory(raw_dir)
    non_standard = tuple(e.relative_path for e in entries if not e.naming_valid)
    disk_map = {e.relative_path: e for e in entries}

    if manifest_path is None:
        return entries, ManifestAuditResult(
            raw_files_count=len(entries),
            non_standard_paths=non_standard,
            manifest_rows_count=0,
            manifest_schema_errors=(),
            manifest_warnings=(),
            missing_from_disk=(),
            untracked_on_disk=(),
            sha256_mismatches=(),
        )

    if not manifest_path.exists():
        raise FileNotFoundError(f"Manifest file does not exist: {manifest_path}")

    schema_errors: list[str] = []
    warnings: list[str] = []
    manifest_map: dict[str, dict[str, str]] = {}

    with manifest_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            schema_errors.append("Manifest CSV has no header row.")
        else:
            missing_cols = [
                c for c in SOURCE_MANIFEST_COLUMNS if c not in reader.fieldnames
            ]
            if missing_cols:
                schema_errors.append(
                    f"Manifest CSV missing required columns: {', '.join(missing_cols)}"
                )
        for idx, row in enumerate(reader, start=2):
            row_errs, row_warns = validate_source_manifest_row(row)
            for err in row_errs:
                schema_errors.append(f"Row {idx}: {err}")
            for warn in row_warns:
                warnings.append(f"Row {idx}: {warn}")
            rel = str(row.get("relative_path", "")).strip()
            if rel:
                if rel in manifest_map:
                    schema_errors.append(
                        f"Row {idx}: Duplicate relative_path in manifest: {rel}"
                    )
                manifest_map[rel] = row

    missing_from_disk = tuple(sorted(set(manifest_map.keys()) - set(disk_map.keys())))
    untracked_on_disk = tuple(sorted(set(disk_map.keys()) - set(manifest_map.keys())))
    sha_mismatches: list[str] = []
    for rel, mrow in sorted(manifest_map.items()):
        if rel in disk_map:
            expected_sha = str(mrow.get("file_sha256", "")).strip().lower()
            actual_sha = disk_map[rel].file_sha256.lower()
            if expected_sha != actual_sha:
                sha_mismatches.append(
                    f"{rel} (manifest={expected_sha[:12]}..., disk={actual_sha[:12]}...)"
                )

    result = ManifestAuditResult(
        raw_files_count=len(entries),
        non_standard_paths=non_standard,
        manifest_rows_count=len(manifest_map),
        manifest_schema_errors=tuple(schema_errors),
        manifest_warnings=tuple(warnings),
        missing_from_disk=missing_from_disk,
        untracked_on_disk=untracked_on_disk,
        sha256_mismatches=tuple(sha_mismatches),
    )
    return entries, result


def write_inventory_csv(
    entries: Sequence[RawFileEntry], output_path: Path, allow_overwrite: bool = False
) -> None:
    """Write observed raw file inventory CSV; refuses overwrite unless allowed."""
    if output_path.exists() and not allow_overwrite:
        raise FileExistsError(
            f"Refusing to overwrite existing file without --allow-overwrite: {output_path}"
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = (
        "relative_path",
        "top_level_dir",
        "parsed_source_id",
        "parsed_retrieval_yyyymmdd",
        "naming_valid",
        "file_size_bytes",
        "file_sha256",
    )
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for entry in entries:
            writer.writerow(
                {
                    "relative_path": entry.relative_path,
                    "top_level_dir": entry.top_level_dir,
                    "parsed_source_id": entry.parsed_source_id,
                    "parsed_retrieval_yyyymmdd": entry.parsed_retrieval_yyyymmdd,
                    "naming_valid": entry.naming_valid,
                    "file_size_bytes": entry.file_size_bytes,
                    "file_sha256": entry.file_sha256,
                }
            )


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("curation.inspect_sources")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")

    stream_handler = logging.StreamHandler(sys.stdout)
    stream_handler.setFormatter(formatter)
    logger.addHandler(stream_handler)

    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        file_handler = logging.FileHandler(log_file, encoding="utf-8")
        file_handler.setFormatter(formatter)
        logger.addHandler(file_handler)
    return logger


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Read-only SHA-256 and provenance audit of data/raw/."
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw"),
        help="Path to immutable raw data directory (default: data/raw).",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=None,
        help="Optional existing source_manifest.csv to cross-check.",
    )
    parser.add_argument(
        "--write-inventory",
        type=Path,
        default=None,
        help="Optional path to write observed raw file inventory CSV.",
    )
    parser.add_argument(
        "--allow-overwrite",
        action="store_true",
        help="Allow overwriting --write-inventory if it already exists.",
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=None,
        help="Optional log output path (e.g., logs/inspect_sources.log).",
    )
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    entries, result = audit_against_manifest(args.raw_dir, args.manifest)
    logger.info("Scanned raw directory: %s", args.raw_dir)
    logger.info("Observed raw files (excluding ignored markers): %d", result.raw_files_count)

    if result.non_standard_paths:
        logger.warning(
            "Non-standard DEC-11 raw paths (%d): %s",
            len(result.non_standard_paths),
            ", ".join(result.non_standard_paths),
        )
    if args.manifest is not None:
        logger.info("Manifest rows audited (%s): %d", args.manifest, result.manifest_rows_count)
        for warn in result.manifest_warnings:
            logger.warning("Manifest warning: %s", warn)
        for err in result.manifest_schema_errors:
            logger.error("Manifest schema error: %s", err)
        if result.missing_from_disk:
            logger.error("Missing from disk (%d): %s", len(result.missing_from_disk), ", ".join(result.missing_from_disk))
        if result.untracked_on_disk:
            logger.error("Untracked on disk (%d): %s", len(result.untracked_on_disk), ", ".join(result.untracked_on_disk))
        if result.sha256_mismatches:
            logger.error("SHA-256 mismatches (%d): %s", len(result.sha256_mismatches), ", ".join(result.sha256_mismatches))

    if args.write_inventory is not None:
        write_inventory_csv(entries, args.write_inventory, allow_overwrite=args.allow_overwrite)
        logger.info("Wrote observed inventory CSV to: %s", args.write_inventory)

    logger.info("Audit clean: %s", result.is_clean)
    return 0 if result.is_clean else 1


if __name__ == "__main__":
    raise SystemExit(main())
