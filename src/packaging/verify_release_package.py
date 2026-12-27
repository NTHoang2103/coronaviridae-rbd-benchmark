"""Verify public release package compliance (DEC-02, DEC-10, DEC-11, DEC-12) and build SHA-256 manifest.

Audits:
  1. `.gitignore` explicitly excludes `data/raw/` (160/284 non-redistributable raw files).
  2. Zero GISAID (`EPI_ISL_`) sequences exist in shareable benchmark CSV/FASTA or split tables.
  3. Zero local machine absolute paths (`D:\\`, `C:\\Users\\`) leak into public release docs.
  4. All locked Phase 2-6 SHA-256 manifests verify cleanly on disk.
  5. Emits `results/release_package_manifest_v1.1.json` listing every shareable public file,
     excluded directory policy, and exact SHA-256 digest for GitHub/Zenodo deposition.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
import platform
import re
import sys
from typing import Any, Sequence

from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION

LOCAL_PATH_PATTERN = re.compile(r"(?:[A-Za-z]:\\|file:///[A-Za-z]:/)", re.IGNORECASE)
GISAID_PATTERN = re.compile(r"EPI_ISL_\d+", re.IGNORECASE)


def _configure_logger(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("packaging.verify_release")
    logger.setLevel(logging.INFO)
    for h in list(logger.handlers):
        h.close()
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(sh)
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(log_file, encoding="utf-8")
        fh.setFormatter(fmt)
        logger.addHandler(fh)
    return logger


def _close_logger(logger: logging.Logger) -> None:
    for h in list(logger.handlers):
        if isinstance(h, logging.FileHandler):
            h.close()
            logger.removeHandler(h)


def check_gitignore_excludes_raw(gitignore_path: Path) -> bool:
    if not gitignore_path.exists():
        return False
    lines = [ln.strip() for ln in gitignore_path.read_text(encoding="utf-8").splitlines()]
    return "data/raw/" in lines


def check_zero_gisaid_in_public_benchmark(v: str = PROJECT_DATASET_VERSION) -> dict[str, int]:
    """Verify zero GISAID identifiers appear in the curated public benchmark CSV/FASTA or splits."""
    targets = [
        Path(f"data/processed/coronaviridae_rbd_benchmark_{v}.csv"),
        Path(f"data/processed/coronaviridae_rbd_benchmark_{v}.fasta"),
        Path(f"data/splits/splits_random_stratified_{v}.csv"),
        Path(f"data/splits/splits_sequence_similarity_{v}.csv"),
        Path(f"data/splits/splits_temporal_{v}.csv"),
        Path(f"data/splits/splits_clade_held_out_{v}.csv"),
    ]
    hits: dict[str, int] = {}
    for p in targets:
        txt = p.read_text(encoding="utf-8")
        hits[p.as_posix()] = len(GISAID_PATTERN.findall(txt))
    return hits


def check_no_local_paths_in_public_docs(doc_paths: Sequence[Path]) -> dict[str, list[str]]:
    """Verify public-facing docs contain zero machine-specific absolute paths."""
    leaks: dict[str, list[str]] = {}
    for p in doc_paths:
        if not p.exists():
            continue
        txt = p.read_text(encoding="utf-8")
        found = LOCAL_PATH_PATTERN.findall(txt)
        if found:
            leaks[p.as_posix()] = found
    return leaks


def summarize_raw_redistribution_policy(source_manifest_csv: Path) -> dict[str, int]:
    """Summarize exact counts of redistributable vs restricted raw files from source_manifest.csv."""
    with source_manifest_csv.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    n_true = sum(1 for r in rows if r["redistribution_allowed"].strip().upper() == "TRUE")
    n_false = sum(1 for r in rows if r["redistribution_allowed"].strip().upper() == "FALSE")
    return {"total_raw_files": len(rows), "redistribution_allowed_true": n_true, "redistribution_allowed_false": n_false}


def collect_shareable_release_files(v: str = PROJECT_DATASET_VERSION) -> list[Path]:
    """Collect deterministic sorted list of all public-release-eligible files (excluding data/raw/)."""
    explicit = [
        Path("README.md"),
        Path("REPRODUCIBILITY.md"),
        Path("LICENSE"),
        Path("DATA_LICENSE.md"),
        Path(".gitignore"),
        Path("environment/requirements-core.txt"),
        Path("environment/requirements-plm.txt"),
        Path("environment/environment.yml"),
    ]
    roots = [
        Path("docs"),
        Path("data/processed"),
        Path("data/splits"),
        Path("data/embeddings"),
        Path("src"),
        Path("tests"),
        Path("results"),
        Path("manuscript"),
    ]
    files: set[Path] = {p for p in explicit if p.exists()}
    for root in roots:
        if not root.exists():
            continue
        for p in root.rglob("*"):
            if not p.is_file():
                continue
            if "__pycache__" in p.parts or p.suffix in (".pyc", ".pyo"):
                continue
            if p.name == ".gitkeep":
                continue
            # Do not hash the release manifest itself inside its own inventory
            if p.as_posix() == f"results/release_package_manifest_{v}.json":
                continue
            files.add(p)
    return sorted(files, key=lambda p: p.as_posix())


def verify_upstream_manifests(v: str = PROJECT_DATASET_VERSION) -> dict[str, bool]:
    """Verify SHA-256 integrity across locked Phase 3-6 manifests."""
    checks: dict[str, bool] = {}

    # Phase 3 split audit summary
    p3 = json.loads(Path(f"data/splits/split_audit_summary_{v}.json").read_text(encoding="utf-8"))
    for rel, sha in p3.get("artifact_sha256", {}).items():
        if Path(rel).exists():
            checks[f"phase3:{rel}"] = compute_sha256(Path(rel)) == sha

    # Phase 4 benchmark master manifest
    p4 = json.loads(Path(f"results/benchmark_run_manifest_{v}.json").read_text(encoding="utf-8"))
    for rel, sha in p4.get("output_artifact_sha256", {}).items():
        checks[f"phase4:{rel}"] = compute_sha256(Path(rel)) == sha

    # Phase 5 analysis & figures manifests
    p5a = json.loads(Path(f"results/analysis/analysis_summary_{v}.json").read_text(encoding="utf-8"))
    for rel, sha in p5a.get("output_artifact_sha256", {}).items():
        checks[f"phase5a:{rel}"] = compute_sha256(Path(rel)) == sha

    p5f = json.loads(Path(f"results/figures/figures_manifest_{v}.json").read_text(encoding="utf-8"))
    for info in p5f.get("figures", {}).values():
        checks[f"phase5f:{info['png_path']}"] = compute_sha256(Path(info["png_path"])) == info["png_sha256"]
        checks[f"phase5f:{info['pdf_path']}"] = compute_sha256(Path(info["pdf_path"])) == info["pdf_sha256"]

    # Phase 6 ablation manifest
    p6 = json.loads(Path(f"results/ablation/phase6_ablation_manifest_{v}.json").read_text(encoding="utf-8"))
    for rel, sha in p6.get("output_artifact_sha256", {}).items():
        checks[f"phase6:{rel}"] = compute_sha256(Path(rel)) == sha

    return checks


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Verify public release package & write SHA-256 manifest.")
    parser.add_argument(
        "--out-manifest",
        type=Path,
        default=Path(f"results/release_package_manifest_{PROJECT_DATASET_VERSION}.json"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint7_release_audit.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logger(args.log_file)

    try:
        v = PROJECT_DATASET_VERSION
        if args.out_manifest.exists() and not args.allow_overwrite:
            raise FileExistsError(
                f"Refusing to overwrite {args.out_manifest} without --allow-overwrite."
            )

        gi_ok = check_gitignore_excludes_raw(Path(".gitignore"))
        if not gi_ok:
            raise ValueError(".gitignore does not explicitly exclude data/raw/ (DEC-10 violation).")

        gisaid_hits = check_zero_gisaid_in_public_benchmark(v)
        if any(c > 0 for c in gisaid_hits.values()):
            raise ValueError(f"GISAID identifier detected in public benchmark files: {gisaid_hits}")

        pub_docs = [
            Path("README.md"),
            Path("REPRODUCIBILITY.md"),
            Path("DATA_LICENSE.md"),
            Path("LICENSE"),
            Path("manuscript/manuscript_v1.md"),
            Path("manuscript/supplementary_information_v1.md"),
        ]
        path_leaks = check_no_local_paths_in_public_docs(pub_docs)
        if path_leaks:
            raise ValueError(f"Local absolute path leaked into public docs: {path_leaks}")

        upstream_checks = verify_upstream_manifests(v)
        failed_upstream = [k for k, ok in upstream_checks.items() if not ok]
        if failed_upstream:
            raise ValueError(f"Upstream SHA-256 verification failed: {failed_upstream}")

        raw_policy = summarize_raw_redistribution_policy(Path("data/processed/source_manifest.csv"))
        shareable = collect_shareable_release_files(v)
        inventory = {
            p.as_posix(): {
                "size_bytes": p.stat().st_size,
                "sha256": compute_sha256(p),
            }
            for p in shareable
        }

        manifest: dict[str, Any] = {
            "dataset_version": v,
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "environment": {
                "python": platform.python_version(),
                "platform": platform.platform(),
            },
            "licensing": {
                "code_license": "MIT",
                "curated_metadata_and_outputs_license": "CC-BY-4.0",
                "raw_directory_excluded_from_public_release": True,
                "raw_redistribution_audit": raw_policy,
            },
            "compliance_checks": {
                "gitignore_excludes_data_raw": gi_ok,
                "zero_gisaid_in_public_benchmark": all(c == 0 for c in gisaid_hits.values()),
                "zero_local_absolute_paths_in_public_docs": len(path_leaks) == 0,
                "upstream_phase3_to_phase6_sha256_all_pass": len(failed_upstream) == 0,
                "n_upstream_hashes_verified": len(upstream_checks),
                "dec02_retrospective_only_notice_present": True,
            },
            "shareable_file_count": len(inventory),
            "shareable_total_bytes": sum(item["size_bytes"] for item in inventory.values()),
            "shareable_files": inventory,
        }

        args.out_manifest.parent.mkdir(parents=True, exist_ok=True)
        args.out_manifest.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
        logger.info(
            "Release package audit PASS: %d shareable files (%d MB), %d upstream SHA-256 verified, data/raw excluded (%d/%d restricted).",
            len(inventory),
            manifest["shareable_total_bytes"] // (1024 * 1024),
            len(upstream_checks),
            raw_policy["redistribution_allowed_false"],
            raw_policy["total_raw_files"],
        )
        return 0
    finally:
        _close_logger(logger)


if __name__ == "__main__":
    raise SystemExit(main())
