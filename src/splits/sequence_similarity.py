"""Exact global BLOSUM62 pairwise sequence identity and connected-component clustering (Checkpoint 3.1).

Computes the complete exact pairwise amino-acid sequence identity and coverage
matrix over the locked Phase 2 curated benchmark dataset (v1.1) using Biopython
PairwiseAligner (global BLOSUM62, open=-10.0, extend=-0.5), then constructs
deterministic single-linkage (connected-component) homology clusters across a
pre-registered identity ladder (30%..90%).

Guarantee:
  For every threshold T in SIMILARITY_THRESHOLDS, no two sequences assigned to
  different clusters have global identity (exact_matches / max(len_a, len_b)) >= T.

Outputs:
  - data/splits/pairwise_identity_v1.1.csv
  - data/splits/similarity_clusters_v1.1.csv
  - data/splits/similarity_summary_v1.1.json
"""

from __future__ import annotations

import argparse
import collections
import csv
from dataclasses import dataclass
import json
import logging
from pathlib import Path
import platform
import sys
from typing import Any, Mapping, Sequence

import Bio
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import (
    BENCHMARK_DATASET_COLUMNS,
    PROJECT_DATASET_VERSION,
    validate_columns,
)

ALIGNMENT_MODE: str = "global"
ALIGNMENT_MATRIX: str = "BLOSUM62"
ALIGNMENT_OPEN_GAP_SCORE: float = -10.0
ALIGNMENT_EXTEND_GAP_SCORE: float = -0.5

SIMILARITY_THRESHOLDS: tuple[float, ...] = (0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90)

PAIRWISE_IDENTITY_COLUMNS: tuple[str, ...] = (
    "uid_a",
    "uid_b",
    "anchor_a",
    "anchor_b",
    "len_a",
    "len_b",
    "aligned_positions",
    "exact_matches",
    "identity_max_len",
    "identity_aligned_cols",
    "identity_min_len",
    "coverage_max_len",
    "blosum62_score",
)

SIMILARITY_CLUSTERS_COLUMNS: tuple[str, ...] = (
    "unique_rbd_sequence_id",
    "virus_name",
    "reference_anchor_id",
    "subgenus_or_clade",
    "rbd_length",
    "binds_hACE2",
    "binds_hDPP4",
    "earliest_publication_year",
    "nearest_neighbor_uid",
    "nearest_neighbor_identity",
    "cluster_30",
    "cluster_40",
    "cluster_50",
    "cluster_60",
    "cluster_70",
    "cluster_80",
    "cluster_90",
)


@dataclass(frozen=True)
class PairwiseAlignmentMetrics:
    """Exact pairwise global alignment statistics between two RBD sequences."""

    len_a: int
    len_b: int
    aligned_positions: int
    exact_matches: int
    identity_max_len: float
    identity_aligned_cols: float
    identity_min_len: float
    coverage_max_len: float
    blosum62_score: float


def build_global_blosum62_aligner() -> PairwiseAligner:
    """Create the locked deterministic Biopython global BLOSUM62 aligner."""
    aligner = PairwiseAligner()
    aligner.mode = ALIGNMENT_MODE
    aligner.substitution_matrix = substitution_matrices.load(ALIGNMENT_MATRIX)
    aligner.open_gap_score = ALIGNMENT_OPEN_GAP_SCORE
    aligner.extend_gap_score = ALIGNMENT_EXTEND_GAP_SCORE
    return aligner


def compute_pairwise_alignment_metrics(
    seq_a: str,
    seq_b: str,
    aligner: PairwiseAligner | None = None,
) -> PairwiseAlignmentMetrics:
    """Compute exact global BLOSUM62 identity and coverage metrics for (seq_a, seq_b)."""
    sa = seq_a.strip().upper()
    sb = seq_b.strip().upper()
    if not sa or not sb:
        raise ValueError("Cannot align empty amino-acid sequence.")

    aln_tool = aligner or build_global_blosum62_aligner()
    alignment = aln_tool.align(sa, sb)[0]

    aligned_positions = 0
    exact_matches = 0
    for (a0, a1), (b0, b1) in zip(*alignment.aligned):
        seg_len = a1 - a0
        if seg_len != (b1 - b0):
            raise RuntimeError("Mismatched aligned block lengths from PairwiseAligner.")
        aligned_positions += seg_len
        for offset in range(seg_len):
            if sa[a0 + offset] == sb[b0 + offset]:
                exact_matches += 1

    max_len = max(len(sa), len(sb))
    min_len = min(len(sa), len(sb))
    id_max = exact_matches / max_len
    id_aln = (exact_matches / aligned_positions) if aligned_positions > 0 else 0.0
    id_min = exact_matches / min_len
    cov_max = aligned_positions / max_len

    return PairwiseAlignmentMetrics(
        len_a=len(sa),
        len_b=len(sb),
        aligned_positions=aligned_positions,
        exact_matches=exact_matches,
        identity_max_len=id_max,
        identity_aligned_cols=id_aln,
        identity_min_len=id_min,
        coverage_max_len=cov_max,
        blosum62_score=float(alignment.score),
    )


def compute_connected_component_clusters(
    uids: Sequence[str],
    identity_lookup: Mapping[tuple[str, str], float],
    threshold: float,
) -> dict[str, str]:
    """Partition uids into deterministic single-linkage clusters at `threshold`.

    Two sequences are linked whenever their pairwise global identity
    (identity_max_len) is >= threshold. Cluster IDs are deterministically named
    `C<pct>_<rank:02d>` sorted by the lexicographically smallest member UID so
    output is strictly permutation-invariant.
    """
    sorted_uids = sorted(uids)
    if len(sorted_uids) != len(set(sorted_uids)):
        raise ValueError("Duplicate unique_rbd_sequence_id passed to clustering.")

    parent: dict[str, str] = {u: u for u in sorted_uids}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x: str, y: str) -> None:
        rx, ry = find(x), find(y)
        if rx != ry:
            if rx < ry:
                parent[ry] = rx
            else:
                parent[rx] = ry

    for idx_a, ua in enumerate(sorted_uids):
        for ub in sorted_uids[idx_a + 1 :]:
            key = (ua, ub) if ua < ub else (ub, ua)
            pid = identity_lookup.get(key)
            if pid is None:
                raise KeyError(f"Missing pairwise identity for pair ({ua}, {ub}).")
            if pid >= threshold:
                union(ua, ub)

    components: dict[str, list[str]] = collections.defaultdict(list)
    for u in sorted_uids:
        components[find(u)].append(u)

    pct = int(round(threshold * 100))
    ordered_roots = sorted(components.keys(), key=lambda r: min(components[r]))
    assignment: dict[str, str] = {}
    for rank, root in enumerate(ordered_roots, start=1):
        cid = f"C{pct:02d}_{rank:02d}"
        for member in components[root]:
            assignment[member] = cid

    return assignment


def build_similarity_artifacts(
    benchmark_rows: Sequence[Mapping[str, str]],
    thresholds: Sequence[float] = SIMILARITY_THRESHOLDS,
) -> tuple[list[dict[str, str]], list[dict[str, str]], dict[str, Any]]:
    """Compute pairwise identity table, multi-threshold clusters, and audit summary."""
    # Sort deterministically by unique_rbd_sequence_id so output is order-invariant
    ordered = sorted(
        (
            {col: str(r.get(col, "")).strip() for col in BENCHMARK_DATASET_COLUMNS}
            for r in benchmark_rows
        ),
        key=lambda r: r["unique_rbd_sequence_id"],
    )
    uids = [r["unique_rbd_sequence_id"] for r in ordered]
    if len(uids) != len(set(uids)):
        raise ValueError("Duplicate unique_rbd_sequence_id in benchmark table.")

    aligner = build_global_blosum62_aligner()
    pairwise_rows: list[dict[str, str]] = []
    identity_lookup: dict[tuple[str, str], float] = {}
    best_neighbor: dict[str, tuple[float, str]] = {u: (-1.0, "") for u in uids}

    for i, ra in enumerate(ordered):
        ua = ra["unique_rbd_sequence_id"]
        sa = ra["rbd_sequence"]
        for rb in ordered[i + 1 :]:
            ub = rb["unique_rbd_sequence_id"]
            sb = rb["rbd_sequence"]
            metrics = compute_pairwise_alignment_metrics(sa, sb, aligner)
            key = (ua, ub)
            identity_lookup[key] = metrics.identity_max_len

            if metrics.identity_max_len > best_neighbor[ua][0] or (
                metrics.identity_max_len == best_neighbor[ua][0]
                and ub < best_neighbor[ua][1]
            ):
                best_neighbor[ua] = (metrics.identity_max_len, ub)
            if metrics.identity_max_len > best_neighbor[ub][0] or (
                metrics.identity_max_len == best_neighbor[ub][0]
                and ua < best_neighbor[ub][1]
            ):
                best_neighbor[ub] = (metrics.identity_max_len, ua)

            pairwise_rows.append(
                {
                    "uid_a": ua,
                    "uid_b": ub,
                    "anchor_a": ra["reference_anchor_id"],
                    "anchor_b": rb["reference_anchor_id"],
                    "len_a": str(metrics.len_a),
                    "len_b": str(metrics.len_b),
                    "aligned_positions": str(metrics.aligned_positions),
                    "exact_matches": str(metrics.exact_matches),
                    "identity_max_len": f"{metrics.identity_max_len:.6f}",
                    "identity_aligned_cols": f"{metrics.identity_aligned_cols:.6f}",
                    "identity_min_len": f"{metrics.identity_min_len:.6f}",
                    "coverage_max_len": f"{metrics.coverage_max_len:.6f}",
                    "blosum62_score": f"{metrics.blosum62_score:.1f}",
                }
            )

    # Cluster across all thresholds
    cluster_maps: dict[int, dict[str, str]] = {}
    for thr in thresholds:
        pct = int(round(thr * 100))
        cluster_maps[pct] = compute_connected_component_clusters(
            uids, identity_lookup, thr
        )

    cluster_rows: list[dict[str, str]] = []
    for r in ordered:
        uid = r["unique_rbd_sequence_id"]
        nn_id, nn_uid = best_neighbor[uid]
        crow = {
            "unique_rbd_sequence_id": uid,
            "virus_name": r["virus_name"],
            "reference_anchor_id": r["reference_anchor_id"],
            "subgenus_or_clade": r["subgenus_or_clade"],
            "rbd_length": r["rbd_length"],
            "binds_hACE2": r["binds_hACE2"],
            "binds_hDPP4": r["binds_hDPP4"],
            "earliest_publication_year": r["earliest_publication_year"],
            "nearest_neighbor_uid": nn_uid,
            "nearest_neighbor_identity": f"{nn_id:.6f}" if nn_id >= 0.0 else "",
        }
        for thr in thresholds:
            pct = int(round(thr * 100))
            crow[f"cluster_{pct:02d}"] = cluster_maps[pct][uid]
        cluster_rows.append(crow)

    # Verify strict inter-cluster upper bound invariant for every threshold
    threshold_summaries: dict[str, Any] = {}
    for thr in thresholds:
        pct = int(round(thr * 100))
        cmap = cluster_maps[pct]
        max_inter = 0.0
        for (ua, ub), pid in identity_lookup.items():
            if cmap[ua] != cmap[ub] and pid > max_inter:
                max_inter = pid
        if max_inter >= thr:
            raise RuntimeError(
                f"Clustering invariant violated at {pct}%: max_inter_cluster_identity={max_inter:.6f}"
            )

        def _subset_cluster_stats(label_col: str | None) -> dict[str, Any]:
            sub = (
                ordered
                if label_col is None
                else [r for r in ordered if r[label_col] in {"0", "1"}]
            )
            by_c: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
            for item in sub:
                by_c[cmap[item["unique_rbd_sequence_id"]]].append(item)
            sizes = sorted((len(v) for v in by_c.values()), reverse=True)
            out: dict[str, Any] = {
                "n_sequences": len(sub),
                "n_clusters": len(by_c),
                "largest_cluster_size": sizes[0] if sizes else 0,
                "top5_cluster_sizes": sizes[:5],
            }
            if label_col is not None:
                pos_c = sum(
                    1 for v in by_c.values() if any(x[label_col] == "1" for x in v)
                )
                neg_c = sum(
                    1 for v in by_c.values() if any(x[label_col] == "0" for x in v)
                )
                mixed_c = sum(
                    1
                    for v in by_c.values()
                    if any(x[label_col] == "1" for x in v)
                    and any(x[label_col] == "0" for x in v)
                )
                out["positive_bearing_clusters"] = pos_c
                out["negative_bearing_clusters"] = neg_c
                out["mixed_label_clusters"] = mixed_c
            return out

        threshold_summaries[f"{pct:02d}%"] = {
            "threshold": thr,
            "max_inter_cluster_identity": round(max_inter, 6),
            "all_benchmark": _subset_cluster_stats(None),
            "hACE2_binary": _subset_cluster_stats("binds_hACE2"),
            "hDPP4_binary": _subset_cluster_stats("binds_hDPP4"),
        }

    nn_vals = sorted(best_neighbor[u][0] for u in uids if best_neighbor[u][0] >= 0.0)
    summary: dict[str, Any] = {
        "dataset_version": PROJECT_DATASET_VERSION,
        "tool": {
            "python_version": platform.python_version(),
            "biopython_version": Bio.__version__,
            "aligner": "Bio.Align.PairwiseAligner",
            "mode": ALIGNMENT_MODE,
            "substitution_matrix": ALIGNMENT_MATRIX,
            "open_gap_score": ALIGNMENT_OPEN_GAP_SCORE,
            "extend_gap_score": ALIGNMENT_EXTEND_GAP_SCORE,
            "identity_definition": "exact_matches / max(len_a, len_b)",
            "clustering_linkage": "single_linkage_connected_components",
        },
        "n_unique_rbds": len(ordered),
        "n_unique_pairs": len(pairwise_rows),
        "nearest_neighbor_identity_stats": {
            "min": round(nn_vals[0], 6) if nn_vals else 0.0,
            "median": round(nn_vals[len(nn_vals) // 2], 6) if nn_vals else 0.0,
            "max": round(nn_vals[-1], 6) if nn_vals else 0.0,
            "count_ge_0.90": sum(1 for v in nn_vals if v >= 0.90),
            "count_ge_0.80": sum(1 for v in nn_vals if v >= 0.80),
            "count_ge_0.70": sum(1 for v in nn_vals if v >= 0.70),
        },
        "thresholds": threshold_summaries,
    }

    return pairwise_rows, cluster_rows, summary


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
    logger = logging.getLogger("splits.sequence_similarity")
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
            "Compute Checkpoint 3.1 exact BLOSUM62 pairwise sequence identity matrix "
            "and multi-threshold connected-component clusters."
        )
    )
    parser.add_argument(
        "--benchmark-csv",
        type=Path,
        default=Path(
            f"data/processed/coronaviridae_rbd_benchmark_{PROJECT_DATASET_VERSION}.csv"
        ),
    )
    parser.add_argument(
        "--benchmark-fasta",
        type=Path,
        default=Path(
            f"data/processed/coronaviridae_rbd_benchmark_{PROJECT_DATASET_VERSION}.fasta"
        ),
    )
    parser.add_argument(
        "--pairwise-out",
        type=Path,
        default=Path(f"data/splits/pairwise_identity_{PROJECT_DATASET_VERSION}.csv"),
    )
    parser.add_argument(
        "--clusters-out",
        type=Path,
        default=Path(f"data/splits/similarity_clusters_{PROJECT_DATASET_VERSION}.csv"),
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path(f"data/splits/similarity_summary_{PROJECT_DATASET_VERSION}.json"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint3_1_sequence_similarity.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    try:
        with args.benchmark_csv.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            if reader.fieldnames is None:
                raise ValueError(f"Empty benchmark CSV: {args.benchmark_csv}")
            missing = validate_columns(reader.fieldnames, BENCHMARK_DATASET_COLUMNS)
            if missing:
                raise ValueError(
                    f"Benchmark CSV missing required columns: {', '.join(missing)}"
                )
            bench_rows = list(reader)

        if args.benchmark_fasta is not None and args.benchmark_fasta.exists():
            with args.benchmark_fasta.open("r", encoding="utf-8") as fasta_handle:
                fasta_map = {
                    rec.id: str(rec.seq).strip().upper()
                    for rec in SeqIO.parse(fasta_handle, "fasta")
                }
            csv_map = {
                r["unique_rbd_sequence_id"]: r["rbd_sequence"].strip().upper()
                for r in bench_rows
            }
            if fasta_map != csv_map:
                raise ValueError(
                    "Mismatch between benchmark CSV and FASTA sequences prior to clustering."
                )

        output_paths = (args.pairwise_out, args.clusters_out, args.summary_out)
        if not args.allow_overwrite:
            existing = [p for p in output_paths if p.exists()]
            if existing:
                raise FileExistsError(
                    f"Refusing to overwrite existing file(s) without --allow-overwrite: "
                    f"{', '.join(str(p) for p in existing)}"
                )

        pairwise_rows, cluster_rows, summary = build_similarity_artifacts(bench_rows)

        _write_csv(
            pairwise_rows,
            PAIRWISE_IDENTITY_COLUMNS,
            args.pairwise_out,
            args.allow_overwrite,
        )
        _write_csv(
            cluster_rows,
            SIMILARITY_CLUSTERS_COLUMNS,
            args.clusters_out,
            args.allow_overwrite,
        )

        summary["input_benchmark_csv_sha256"] = compute_sha256(args.benchmark_csv)
        summary["output_artifact_sha256"] = {
            args.pairwise_out.as_posix(): compute_sha256(args.pairwise_out),
            args.clusters_out.as_posix(): compute_sha256(args.clusters_out),
        }

        args.summary_out.parent.mkdir(parents=True, exist_ok=True)
        args.summary_out.write_text(
            json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
        )

        logger.info(
            "Checkpoint 3.1 exact BLOSUM62 similarity matrix & clustering complete (%s).",
            PROJECT_DATASET_VERSION,
        )
        logger.info(
            "Sequences: %d | Unique pairs: %d | Nearest-neighbor identity: min=%.4f median=%.4f max=%.4f",
            summary["n_unique_rbds"],
            summary["n_unique_pairs"],
            summary["nearest_neighbor_identity_stats"]["min"],
            summary["nearest_neighbor_identity_stats"]["median"],
            summary["nearest_neighbor_identity_stats"]["max"],
        )
        for thr_key in ("50%", "70%", "80%", "90%"):
            t = summary["thresholds"][thr_key]
            logger.info(
                "Threshold %s -> all=%d clusters | hACE2=%d clusters (%d pos) | hDPP4=%d clusters (%d pos) | max_inter=%.4f",
                thr_key,
                t["all_benchmark"]["n_clusters"],
                t["hACE2_binary"]["n_clusters"],
                t["hACE2_binary"]["positive_bearing_clusters"],
                t["hDPP4_binary"]["n_clusters"],
                t["hDPP4_binary"]["positive_bearing_clusters"],
                t["max_inter_cluster_identity"],
            )
        return 0
    finally:
        _close_file_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
