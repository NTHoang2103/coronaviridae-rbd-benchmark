"""Generate locked, reproducible Phase 3 retrospective split indices (Checkpoint 3.2).

Reads the pre-registered configuration in data/splits/split_config_v1.1.yaml,
the Gate 2 approved benchmark table coronaviridae_rbd_benchmark_v1.1.csv, and
the exact BLOSUM62 similarity clusters in similarity_clusters_v1.1.csv, and
emits fixed, deterministic train/test split assignments across all four
retrospective protocols:
  1. random_stratified   (5-fold x 5 seeds, deduplicated on unique_rbd_sequence_id)
  2. sequence_similarity (StratifiedGroupKFold on single-linkage clusters: 80%, 70%, 50%)
  3. temporal            (earliest_publication_year <= 2020 primary; <= 2022 prospective)
  4. clade_held_out      (4-anchor LOCO for hACE2; Merbecovirus sub-clades + cross-clade
                          negative-only specificity audit for hDPP4)

Outputs:
  - data/splits/splits_random_stratified_v1.1.csv
  - data/splits/splits_sequence_similarity_v1.1.csv
  - data/splits/splits_temporal_v1.1.csv
  - data/splits/splits_clade_held_out_v1.1.csv
  - data/splits/split_index_manifest_v1.1.json
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
from pathlib import Path
import sys
from typing import Any, Mapping, Sequence

from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
import yaml

from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import (
    BENCHMARK_DATASET_COLUMNS,
    PROJECT_DATASET_VERSION,
    validate_columns,
)
from .sequence_similarity import SIMILARITY_CLUSTERS_COLUMNS

SPLIT_ASSIGNMENT_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "protocol",
    "variant",
    "target_receptor",
    "repeat_seed",
    "fold_id",
    "evaluation_mode",
    "unique_rbd_sequence_id",
    "label",
    "role",
    "group_key",
)


def _classify_evaluation_mode(test_pos: int, test_neg: int) -> str:
    """Assign an explicit evaluation_mode based on test class counts."""
    if test_pos == 0 and test_neg > 0:
        return "negative_only_specificity"
    if test_neg == 0 and test_pos > 0:
        return "positive_only_sensitivity"
    if test_pos == 1 or test_neg == 1:
        return "high_variance_single_positive" if test_pos == 1 else "high_variance_single_negative"
    return "standard_binary"


def _emit_fold_rows(
    *,
    dataset_version: str,
    protocol: str,
    variant: str,
    target_receptor: str,
    repeat_seed: int,
    fold_id: str,
    train_items: Sequence[Mapping[str, str]],
    test_items: Sequence[Mapping[str, str]],
    label_column: str,
    group_key_fn: Any,
    expected_eval_mode: str | None = None,
) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Build canonical split assignment rows and a fold metadata summary."""
    train_pos = sum(1 for r in train_items if r[label_column] == "1")
    train_neg = sum(1 for r in train_items if r[label_column] == "0")
    test_pos = sum(1 for r in test_items if r[label_column] == "1")
    test_neg = sum(1 for r in test_items if r[label_column] == "0")

    if train_pos == 0 or train_neg == 0:
        raise ValueError(
            f"Degenerate training fold {protocol}/{variant}/{target_receptor}/{fold_id}: "
            f"train_pos={train_pos}, train_neg={train_neg}"
        )

    eval_mode = expected_eval_mode or _classify_evaluation_mode(test_pos, test_neg)

    rows: list[dict[str, str]] = []
    for role, items in (("train", train_items), ("test", test_items)):
        for item in sorted(items, key=lambda r: r["unique_rbd_sequence_id"]):
            rows.append(
                {
                    "dataset_version": dataset_version,
                    "protocol": protocol,
                    "variant": variant,
                    "target_receptor": target_receptor,
                    "repeat_seed": str(repeat_seed),
                    "fold_id": fold_id,
                    "evaluation_mode": eval_mode,
                    "unique_rbd_sequence_id": item["unique_rbd_sequence_id"],
                    "label": item[label_column],
                    "role": role,
                    "group_key": str(group_key_fn(item)),
                }
            )

    meta = {
        "protocol": protocol,
        "variant": variant,
        "target_receptor": target_receptor,
        "repeat_seed": repeat_seed,
        "fold_id": fold_id,
        "evaluation_mode": eval_mode,
        "n_train": len(train_items),
        "train_pos": train_pos,
        "train_neg": train_neg,
        "n_test": len(test_items),
        "test_pos": test_pos,
        "test_neg": test_neg,
    }
    return rows, meta


def build_all_splits(
    benchmark_rows: Sequence[Mapping[str, str]],
    cluster_rows: Sequence[Mapping[str, str]],
    config: Mapping[str, Any],
) -> tuple[dict[str, list[dict[str, str]]], dict[str, Any]]:
    """Deterministically generate all 4 Phase 3 split tables and manifest summary."""
    dataset_version = str(config["dataset"]["version"])
    clusters_by_uid = {
        str(r["unique_rbd_sequence_id"]).strip(): dict(r) for r in cluster_rows
    }

    # Join benchmark rows with similarity clusters, deterministically sorted by UID
    records: list[dict[str, str]] = []
    for raw in sorted(
        benchmark_rows, key=lambda r: str(r["unique_rbd_sequence_id"]).strip()
    ):
        uid = str(raw["unique_rbd_sequence_id"]).strip()
        if uid not in clusters_by_uid:
            raise ValueError(f"Benchmark UID {uid!r} missing from similarity_clusters table.")
        merged = {col: str(raw.get(col, "")).strip() for col in BENCHMARK_DATASET_COLUMNS}
        for col in SIMILARITY_CLUSTERS_COLUMNS:
            if col.startswith("cluster_") or col.startswith("nearest_neighbor"):
                merged[col] = str(clusters_by_uid[uid][col]).strip()
        records.append(merged)

    targets_cfg = config["dataset"]["targets"]

    def binary_subset(target: str) -> tuple[list[dict[str, str]], str]:
        lcol = str(targets_cfg[target]["label_column"])
        valid = set(targets_cfg[target]["valid_binary_values"])
        sub = [r for r in records if r[lcol] in valid]
        return sub, lcol

    protocol_tables: dict[str, list[dict[str, str]]] = {
        "random_stratified": [],
        "sequence_similarity": [],
        "temporal": [],
        "clade_held_out": [],
    }
    fold_summaries: list[dict[str, Any]] = []
    infeasible_protocols: list[dict[str, Any]] = []

    # ------------------------------------------------------------------
    # 1. Random Stratified Split (Repeated 5-fold StratifiedKFold)
    # ------------------------------------------------------------------
    rand_cfg = config["protocols"]["random_stratified"]
    n_splits_rand = int(rand_cfg["n_splits"])
    seeds = [int(s) for s in rand_cfg["seeds"]]
    for target in rand_cfg["targets"]:
        sub, lcol = binary_subset(target)
        y = [int(r[lcol]) for r in sub]
        for seed in seeds:
            skf = StratifiedKFold(
                n_splits=n_splits_rand, shuffle=True, random_state=seed
            )
            for fold_idx, (tr_idx, te_idx) in enumerate(skf.split(sub, y)):
                tr_items = [sub[i] for i in tr_idx]
                te_items = [sub[i] for i in te_idx]
                frows, fmeta = _emit_fold_rows(
                    dataset_version=dataset_version,
                    protocol="random_stratified",
                    variant=f"random_{n_splits_rand}fold",
                    target_receptor=target,
                    repeat_seed=seed,
                    fold_id=f"fold_{fold_idx}",
                    train_items=tr_items,
                    test_items=te_items,
                    label_column=lcol,
                    group_key_fn=lambda r: r["unique_rbd_sequence_id"],
                )
                protocol_tables["random_stratified"].extend(frows)
                fold_summaries.append(fmeta)

    # ------------------------------------------------------------------
    # 2. Sequence-Similarity Split (Exact BLOSUM62 Single-Linkage GroupKFold)
    # ------------------------------------------------------------------
    sim_cfg = config["protocols"]["sequence_similarity"]
    sim_specs: list[Mapping[str, Any]] = [sim_cfg["primary"]] + list(
        sim_cfg.get("secondary_stricter", [])
    )
    for spec in sim_specs:
        thr = float(spec["threshold"])
        pct = int(round(thr * 100))
        ccol = str(spec["cluster_column"])
        variant = f"sim_{pct:02d}"
        for target in ("hACE2", "hDPP4"):
            tcfg = spec[target]
            if not bool(tcfg["feasible"]):
                infeasible_protocols.append(
                    {
                        "protocol": "sequence_similarity",
                        "variant": variant,
                        "target_receptor": target,
                        "reason": str(tcfg.get("infeasibility_reason", "infeasible")),
                    }
                )
                continue
            k = int(tcfg["n_splits"])
            sub, lcol = binary_subset(target)
            y = [int(r[lcol]) for r in sub]
            groups = [r[ccol] for r in sub]
            sgkf = StratifiedGroupKFold(n_splits=k, shuffle=False)
            for fold_idx, (tr_idx, te_idx) in enumerate(sgkf.split(sub, y, groups)):
                tr_items = [sub[i] for i in tr_idx]
                te_items = [sub[i] for i in te_idx]
                frows, fmeta = _emit_fold_rows(
                    dataset_version=dataset_version,
                    protocol="sequence_similarity",
                    variant=variant,
                    target_receptor=target,
                    repeat_seed=0,
                    fold_id=f"fold_{fold_idx}",
                    train_items=tr_items,
                    test_items=te_items,
                    label_column=lcol,
                    group_key_fn=lambda r, col=ccol: r[col],
                )
                protocol_tables["sequence_similarity"].extend(frows)
                fold_summaries.append(fmeta)

    # ------------------------------------------------------------------
    # 3. Temporal Split (earliest_publication_year cutoffs)
    # ------------------------------------------------------------------
    temp_cfg = config["protocols"]["temporal"]
    ycol = str(temp_cfg["year_column"])
    temp_specs = [temp_cfg["primary"], temp_cfg["secondary_prospective_2025"]]
    for spec in temp_specs:
        variant = str(spec["name"])
        tr_max = int(spec["train_max_year_inclusive"])
        te_min = int(spec["test_min_year_inclusive"])
        for target in spec["targets"]:
            sub, lcol = binary_subset(target)
            tr_items = [r for r in sub if int(r[ycol]) <= tr_max]
            te_items = [r for r in sub if int(r[ycol]) >= te_min]
            if len(tr_items) + len(te_items) != len(sub):
                raise ValueError(
                    f"Temporal split {variant}/{target} dropped records between "
                    f"train_max={tr_max} and test_min={te_min}."
                )
            frows, fmeta = _emit_fold_rows(
                dataset_version=dataset_version,
                protocol="temporal",
                variant=variant,
                target_receptor=target,
                repeat_seed=0,
                fold_id=f"train_le_{tr_max}_test_ge_{te_min}",
                train_items=tr_items,
                test_items=te_items,
                label_column=lcol,
                group_key_fn=lambda r, col=ycol: r[col],
            )
            protocol_tables["temporal"].extend(frows)
            fold_summaries.append(fmeta)

    # ------------------------------------------------------------------
    # 4. Clade-Held-Out Split (Taxonomic Generalization)
    # ------------------------------------------------------------------
    clade_cfg = config["protocols"]["clade_held_out"]

    # 4a. hACE2: 4-fold Leave-One-Anchor-Clade-Out (DEC-08 anchors)
    ace2_clade_cfg = clade_cfg["hACE2"]
    gcol = str(ace2_clade_cfg["grouping_column"])
    sub_ace2, lcol_ace2 = binary_subset("hACE2")
    for fold_spec in ace2_clade_cfg["folds"]:
        fid = str(fold_spec["fold_id"])
        held_out = set(fold_spec["held_out_values"])
        te_items = [r for r in sub_ace2 if r[gcol] in held_out]
        tr_items = [r for r in sub_ace2 if r[gcol] not in held_out]
        frows, fmeta = _emit_fold_rows(
            dataset_version=dataset_version,
            protocol="clade_held_out",
            variant="clade_anchor_loco",
            target_receptor="hACE2",
            repeat_seed=0,
            fold_id=fid,
            train_items=tr_items,
            test_items=te_items,
            label_column=lcol_ace2,
            group_key_fn=lambda r, col=gcol: r[col],
        )
        protocol_tables["clade_held_out"].extend(frows)
        fold_summaries.append(fmeta)

    # 4b. hDPP4: document full MERBECO_MERS LOCO infeasibility + sub-clade & specificity folds
    dpp4_clade_cfg = clade_cfg["hDPP4"]
    if not bool(dpp4_clade_cfg["full_anchor_loco_feasible"]):
        infeasible_protocols.append(
            {
                "protocol": "clade_held_out",
                "variant": "clade_anchor_loco",
                "target_receptor": "hDPP4",
                "reason": str(dpp4_clade_cfg["infeasibility_reason"]),
            }
        )

    sub_dpp4, lcol_dpp4 = binary_subset("hDPP4")
    for fold_spec in dpp4_clade_cfg["binary_folds"]:
        fid = str(fold_spec["fold_id"])
        test_subclades = set(fold_spec["test_subclades"])
        te_items = [r for r in sub_dpp4 if r["subgenus_or_clade"] in test_subclades]
        tr_items = [r for r in sub_dpp4 if r["subgenus_or_clade"] not in test_subclades]
        frows, fmeta = _emit_fold_rows(
            dataset_version=dataset_version,
            protocol="clade_held_out",
            variant="hdpp4_merbeco_subclade",
            target_receptor="hDPP4",
            repeat_seed=0,
            fold_id=fid,
            train_items=tr_items,
            test_items=te_items,
            label_column=lcol_dpp4,
            group_key_fn=lambda r: r["subgenus_or_clade"],
        )
        protocol_tables["clade_held_out"].extend(frows)
        fold_summaries.append(fmeta)

    for fold_spec in dpp4_clade_cfg["negative_only_specificity_folds"]:
        fid = str(fold_spec["fold_id"])
        test_anchors = set(fold_spec["test_anchors"])
        te_items = [r for r in sub_dpp4 if r["reference_anchor_id"] in test_anchors]
        tr_items = [r for r in sub_dpp4 if r["reference_anchor_id"] not in test_anchors]
        frows, fmeta = _emit_fold_rows(
            dataset_version=dataset_version,
            protocol="clade_held_out",
            variant="hdpp4_non_merbeco_specificity",
            target_receptor="hDPP4",
            repeat_seed=0,
            fold_id=fid,
            train_items=tr_items,
            test_items=te_items,
            label_column=lcol_dpp4,
            group_key_fn=lambda r: r["reference_anchor_id"],
            expected_eval_mode="negative_only_specificity",
        )
        protocol_tables["clade_held_out"].extend(frows)
        fold_summaries.append(fmeta)

    manifest: dict[str, Any] = {
        "dataset_version": dataset_version,
        "total_folds_generated": len(fold_summaries),
        "folds_by_protocol": {
            proto: sum(1 for f in fold_summaries if f["protocol"] == proto)
            for proto in protocol_tables
        },
        "rows_by_protocol": {proto: len(rows) for proto, rows in protocol_tables.items()},
        "infeasible_protocols": infeasible_protocols,
        "fold_summaries": fold_summaries,
    }
    return protocol_tables, manifest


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
    logger = logging.getLogger("splits.build_splits")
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
        description="Build locked Checkpoint 3.2 split index CSVs across all 4 protocols."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path(f"data/splits/split_config_{PROJECT_DATASET_VERSION}.yaml"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("data/splits"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint3_2_build_splits.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    try:
        config = yaml.safe_load(args.config.read_text(encoding="utf-8"))
        v = str(config["dataset"]["version"])
        bench_path = Path(config["dataset"]["benchmark_csv"])
        clusters_path = Path(config["sequence_similarity_clustering"]["similarity_clusters_csv"])

        # Pin input SHA-256 against locked config before generating splits
        actual_bench_sha = compute_sha256(bench_path)
        expected_bench_sha = str(config["dataset"]["benchmark_csv_sha256"])
        if actual_bench_sha != expected_bench_sha:
            raise ValueError(
                f"Benchmark CSV SHA-256 mismatch: disk={actual_bench_sha} vs config={expected_bench_sha}"
            )

        with bench_path.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            if r.fieldnames is None or validate_columns(r.fieldnames, BENCHMARK_DATASET_COLUMNS):
                raise ValueError(f"Invalid benchmark CSV schema: {bench_path}")
            bench_rows = list(r)
        with clusters_path.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            if r.fieldnames is None or validate_columns(r.fieldnames, SIMILARITY_CLUSTERS_COLUMNS):
                raise ValueError(f"Invalid clusters CSV schema: {clusters_path}")
            cluster_rows = list(r)

        protocol_tables, manifest = build_all_splits(bench_rows, cluster_rows, config)

        out_files = {
            proto: args.out_dir / f"splits_{proto}_{v}.csv"
            for proto in protocol_tables
        }
        manifest_path = args.out_dir / f"split_index_manifest_{v}.json"

        all_outputs = tuple(out_files.values()) + (manifest_path,)
        if not args.allow_overwrite:
            existing = [p for p in all_outputs if p.exists()]
            if existing:
                raise FileExistsError(
                    f"Refusing to overwrite existing split file(s) without --allow-overwrite: "
                    f"{', '.join(str(p) for p in existing)}"
                )

        sha_map: dict[str, str] = {}
        for proto, out_path in out_files.items():
            _write_csv(
                protocol_tables[proto],
                SPLIT_ASSIGNMENT_COLUMNS,
                out_path,
                args.allow_overwrite,
            )
            sha_map[out_path.as_posix()] = compute_sha256(out_path)

        manifest["split_config_path"] = args.config.as_posix()
        manifest["split_config_sha256"] = compute_sha256(args.config)
        manifest["benchmark_csv_sha256"] = actual_bench_sha
        manifest["split_file_sha256"] = dict(sorted(sha_map.items()))

        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8"
        )

        logger.info("Checkpoint 3.2 locked split generation complete (%s).", v)
        logger.info(
            "Total folds generated: %d | By protocol: %s",
            manifest["total_folds_generated"],
            manifest["folds_by_protocol"],
        )
        logger.info(
            "Infeasible protocols explicitly logged: %d (%s)",
            len(manifest["infeasible_protocols"]),
            [f"{x['protocol']}/{x['variant']}/{x['target_receptor']}" for x in manifest["infeasible_protocols"]],
        )
        return 0
    finally:
        _close_file_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
