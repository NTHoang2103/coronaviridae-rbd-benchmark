"""Independent leakage, disjointness, and homology-exposure auditor (Checkpoint 3.2).

Independently loads the locked Phase 3 split CSVs from disk and verifies every
Gate 3 invariant against:
  - data/processed/coronaviridae_rbd_benchmark_v1.1.csv
  - data/processed/duplicate_mapping.csv
  - data/splits/pairwise_identity_v1.1.csv
  - data/splits/similarity_clusters_v1.1.csv
  - data/splits/split_config_v1.1.yaml

Also computes exact nearest-neighbor train-test global BLOSUM62 sequence
identity statistics for every test sample across all 4 protocols to quantify
residual homology overlap in Random vs Similarity vs Temporal vs Clade splits.

Output:
  - data/splits/split_leakage_audit_v1.1.json
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import logging
from pathlib import Path
import statistics
import sys
from typing import Any, Mapping, Sequence

import yaml

from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns
from .build_splits import SPLIT_ASSIGNMENT_COLUMNS, build_all_splits


def _pair_key(ua: str, ub: str) -> tuple[str, str]:
    return (ua, ub) if ua < ub else (ub, ua)


def audit_split_tables(
    protocol_tables: Mapping[str, Sequence[Mapping[str, str]]],
    benchmark_rows: Sequence[Mapping[str, str]],
    duplicate_mapping_rows: Sequence[Mapping[str, str]],
    pairwise_rows: Sequence[Mapping[str, str]],
    cluster_rows: Sequence[Mapping[str, str]],
    config: Mapping[str, Any],
) -> dict[str, Any]:
    """Run exhaustive independent leakage & reproducibility checks across all folds."""
    bench_by_uid = {
        str(r["unique_rbd_sequence_id"]).strip(): dict(r) for r in benchmark_rows
    }
    clusters_by_uid = {
        str(r["unique_rbd_sequence_id"]).strip(): dict(r) for r in cluster_rows
    }

    # Map each unique_rbd_sequence_id to its duplicate_mapping record_ids & seq SHA-256
    dup_records_by_uid: dict[str, set[str]] = collections.defaultdict(set)
    dup_sha_by_uid: dict[str, set[str]] = collections.defaultdict(set)
    for d in duplicate_mapping_rows:
        uid = str(d["unique_rbd_sequence_id"]).strip()
        dup_records_by_uid[uid].add(str(d["record_id"]).strip())
        dup_sha_by_uid[uid].add(str(d["rbd_sequence_sha256"]).strip())

    # Load exact global pairwise identity matrix
    pid_lookup: dict[tuple[str, str], float] = {}
    for pw in pairwise_rows:
        ua = str(pw["uid_a"]).strip()
        ub = str(pw["uid_b"]).strip()
        pid_lookup[_pair_key(ua, ub)] = float(pw["identity_max_len"])

    targets_cfg = config["dataset"]["targets"]
    expected_uids_by_target: dict[str, set[str]] = {}
    label_col_by_target: dict[str, str] = {}
    for target, tcfg in targets_cfg.items():
        lcol = str(tcfg["label_column"])
        valid = set(tcfg["valid_binary_values"])
        label_col_by_target[target] = lcol
        expected_uids_by_target[target] = {
            uid for uid, row in bench_by_uid.items() if row[lcol] in valid
        }

    # Build lookup of protocol rules from config
    temp_cutoffs: dict[str, tuple[int, int]] = {}
    for key in ("primary", "secondary_prospective_2025"):
        spec = config["protocols"]["temporal"][key]
        temp_cutoffs[str(spec["name"])] = (
            int(spec["train_max_year_inclusive"]),
            int(spec["test_min_year_inclusive"]),
        )

    violations: list[str] = []
    fold_audits: list[dict[str, Any]] = []
    # Track test-set partition completeness across folds of CV protocols
    cv_test_partitions: dict[tuple[str, str, str, str], list[set[str]]] = (
        collections.defaultdict(list)
    )

    for proto_name, rows in sorted(protocol_tables.items()):
        by_fold: dict[tuple[str, str, str, str], list[Mapping[str, str]]] = (
            collections.defaultdict(list)
        )
        for row in rows:
            if str(row["protocol"]) != proto_name:
                violations.append(
                    f"Row protocol {row['protocol']!r} != table protocol {proto_name!r}"
                )
            fkey = (
                str(row["variant"]),
                str(row["target_receptor"]),
                str(row["repeat_seed"]),
                str(row["fold_id"]),
            )
            by_fold[fkey].append(row)

        for (variant, target, seed, fold_id), frows in sorted(by_fold.items()):
            tag = f"{proto_name}/{variant}/{target}/seed={seed}/{fold_id}"
            lcol = label_col_by_target[target]
            expected_uids = expected_uids_by_target[target]

            train_uids: list[str] = []
            test_uids: list[str] = []
            eval_modes: set[str] = set()

            for r in frows:
                uid = str(r["unique_rbd_sequence_id"]).strip()
                role = str(r["role"]).strip()
                lbl = str(r["label"]).strip()
                eval_modes.add(str(r["evaluation_mode"]).strip())

                if uid not in expected_uids:
                    violations.append(
                        f"{tag}: UID {uid} is not a strict binary sample for {target}."
                    )
                elif bench_by_uid[uid][lcol] != lbl:
                    violations.append(
                        f"{tag}: label mismatch for {uid} (split={lbl}, bench={bench_by_uid[uid][lcol]})."
                    )

                if role == "train":
                    train_uids.append(uid)
                elif role == "test":
                    test_uids.append(uid)
                else:
                    violations.append(f"{tag}: invalid role {role!r} for {uid}.")

            if len(eval_modes) != 1:
                violations.append(f"{tag}: inconsistent evaluation_modes {sorted(eval_modes)}.")
            eval_mode = next(iter(eval_modes)) if eval_modes else ""

            train_set = set(train_uids)
            test_set = set(test_uids)
            if len(train_set) != len(train_uids):
                violations.append(f"{tag}: duplicate UID inside train set.")
            if len(test_set) != len(test_uids):
                violations.append(f"{tag}: duplicate UID inside test set.")

            overlap = train_set & test_set
            if overlap:
                violations.append(f"{tag}: train/test UID overlap ({len(overlap)}): {sorted(overlap)[:5]}")

            union_set = train_set | test_set
            if union_set != expected_uids:
                violations.append(
                    f"{tag}: train U test ({len(union_set)}) != expected binary UIDs ({len(expected_uids)})."
                )

            # Duplicate-mapping & raw amino-acid sequence disjointness (Gate 3)
            train_seqs = {bench_by_uid[u]["rbd_sequence"] for u in train_set}
            test_seqs = {bench_by_uid[u]["rbd_sequence"] for u in test_set}
            if train_seqs & test_seqs:
                violations.append(f"{tag}: identical rbd_sequence leaked across train and test.")

            train_dup_recs = set().union(*(dup_records_by_uid[u] for u in train_set))
            test_dup_recs = set().union(*(dup_records_by_uid[u] for u in test_set))
            if train_dup_recs & test_dup_recs:
                violations.append(f"{tag}: duplicate_mapping record_id leaked across train and test.")

            train_shas = set().union(*(dup_sha_by_uid[u] for u in train_set))
            test_shas = set().union(*(dup_sha_by_uid[u] for u in test_set))
            if train_shas & test_shas:
                violations.append(f"{tag}: duplicate_mapping sequence SHA-256 leaked across train and test.")

            # Class count & evaluation_mode verification
            tr_pos = sum(1 for u in train_set if bench_by_uid[u][lcol] == "1")
            tr_neg = len(train_set) - tr_pos
            te_pos = sum(1 for u in test_set if bench_by_uid[u][lcol] == "1")
            te_neg = len(test_set) - te_pos
            if tr_pos < 1 or tr_neg < 1:
                violations.append(f"{tag}: degenerate train fold (pos={tr_pos}, neg={tr_neg}).")
            if eval_mode == "negative_only_specificity":
                if te_pos != 0 or te_neg == 0:
                    violations.append(
                        f"{tag}: negative_only_specificity expected 0 pos, got pos={te_pos}, neg={te_neg}."
                    )
            else:
                if te_pos < 1 or te_neg < 1:
                    violations.append(
                        f"{tag}: binary fold missing class in test (pos={te_pos}, neg={te_neg})."
                    )

            # Compute exact nearest-neighbor train identity for every test sequence
            nn_identities: list[float] = []
            for tu in sorted(test_set):
                best = max(
                    1.0 if tu == tru else pid_lookup[_pair_key(tu, tru)]
                    for tru in train_set
                )
                nn_identities.append(best)
            max_tt_id = max(nn_identities) if nn_identities else 0.0
            mean_tt_id = statistics.mean(nn_identities) if nn_identities else 0.0
            med_tt_id = statistics.median(nn_identities) if nn_identities else 0.0
            frac_ge_80 = (
                sum(1 for v in nn_identities if v >= 0.80) / len(nn_identities)
                if nn_identities
                else 0.0
            )
            frac_ge_90 = (
                sum(1 for v in nn_identities if v >= 0.90) / len(nn_identities)
                if nn_identities
                else 0.0
            )

            # Protocol-specific hard anti-leakage checks
            if proto_name == "sequence_similarity":
                pct = int(variant.split("_", 1)[1])
                thr = pct / 100.0
                ccol = f"cluster_{pct:02d}"
                tr_clusters = {clusters_by_uid[u][ccol] for u in train_set}
                te_clusters = {clusters_by_uid[u][ccol] for u in test_set}
                if tr_clusters & te_clusters:
                    violations.append(
                        f"{tag}: shared {ccol} cluster across train and test: {sorted(tr_clusters & te_clusters)}"
                    )
                if max_tt_id >= thr:
                    violations.append(
                        f"{tag}: similarity threshold violated (max_train_test_id={max_tt_id:.6f} >= {thr:.2f})."
                    )
                cv_test_partitions[(proto_name, variant, target, seed)].append(test_set)

            elif proto_name == "random_stratified":
                cv_test_partitions[(proto_name, variant, target, seed)].append(test_set)

            elif proto_name == "temporal":
                tr_max_cfg, te_min_cfg = temp_cutoffs[variant]
                obs_tr_max = max(int(bench_by_uid[u]["earliest_publication_year"]) for u in train_set)
                obs_te_min = min(int(bench_by_uid[u]["earliest_publication_year"]) for u in test_set)
                if obs_tr_max > tr_max_cfg or obs_te_min < te_min_cfg or obs_tr_max >= obs_te_min:
                    violations.append(
                        f"{tag}: temporal leakage (obs_tr_max={obs_tr_max}, obs_te_min={obs_te_min}, "
                        f"expected <= {tr_max_cfg} and >= {te_min_cfg})."
                    )

            elif proto_name == "clade_held_out":
                if variant in ("clade_anchor_loco", "hdpp4_non_merbeco_specificity"):
                    tr_anc = {bench_by_uid[u]["reference_anchor_id"] for u in train_set}
                    te_anc = {bench_by_uid[u]["reference_anchor_id"] for u in test_set}
                    if tr_anc & te_anc:
                        violations.append(
                            f"{tag}: shared reference_anchor_id across train and test: {sorted(tr_anc & te_anc)}"
                        )
                    if variant == "clade_anchor_loco":
                        cv_test_partitions[(proto_name, variant, target, seed)].append(test_set)
                elif variant == "hdpp4_merbeco_subclade":
                    tr_sc = {bench_by_uid[u]["subgenus_or_clade"] for u in train_set}
                    te_sc = {bench_by_uid[u]["subgenus_or_clade"] for u in test_set}
                    if tr_sc & te_sc:
                        violations.append(
                            f"{tag}: shared subgenus_or_clade across train and test: {sorted(tr_sc & te_sc)}"
                        )
                    tr_c80 = {clusters_by_uid[u]["cluster_80"] for u in train_set}
                    te_c80 = {clusters_by_uid[u]["cluster_80"] for u in test_set}
                    if tr_c80 & te_c80:
                        violations.append(
                            f"{tag}: coherent subclade split broke cluster_80 across train/test: "
                            f"{sorted(tr_c80 & te_c80)}"
                        )
                    cv_test_partitions[(proto_name, "hdpp4_full_clade_partition", target, seed)].append(
                        test_set
                    )
                if variant == "hdpp4_non_merbeco_specificity":
                    cv_test_partitions[(proto_name, "hdpp4_full_clade_partition", target, seed)].append(
                        test_set
                    )

            fold_audits.append(
                {
                    "protocol": proto_name,
                    "variant": variant,
                    "target_receptor": target,
                    "repeat_seed": int(seed),
                    "fold_id": fold_id,
                    "evaluation_mode": eval_mode,
                    "n_train": len(train_set),
                    "train_pos": tr_pos,
                    "train_neg": tr_neg,
                    "n_test": len(test_set),
                    "test_pos": te_pos,
                    "test_neg": te_neg,
                    "max_train_test_identity": round(max_tt_id, 6),
                    "mean_test_nn_train_identity": round(mean_tt_id, 6),
                    "median_test_nn_train_identity": round(med_tt_id, 6),
                    "frac_test_ge_80pct_train_nn": round(frac_ge_80, 4),
                    "frac_test_ge_90pct_train_nn": round(frac_ge_90, 4),
                }
            )

    # Verify every CV partition covers 100% of samples cleanly with disjoint test folds
    for (proto, variant, target, seed), fold_sets in sorted(cv_test_partitions.items()):
        total_seen: set[str] = set()
        for fset in fold_sets:
            if total_seen & fset:
                violations.append(
                    f"CV overlap across test folds in {proto}/{variant}/{target}/seed={seed}"
                )
            total_seen |= fset
        if total_seen != expected_uids_by_target[target]:
            violations.append(
                f"CV test union incomplete in {proto}/{variant}/{target}/seed={seed}: "
                f"{len(total_seen)} != {len(expected_uids_by_target[target])}"
            )

    # Independent reproducibility check: regenerate in memory & compare exact rows
    rebuilt_tables, _ = build_all_splits(benchmark_rows, cluster_rows, config)
    reproducible = True
    for proto_name, expected_rows in rebuilt_tables.items():
        actual_rows = [
            {col: str(r.get(col, "")).strip() for col in SPLIT_ASSIGNMENT_COLUMNS}
            for r in protocol_tables.get(proto_name, [])
        ]
        if actual_rows != expected_rows:
            reproducible = False
            violations.append(
                f"Reproducibility mismatch: on-disk splits_{proto_name} differs from deterministic rebuild."
            )

    # Aggregate protocol-level train-test sequence similarity exposure summary
    by_proto_variant_target: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for fa in fold_audits:
        key = f"{fa['protocol']}/{fa['variant']}/{fa['target_receptor']}"
        by_proto_variant_target[key].append(fa)

    homology_exposure_summary: dict[str, dict[str, Any]] = {}
    for key, flist in sorted(by_proto_variant_target.items()):
        homology_exposure_summary[key] = {
            "n_folds": len(flist),
            "max_train_test_identity": round(
                max(f["max_train_test_identity"] for f in flist), 6
            ),
            "mean_of_fold_mean_nn_identity": round(
                statistics.mean(f["mean_test_nn_train_identity"] for f in flist), 6
            ),
            "mean_frac_test_ge_80pct": round(
                statistics.mean(f["frac_test_ge_80pct_train_nn"] for f in flist), 4
            ),
            "mean_frac_test_ge_90pct": round(
                statistics.mean(f["frac_test_ge_90pct_train_nn"] for f in flist), 4
            ),
        }

    return {
        "dataset_version": str(config["dataset"]["version"]),
        "total_folds_audited": len(fold_audits),
        "violations_count": len(violations),
        "violations": violations,
        "reproducibility_verified": reproducible,
        "all_leakage_checks_passed": (len(violations) == 0 and reproducible),
        "protocol_homology_exposure_summary": homology_exposure_summary,
        "fold_audits": fold_audits,
    }


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("splits.audit_splits")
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
        description="Independently audit Checkpoint 3.2 split files for leakage and reproducibility."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path(f"data/splits/split_config_{PROJECT_DATASET_VERSION}.yaml"),
    )
    parser.add_argument(
        "--splits-dir",
        type=Path,
        default=Path("data/splits"),
    )
    parser.add_argument(
        "--audit-out",
        type=Path,
        default=Path(f"data/splits/split_leakage_audit_{PROJECT_DATASET_VERSION}.json"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint3_2_audit_splits.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    try:
        config = yaml.safe_load(args.config.read_text(encoding="utf-8"))
        v = str(config["dataset"]["version"])

        bench_path = Path(config["dataset"]["benchmark_csv"])
        dup_path = Path(config["dataset"]["duplicate_mapping_csv"])
        pw_path = Path(config["sequence_similarity_clustering"]["pairwise_identity_csv"])
        cl_path = Path(config["sequence_similarity_clustering"]["similarity_clusters_csv"])

        with bench_path.open("r", encoding="utf-8", newline="") as f:
            bench_rows = list(csv.DictReader(f))
        with dup_path.open("r", encoding="utf-8", newline="") as f:
            dup_rows = list(csv.DictReader(f))
        with pw_path.open("r", encoding="utf-8", newline="") as f:
            pw_rows = list(csv.DictReader(f))
        with cl_path.open("r", encoding="utf-8", newline="") as f:
            cl_rows = list(csv.DictReader(f))

        protocol_tables: dict[str, list[dict[str, str]]] = {}
        manifest_path = args.splits_dir / f"split_index_manifest_{v}.json"
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

        for proto in ("random_stratified", "sequence_similarity", "temporal", "clade_held_out"):
            sp = args.splits_dir / f"splits_{proto}_{v}.csv"
            actual_sha = compute_sha256(sp)
            expected_sha = manifest["split_file_sha256"].get(sp.as_posix())
            if expected_sha and actual_sha != expected_sha:
                raise ValueError(
                    f"SHA-256 drift in {sp}: disk={actual_sha} != manifest={expected_sha}"
                )
            with sp.open("r", encoding="utf-8", newline="") as f:
                r = csv.DictReader(f)
                if r.fieldnames is None or validate_columns(
                    r.fieldnames, SPLIT_ASSIGNMENT_COLUMNS
                ):
                    raise ValueError(f"Invalid split CSV columns in {sp}")
                protocol_tables[proto] = list(r)

        report = audit_split_tables(
            protocol_tables, bench_rows, dup_rows, pw_rows, cl_rows, config
        )

        if args.audit_out.exists() and not args.allow_overwrite:
            raise FileExistsError(
                f"Refusing to overwrite existing audit file without --allow-overwrite: {args.audit_out}"
            )
        args.audit_out.parent.mkdir(parents=True, exist_ok=True)
        args.audit_out.write_text(
            json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8"
        )

        logger.info(
            "Checkpoint 3.2 independent split leakage audit complete (%s).", v
        )
        logger.info(
            "Folds audited: %d | Violations: %d | Reproducible: %s | ALL PASSED: %s",
            report["total_folds_audited"],
            report["violations_count"],
            report["reproducibility_verified"],
            report["all_leakage_checks_passed"],
        )
        for key, stats in report["protocol_homology_exposure_summary"].items():
            logger.info(
                "  %-46s | folds=%2d | max_id=%.4f | mean_nn=%.4f | >=80%%=%.1f%% | >=90%%=%.1f%%",
                key,
                stats["n_folds"],
                stats["max_train_test_identity"],
                stats["mean_of_fold_mean_nn_identity"],
                stats["mean_frac_test_ge_80pct"] * 100,
                stats["mean_frac_test_ge_90pct"] * 100,
            )
        return 0 if report["all_leakage_checks_passed"] else 1
    finally:
        _close_file_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
