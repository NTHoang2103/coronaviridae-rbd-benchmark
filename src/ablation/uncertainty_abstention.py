"""Checkpoint 6.2B: Uncertainty quantification & selective prediction (abstention) evaluation.

Evaluates 6 strictly train-fold-fitted uncertainty / OOD scoring methods across all 22
Phase 4 models x 14 protocol/target variants using locked Checkpoint 6.2A predictions:
  1. prob_entropy_uncal        (binary entropy on uncalibrated Phase 4 probabilities)
  2. homology_distance         (1 - train_nn BLOSUM62 identity; evaluated on uncalibrated preds)
  3. embedding_ood_cosine      (train-fold StandardScaler nearest cosine distance; 19 vector models)
  4. embedding_ood_mahalanobis (train-fold ridge-shrunk Mahalanobis distance; 19 vector models)
  5. prob_entropy_platt        (binary entropy on Platt-calibrated probabilities)
  6. combined_platt_homology   (0.5 * H(p_platt) + 0.5 * homology_distance; Platt preds)

Outputs:
  - results/ablation/abstention_risk_coverage_v1.1.csv
  - logs/checkpoint6_2_abstention.log
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
from pathlib import Path
import statistics
import time
from typing import Any, Mapping, Sequence

import numpy as np

from src.benchmark.evaluator import (
    FoldSpec,
    load_benchmark_config,
    load_locked_benchmark_and_folds,
    write_csv_atomic,
)
from src.benchmark.features import (
    build_aac_dpc_physchem_matrix,
    load_pairwise_identity_lookup,
)
from src.benchmark.metrics import format_metric
from src.curation.schemas import PROJECT_DATASET_VERSION
from .common import (
    TrainFoldEmbeddingOODScorer,
    close_logger_handlers,
    compute_binary_entropy,
    compute_risk_coverage_points,
    compute_tie_safe_aurc,
    compute_train_nn_homology_distance,
    configure_ablation_logger,
    load_phase6_config,
    load_verified_embeddings_npz,
    verify_phase6_inputs,
)

ABSTENTION_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "model_id",
    "model_family",
    "feature_set",
    "protocol",
    "variant",
    "target_receptor",
    "evaluation_scope",
    "uncertainty_method",
    "prob_source",
    "target_coverage",
    "actual_coverage",
    "n_total",
    "n_retained",
    "n_abstained",
    "full_coverage_error_rate",
    "selective_error_rate",
    "error_reduction_vs_full",
    "full_coverage_brier",
    "selective_brier",
    "selective_fpr",
    "selective_specificity",
    "selective_mcc",
    "selective_pr_auc",
    "aurc_error",
    "oracle_aurc_error",
    "e_aurc_error",
    "aurc_brier",
    "oracle_aurc_brier",
    "e_aurc_brier",
)


def _precompute_fold_ood_tables(
    folds: Sequence[FoldSpec],
    bench_by_uid: Mapping[str, Mapping[str, str]],
    pairwise_lookup: Mapping[tuple[str, str], float],
    bench_cfg: Mapping[str, Any],
    embeddings_dir: Path,
    embeddings_manifest: Mapping[str, Any],
    shrinkage: float,
) -> tuple[
    dict[tuple[str, str, str, int, str, str], float],
    dict[tuple[str, str, str, str, int, str, str], tuple[float, float]],
]:
    """Compute per-fold train-only homology distance and vector OOD distances with zero leakage."""
    v = str(bench_cfg["inputs"]["dataset_version"])
    uid_to_seq = {uid: row["rbd_sequence"] for uid, row in bench_by_uid.items()}

    # 1. Homology distance per (protocol, variant, target, repeat_seed, fold_id, test_uid)
    hom_dist_map: dict[tuple[str, str, str, int, str, str], float] = {}
    for fold in folds:
        dists = compute_train_nn_homology_distance(
            fold.train_uids, fold.test_uids, pairwise_lookup
        )
        for uid, d in zip(fold.test_uids, dists):
            hom_dist_map[
                (fold.protocol, fold.variant, fold.target_receptor, fold.repeat_seed, fold.fold_id, uid)
            ] = float(d)

    # 2. Vector feature matrices for the 6 vector feature sets (1 classical physchem + 5 pLMs)
    vector_feature_maps: dict[str, dict[str, np.ndarray]] = {
        "aac_dpc_physchem_430": build_aac_dpc_physchem_matrix(uid_to_seq)
    }
    for bcfg in bench_cfg["models"]["checkpoint4_3_plms"]["backbones"]:
        bid = str(bcfg["backbone_id"])
        dim = int(bcfg["embedding_dim"])
        fset = f"{bid}_mean_pool_{dim}d"
        npz_path = embeddings_dir / f"{bid}_rbd_{v}.npz"
        vector_feature_maps[fset] = load_verified_embeddings_npz(
            npz_path, uid_to_seq, expected_dim=dim
        )

    # Fit OOD scorer strictly inside each fold's train_uids
    emb_ood_map: dict[tuple[str, str, str, str, int, str, str], tuple[float, float]] = {}
    for fset, fmap in vector_feature_maps.items():
        for fold in folds:
            X_tr = np.vstack([fmap[u] for u in fold.train_uids])
            X_te = np.vstack([fmap[u] for u in fold.test_uids])
            scorer = TrainFoldEmbeddingOODScorer(shrinkage=shrinkage).fit(X_tr)
            cos_d = scorer.score_cosine_distance(X_te)
            mah_d = scorer.score_mahalanobis_distance(X_te)
            for uid, cd, md in zip(fold.test_uids, cos_d, mah_d):
                emb_ood_map[
                    (
                        fset,
                        fold.protocol,
                        fold.variant,
                        fold.target_receptor,
                        fold.repeat_seed,
                        fold.fold_id,
                        uid,
                    )
                ] = (float(cd), float(md))

    return hom_dist_map, emb_ood_map


def run_abstention_analysis(
    cal_pred_rows: Sequence[Mapping[str, str]],
    hom_dist_map: Mapping[tuple[str, str, str, int, str, str], float],
    emb_ood_map: Mapping[tuple[str, str, str, str, int, str, str], tuple[float, float]],
    *,
    coverage_grid: Sequence[float] = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5),
    decision_threshold: float = 0.5,
) -> list[dict[str, str]]:
    """Evaluate Risk-Coverage curves and exact tie-safe AURC/E-AURC across all 6 uncertainty methods."""
    grouped: dict[tuple[str, str, str, str, str, str, str], list[Mapping[str, str]]] = (
        collections.defaultdict(list)
    )
    for row in cal_pred_rows:
        gkey = (
            row["dataset_version"],
            row["model_id"],
            row["model_family"],
            row["feature_set"],
            row["protocol"],
            row["variant"],
            row["target_receptor"],
        )
        grouped[gkey].append(row)

    out_rows: list[dict[str, str]] = []
    for gkey in sorted(grouped.keys()):
        dver, mid, mfam, fset, proto, variant, target = gkey
        grows = grouped[gkey]

        eval_modes = {r["evaluation_mode"] for r in grows}
        eval_scope = (
            "negative_only_specificity"
            if eval_modes == {"negative_only_specificity"}
            else "binary_classification"
        )

        # Aggregate per unique test sample across repeat_seeds & model_seeds
        per_uid: dict[str, list[Mapping[str, str]]] = collections.defaultdict(list)
        for r in grows:
            per_uid[r["unique_rbd_sequence_id"]].append(r)
        sorted_uids = sorted(per_uid.keys())

        y_true = np.asarray([int(per_uid[u][0]["y_true"]) for u in sorted_uids], dtype=np.int64)
        p_uncal = np.asarray(
            [statistics.mean(float(r["y_prob_uncalibrated"]) for r in per_uid[u]) for u in sorted_uids],
            dtype=np.float64,
        )
        p_platt = np.asarray(
            [statistics.mean(float(r["y_prob_platt"]) for r in per_uid[u]) for u in sorted_uids],
            dtype=np.float64,
        )
        u_hom = np.asarray(
            [
                statistics.mean(
                    hom_dist_map[(proto, variant, target, int(r["repeat_seed"]), r["fold_id"], u)]
                    for r in per_uid[u]
                )
                for u in sorted_uids
            ],
            dtype=np.float64,
        )
        u_ent_uncal = compute_binary_entropy(p_uncal)
        u_ent_platt = compute_binary_entropy(p_platt)
        u_comb_platt_hom = 0.5 * u_ent_platt + 0.5 * u_hom

        method_entries: list[tuple[str, str, np.ndarray, np.ndarray]] = [
            ("prob_entropy_uncal", "uncalibrated", p_uncal, u_ent_uncal),
            ("homology_distance", "uncalibrated", p_uncal, u_hom),
            ("prob_entropy_platt", "platt_sigmoid", p_platt, u_ent_platt),
            ("combined_platt_homology", "platt_sigmoid", p_platt, u_comb_platt_hom),
        ]

        # Add embedding OOD distances when feature_set has vector representation
        sample_r0 = per_uid[sorted_uids[0]][0]
        probe_key = (
            fset,
            proto,
            variant,
            target,
            int(sample_r0["repeat_seed"]),
            sample_r0["fold_id"],
            sorted_uids[0],
        )
        if probe_key in emb_ood_map:
            u_cos = np.asarray(
                [
                    statistics.mean(
                        emb_ood_map[(fset, proto, variant, target, int(r["repeat_seed"]), r["fold_id"], u)][0]
                        for r in per_uid[u]
                    )
                    for u in sorted_uids
                ],
                dtype=np.float64,
            )
            u_mah = np.asarray(
                [
                    statistics.mean(
                        emb_ood_map[(fset, proto, variant, target, int(r["repeat_seed"]), r["fold_id"], u)][1]
                        for r in per_uid[u]
                    )
                    for u in sorted_uids
                ],
                dtype=np.float64,
            )
            method_entries.append(("embedding_ood_cosine", "uncalibrated", p_uncal, u_cos))
            method_entries.append(("embedding_ood_mahalanobis", "uncalibrated", p_uncal, u_mah))

        for umethod, psource, y_prob, u_vec in method_entries:
            y_pred = (y_prob >= decision_threshold).astype(np.int64)
            err_vec = (y_pred != y_true).astype(np.float64)
            brier_vec = (y_prob - y_true) ** 2

            aurc_err = compute_tie_safe_aurc(err_vec, u_vec)
            aurc_br = compute_tie_safe_aurc(brier_vec, u_vec)
            rc_points = compute_risk_coverage_points(
                y_true, y_prob, u_vec, coverages=coverage_grid, threshold=decision_threshold
            )

            full_err = float(aurc_err["full_coverage_risk"])
            full_br = float(aurc_br["full_coverage_risk"])

            for pt in rc_points:
                sel_err = float(pt["selective_error_rate"])
                out_rows.append(
                    {
                        "dataset_version": dver,
                        "model_id": mid,
                        "model_family": mfam,
                        "feature_set": fset,
                        "protocol": proto,
                        "variant": variant,
                        "target_receptor": target,
                        "evaluation_scope": eval_scope,
                        "uncertainty_method": umethod,
                        "prob_source": psource,
                        "target_coverage": f"{float(pt['target_coverage']):.2f}",
                        "actual_coverage": format_metric(float(pt["actual_coverage"])),
                        "n_total": str(len(y_true)),
                        "n_retained": str(pt["n_retained"]),
                        "n_abstained": str(pt["n_abstained"]),
                        "full_coverage_error_rate": format_metric(full_err),
                        "selective_error_rate": format_metric(sel_err),
                        "error_reduction_vs_full": format_metric(full_err - sel_err),
                        "full_coverage_brier": format_metric(full_br),
                        "selective_brier": format_metric(float(pt["selective_brier"])),
                        "selective_fpr": format_metric(pt["selective_fpr"]),
                        "selective_specificity": format_metric(pt["selective_specificity"]),
                        "selective_mcc": format_metric(pt["selective_mcc"]),
                        "selective_pr_auc": format_metric(pt["selective_pr_auc"]),
                        "aurc_error": format_metric(aurc_err["aurc"]),
                        "oracle_aurc_error": format_metric(aurc_err["oracle_aurc"]),
                        "e_aurc_error": format_metric(aurc_err["e_aurc"]),
                        "aurc_brier": format_metric(aurc_br["aurc"]),
                        "oracle_aurc_brier": format_metric(aurc_br["oracle_aurc"]),
                        "e_aurc_brier": format_metric(aurc_br["e_aurc"]),
                    }
                )
    return out_rows


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run Checkpoint 6.2B uncertainty quantification and selective abstention."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path(f"src/ablation/config_phase6_{PROJECT_DATASET_VERSION}.yaml"),
    )
    parser.add_argument(
        "--ablation-dir",
        type=Path,
        default=Path("results/ablation"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint6_2_abstention.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = configure_ablation_logger("ablation.abstention", args.log_file)

    try:
        t0 = time.perf_counter()
        p6_cfg = load_phase6_config(args.config)
        v = str(p6_cfg["inputs"]["dataset_version"])
        cal_preds_path = args.ablation_dir / f"calibration_predictions_{v}.csv"
        out_path = args.ablation_dir / f"abstention_risk_coverage_{v}.csv"
        if out_path.exists() and not args.allow_overwrite:
            raise FileExistsError(
                f"Refusing to overwrite {out_path} without --allow-overwrite."
            )
        if not cal_preds_path.exists():
            raise FileNotFoundError(
                f"Missing Checkpoint 6.2A predictions file (run calibration first): {cal_preds_path}"
            )

        verify_phase6_inputs(p6_cfg)
        b_cfg = load_benchmark_config(Path(p6_cfg["inputs"]["benchmark_config_yaml"]))
        bench_by_uid, folds = load_locked_benchmark_and_folds(b_cfg, verify_sha256=False)
        pairwise_lookup = load_pairwise_identity_lookup(
            Path(p6_cfg["inputs"]["pairwise_identity_csv"])
        )
        emb_manifest = json.loads(
            Path(p6_cfg["inputs"]["embeddings_manifest_json"]).read_text(encoding="utf-8")
        )

        abs_cfg = p6_cfg["checkpoint6_2_abstention"]
        shrinkage = float(abs_cfg["mahalanobis_shrinkage"])
        cov_grid = [float(c) for c in abs_cfg["coverage_grid"]]

        t_ood = time.perf_counter()
        hom_map, emb_map = _precompute_fold_ood_tables(
            folds=folds,
            bench_by_uid=bench_by_uid,
            pairwise_lookup=pairwise_lookup,
            bench_cfg=b_cfg,
            embeddings_dir=Path(p6_cfg["inputs"]["embeddings_dir"]),
            embeddings_manifest=emb_manifest,
            shrinkage=shrinkage,
        )
        logger.info(
            "Precomputed fold-safe homology (%d entries) and embedding OOD (%d entries) in %.2fs.",
            len(hom_map),
            len(emb_map),
            time.perf_counter() - t_ood,
        )

        with cal_preds_path.open("r", encoding="utf-8", newline="") as f:
            cal_pred_rows = list(csv.DictReader(f))

        rows = run_abstention_analysis(
            cal_pred_rows,
            hom_map,
            emb_map,
            coverage_grid=cov_grid,
            decision_threshold=float(p6_cfg["evaluation"]["decision_threshold"]),
        )
        write_csv_atomic(rows, ABSTENTION_COLUMNS, out_path, args.allow_overwrite)
        logger.info(
            "Checkpoint 6.2B complete: wrote %d risk-coverage rows to %s in %.2fs.",
            len(rows),
            out_path,
            time.perf_counter() - t0,
        )
        return 0
    finally:
        close_logger_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
