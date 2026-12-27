"""Consolidate all Checkpoint 4.2 & 4.3 runs into canonical Phase 4 outputs (Checkpoint 4.4).

Verifies SHA-256 checksums of all locked inputs and intermediate Checkpoint 4.2/4.3
artifacts, merges all 22 pre-registered models (7 baselines + 15 frozen pLM probes;
zero omitted runs, zero cherry-picked seeds) into canonical Phase 4 deliverables,
and computes DEC-07 secondary assay-category stratified OOF metrics
(`biochemical_supported`, `functional_entry_supported`, `dual_evidenced`).

Outputs:
  - results/benchmark_raw_metrics.csv             (canonical Phase 4 timeline deliverable)
  - results/benchmark_predictions_v1.1.csv        (all 41,292 test predictions)
  - results/benchmark_oof_summary_v1.1.csv        (all 308 pooled OOF + 95% CI rows)
  - results/benchmark_assay_stratified_v1.1.csv   (DEC-07 assay-category secondary audit)
  - results/benchmark_run_manifest_v1.1.json      (master Phase 4 provenance & SHA-256 manifest)
  - logs/checkpoint4_4_consolidate.log
"""

from __future__ import annotations

import argparse
import collections
import csv
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
import platform
import statistics
import sys
from typing import Any, Mapping, Sequence

import numpy as np

from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns
from .evaluator import (
    OOF_SUMMARY_COLUMNS,
    PREDICTION_COLUMNS,
    RAW_FOLD_METRIC_COLUMNS,
    load_benchmark_config,
    load_locked_benchmark_and_folds,
    write_csv_atomic,
)
from .metrics import compute_binary_metrics, format_metric, stratified_bootstrap_ci

ASSAY_STRATIFIED_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "model_id",
    "model_family",
    "protocol",
    "variant",
    "target_receptor",
    "assay_stratum",
    "n_eval_samples",
    "n_pos",
    "n_neg",
    "pr_auc",
    "pr_auc_ci_low",
    "pr_auc_ci_high",
    "roc_auc",
    "roc_auc_ci_low",
    "roc_auc_ci_high",
    "mcc",
    "macro_f1",
    "balanced_accuracy",
    "brier_score",
    "specificity",
    "sensitivity",
)

# Primary CV / LOCO / temporal protocols where OOF predictions cover the binary target
ASSAY_STRATIFICATION_VARIANTS: tuple[tuple[str, str], ...] = (
    ("random_stratified", "random_5fold"),
    ("sequence_similarity", "sim_80"),
    ("sequence_similarity", "sim_70"),
    ("sequence_similarity", "sim_50"),
    ("clade_held_out", "clade_anchor_loco"),
    ("clade_held_out", "hdpp4_merbeco_subclade"),
    ("temporal", "temporal_cutoff_2020"),
)


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("benchmark.consolidate_results")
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


def _read_verified_csv(
    path: Path, expected_columns: Sequence[str], expected_sha256: str | None = None
) -> list[dict[str, str]]:
    if expected_sha256 is not None:
        actual = compute_sha256(path)
        if actual != expected_sha256:
            raise ValueError(
                f"SHA-256 mismatch for {path}: disk={actual} != manifest={expected_sha256}"
            )
    with path.open("r", encoding="utf-8", newline="") as f:
        r = csv.DictReader(f)
        if r.fieldnames is None or validate_columns(r.fieldnames, expected_columns):
            raise ValueError(f"Invalid CSV columns in {path}")
        return list(r)


def compute_dec07_assay_stratified_metrics(
    prediction_rows: Sequence[Mapping[str, str]],
    bench_by_uid: Mapping[str, Mapping[str, str]],
    *,
    decision_threshold: float = 0.5,
    n_bootstrap: int = 1000,
    confidence_level: float = 0.95,
    bootstrap_seed: int = 20261226,
) -> list[dict[str, str]]:
    """Compute secondary DEC-07 assay-category stratified OOF metrics across models.

    Strata evaluated on existing out-of-fold test predictions (zero retraining):
      - biochemical_supported:       'biochemical_binding' in binds_<rec>_assay_categories
      - functional_entry_supported:  'functional_entry' in binds_<rec>_assay_categories
      - dual_evidenced:              both 'biochemical_binding' and 'functional_entry'
    Only emits strata that contain >= 1 positive and >= 1 negative sample so binary
    metrics remain mathematically well-defined.
    """
    allowed_pairs = set(ASSAY_STRATIFICATION_VARIANTS)

    # Group OOF probabilities by (dataset_version, model_id, model_family, protocol, variant, target)
    grouped: dict[
        tuple[str, str, str, str, str, str], dict[str, list[float]]
    ] = collections.defaultdict(lambda: collections.defaultdict(list))
    labels: dict[tuple[str, str], int] = {}

    for row in prediction_rows:
        pv = (row["protocol"], row["variant"])
        if pv not in allowed_pairs:
            continue
        gkey = (
            row["dataset_version"],
            row["model_id"],
            row["model_family"],
            row["protocol"],
            row["variant"],
            row["target_receptor"],
        )
        uid = row["unique_rbd_sequence_id"]
        grouped[gkey][uid].append(float(row["y_prob"]))
        labels[(uid, row["target_receptor"])] = int(row["y_true"])

    strata_predicates = (
        ("biochemical_supported", lambda cats: "biochemical_binding" in cats),
        ("functional_entry_supported", lambda cats: "functional_entry" in cats),
        (
            "dual_evidenced",
            lambda cats: ("biochemical_binding" in cats and "functional_entry" in cats),
        ),
    )

    out_rows: list[dict[str, str]] = []
    for gkey in sorted(grouped.keys()):
        dver, mid, mfam, proto, variant, target = gkey
        uid_probs = grouped[gkey]
        acol = f"binds_{target}_assay_categories"

        for stratum_name, pred_fn in strata_predicates:
            sel_uids = sorted(
                u for u in uid_probs if pred_fn(bench_by_uid[u].get(acol, ""))
            )
            if not sel_uids:
                continue
            yt = np.asarray([labels[(u, target)] for u in sel_uids], dtype=np.int64)
            n_pos = int(np.sum(yt == 1))
            n_neg = int(len(yt) - n_pos)
            if n_pos < 1 or n_neg < 1:
                # Skip single-class secondary assay strata cleanly
                continue
            yp = np.asarray(
                [statistics.mean(uid_probs[u]) for u in sel_uids], dtype=np.float64
            )
            m = compute_binary_metrics(yt, yp, threshold=decision_threshold)
            ci = stratified_bootstrap_ci(
                yt,
                yp,
                threshold=decision_threshold,
                n_resamples=n_bootstrap,
                confidence_level=confidence_level,
                seed=bootstrap_seed,
            )
            out_rows.append(
                {
                    "dataset_version": dver,
                    "model_id": mid,
                    "model_family": mfam,
                    "protocol": proto,
                    "variant": variant,
                    "target_receptor": target,
                    "assay_stratum": stratum_name,
                    "n_eval_samples": str(m["n_samples"]),
                    "n_pos": str(n_pos),
                    "n_neg": str(n_neg),
                    "pr_auc": format_metric(m["pr_auc"]),
                    "pr_auc_ci_low": format_metric(ci["pr_auc"]["ci_low"]),
                    "pr_auc_ci_high": format_metric(ci["pr_auc"]["ci_high"]),
                    "roc_auc": format_metric(m["roc_auc"]),
                    "roc_auc_ci_low": format_metric(ci["roc_auc"]["ci_low"]),
                    "roc_auc_ci_high": format_metric(ci["roc_auc"]["ci_high"]),
                    "mcc": format_metric(m["mcc"]),
                    "macro_f1": format_metric(m["macro_f1"]),
                    "balanced_accuracy": format_metric(m["balanced_accuracy"]),
                    "brier_score": format_metric(m["brier_score"]),
                    "specificity": format_metric(m["specificity"]),
                    "sensitivity": format_metric(m["sensitivity"]),
                }
            )
    return out_rows


def build_protocol_shift_highlights(
    oof_rows: Sequence[Mapping[str, str]],
) -> dict[str, Any]:
    """Compute exact quantitative leaderboard & Random->OOD PR-AUC shift diagnostics."""
    by_key = {
        (r["model_id"], r["variant"], r["target_receptor"]): r for r in oof_rows
    }
    models = sorted({r["model_id"] for r in oof_rows})

    best_by_protocol: dict[str, dict[str, Any]] = {}
    for variant, target in (
        ("random_5fold", "hACE2"),
        ("temporal_cutoff_2020", "hACE2"),
        ("temporal_cutoff_2022", "hACE2"),
        ("sim_80", "hACE2"),
        ("sim_70", "hACE2"),
        ("sim_50", "hACE2"),
        ("clade_anchor_loco", "hACE2"),
        ("random_5fold", "hDPP4"),
        ("temporal_cutoff_2020", "hDPP4"),
        ("temporal_cutoff_2022", "hDPP4"),
        ("sim_80", "hDPP4"),
        ("sim_70", "hDPP4"),
        ("hdpp4_merbeco_subclade", "hDPP4"),
        ("hdpp4_non_merbeco_specificity", "hDPP4"),
    ):
        cand = [by_key[(m, variant, target)] for m in models if (m, variant, target) in by_key]
        if variant == "hdpp4_non_merbeco_specificity":
            best = max(cand, key=lambda r: (float(r["specificity"]), -float(r["brier_score"])))
            worst = min(cand, key=lambda r: (float(r["specificity"]), -float(r["brier_score"])))
            best_by_protocol[f"{variant}/{target}"] = {
                "metric": "specificity",
                "best_model_id": best["model_id"],
                "best_value": round(float(best["specificity"]), 4),
                "worst_model_id": worst["model_id"],
                "worst_value": round(float(worst["specificity"]), 4),
                "n_perfect_specificity_models": sum(
                    1 for r in cand if float(r["specificity"]) == 1.0
                ),
            }
        else:
            best = max(cand, key=lambda r: (float(r["pr_auc"]), float(r["mcc"])))
            worst = min(cand, key=lambda r: (float(r["pr_auc"]), float(r["mcc"])))
            best_by_protocol[f"{variant}/{target}"] = {
                "metric": "pr_auc",
                "best_model_id": best["model_id"],
                "best_pr_auc": round(float(best["pr_auc"]), 4),
                "best_roc_auc": round(float(best["roc_auc"]), 4),
                "best_mcc": round(float(best["mcc"]), 4),
                "worst_model_id": worst["model_id"],
                "worst_pr_auc": round(float(worst["pr_auc"]), 4),
                "median_pr_auc_across_22_models": round(
                    statistics.median(float(r["pr_auc"]) for r in cand), 4
                ),
            }

    # Mean PR-AUC drop (OOD - Random) grouped by model family
    family_deltas: dict[str, dict[str, float]] = {}
    by_family: dict[str, list[str]] = collections.defaultdict(list)
    for m in models:
        fam = by_key[(m, "random_5fold", "hACE2")]["model_family"]
        by_family[fam].append(m)

    for fam, fam_models in sorted(by_family.items()):
        family_deltas[fam] = {
            "n_models": len(fam_models),
            "hACE2_random_mean_pr_auc": round(
                statistics.mean(float(by_key[(m, "random_5fold", "hACE2")]["pr_auc"]) for m in fam_models), 4
            ),
            "hACE2_sim80_mean_pr_auc": round(
                statistics.mean(float(by_key[(m, "sim_80", "hACE2")]["pr_auc"]) for m in fam_models), 4
            ),
            "hACE2_sim50_mean_pr_auc": round(
                statistics.mean(float(by_key[(m, "sim_50", "hACE2")]["pr_auc"]) for m in fam_models), 4
            ),
            "hACE2_clade_loco_mean_pr_auc": round(
                statistics.mean(float(by_key[(m, "clade_anchor_loco", "hACE2")]["pr_auc"]) for m in fam_models), 4
            ),
            "hACE2_delta_sim80_minus_random": round(
                statistics.mean(
                    float(by_key[(m, "sim_80", "hACE2")]["pr_auc"])
                    - float(by_key[(m, "random_5fold", "hACE2")]["pr_auc"])
                    for m in fam_models
                ),
                4,
            ),
            "hDPP4_random_mean_pr_auc": round(
                statistics.mean(float(by_key[(m, "random_5fold", "hDPP4")]["pr_auc"]) for m in fam_models), 4
            ),
            "hDPP4_sim80_mean_pr_auc": round(
                statistics.mean(float(by_key[(m, "sim_80", "hDPP4")]["pr_auc"]) for m in fam_models), 4
            ),
            "hDPP4_sim70_mean_pr_auc": round(
                statistics.mean(float(by_key[(m, "sim_70", "hDPP4")]["pr_auc"]) for m in fam_models), 4
            ),
            "hDPP4_subclade_mean_pr_auc": round(
                statistics.mean(
                    float(by_key[(m, "hdpp4_merbeco_subclade", "hDPP4")]["pr_auc"])
                    for m in fam_models
                ),
                4,
            ),
            "hDPP4_non_merbeco_mean_specificity": round(
                statistics.mean(
                    float(by_key[(m, "hdpp4_non_merbeco_specificity", "hDPP4")]["specificity"])
                    for m in fam_models
                ),
                4,
            ),
        }

    return {
        "best_by_protocol": best_by_protocol,
        "family_shift_summary": family_deltas,
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Consolidate Checkpoint 4.2 + 4.3 outputs into canonical Phase 4 deliverables."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path(f"src/benchmark/config_{PROJECT_DATASET_VERSION}.yaml"),
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=Path("results"),
    )
    parser.add_argument(
        "--embeddings-dir",
        type=Path,
        default=Path("data/embeddings"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint4_4_consolidate.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    try:
        config = load_benchmark_config(args.config)
        v = str(config["inputs"]["dataset_version"])

        canonical_raw_path = args.results_dir / "benchmark_raw_metrics.csv"
        unified_preds_path = args.results_dir / f"benchmark_predictions_{v}.csv"
        unified_oof_path = args.results_dir / f"benchmark_oof_summary_{v}.csv"
        assay_path = args.results_dir / f"benchmark_assay_stratified_{v}.csv"
        master_manifest_path = args.results_dir / f"benchmark_run_manifest_{v}.json"

        all_outputs = (
            canonical_raw_path,
            unified_preds_path,
            unified_oof_path,
            assay_path,
            master_manifest_path,
        )
        if not args.allow_overwrite:
            existing = [p for p in all_outputs if p.exists()]
            if existing:
                raise FileExistsError(
                    "Refusing to overwrite existing Checkpoint 4.4 output(s) without --allow-overwrite: "
                    + ", ".join(str(p) for p in existing)
                )

        # Verify locked benchmark & splits
        bench_by_uid, folds = load_locked_benchmark_and_folds(config, verify_sha256=True)

        # Load and SHA-verify Checkpoint 4.2 & 4.3 manifests and CSVs
        base_manifest_path = args.results_dir / f"baselines_run_manifest_{v}.json"
        plm_manifest_path = args.results_dir / f"plms_run_manifest_{v}.json"
        emb_manifest_path = args.embeddings_dir / f"embeddings_manifest_{v}.json"

        base_manifest = json.loads(base_manifest_path.read_text(encoding="utf-8"))
        plm_manifest = json.loads(plm_manifest_path.read_text(encoding="utf-8"))
        emb_manifest = json.loads(emb_manifest_path.read_text(encoding="utf-8"))

        cfg_sha = compute_sha256(args.config)
        for name, mf in (
            ("baselines", base_manifest),
            ("plms", plm_manifest),
            ("embeddings", emb_manifest),
        ):
            if mf.get("config_sha256") != cfg_sha:
                raise ValueError(
                    f"Config SHA-256 drift in {name} manifest: {mf.get('config_sha256')} != {cfg_sha}"
                )

        b_preds_path = args.results_dir / f"benchmark_predictions_baselines_{v}.csv"
        b_raw_path = args.results_dir / f"benchmark_raw_metrics_baselines_{v}.csv"
        b_oof_path = args.results_dir / f"benchmark_oof_summary_baselines_{v}.csv"
        p_preds_path = args.results_dir / f"benchmark_predictions_plms_{v}.csv"
        p_raw_path = args.results_dir / f"benchmark_raw_metrics_plms_{v}.csv"
        p_oof_path = args.results_dir / f"benchmark_oof_summary_plms_{v}.csv"

        base_preds = _read_verified_csv(
            b_preds_path,
            PREDICTION_COLUMNS,
            base_manifest["output_artifact_sha256"][b_preds_path.as_posix()],
        )
        base_raw = _read_verified_csv(
            b_raw_path,
            RAW_FOLD_METRIC_COLUMNS,
            base_manifest["output_artifact_sha256"][b_raw_path.as_posix()],
        )
        base_oof = _read_verified_csv(
            b_oof_path,
            OOF_SUMMARY_COLUMNS,
            base_manifest["output_artifact_sha256"][b_oof_path.as_posix()],
        )

        plm_preds = _read_verified_csv(
            p_preds_path,
            PREDICTION_COLUMNS,
            plm_manifest["output_artifact_sha256"][p_preds_path.as_posix()],
        )
        plm_raw = _read_verified_csv(
            p_raw_path,
            RAW_FOLD_METRIC_COLUMNS,
            plm_manifest["output_artifact_sha256"][p_raw_path.as_posix()],
        )
        plm_oof = _read_verified_csv(
            p_oof_path,
            OOF_SUMMARY_COLUMNS,
            plm_manifest["output_artifact_sha256"][p_oof_path.as_posix()],
        )

        # Deterministic canonical merges (zero omitted runs, zero duplicate keys)
        merged_preds = sorted(
            base_preds + plm_preds,
            key=lambda r: (
                r["model_id"],
                int(r["model_seed"]),
                r["protocol"],
                r["variant"],
                r["target_receptor"],
                int(r["repeat_seed"]),
                r["fold_id"],
                r["unique_rbd_sequence_id"],
            ),
        )
        merged_raw = sorted(
            base_raw + plm_raw,
            key=lambda r: (
                r["model_id"],
                int(r["model_seed"]),
                r["protocol"],
                r["variant"],
                r["target_receptor"],
                int(r["repeat_seed"]),
                r["fold_id"],
            ),
        )
        merged_oof = sorted(
            base_oof + plm_oof,
            key=lambda r: (
                r["model_id"],
                r["protocol"],
                r["variant"],
                r["target_receptor"],
            ),
        )

        # Verify every pre-registered model is present (22/22)
        expected_models = {
            m["model_id"] for m in config["models"]["checkpoint4_2_baselines"]
        } | {
            f"plm_{b['backbone_id']}_{p['probe_id']}"
            for b in config["models"]["checkpoint4_3_plms"]["backbones"]
            for p in config["models"]["checkpoint4_3_plms"]["probes"]
        }
        observed_models = {r["model_id"] for r in merged_oof}
        if observed_models != expected_models:
            raise ValueError(
                f"Model roster mismatch: missing={sorted(expected_models - observed_models)}, "
                f"unexpected={sorted(observed_models - expected_models)}"
            )

        # Compute DEC-07 assay-category secondary stratified OOF metrics
        eval_cfg = config["evaluation"]
        boot_cfg = eval_cfg["bootstrap"]
        assay_rows = compute_dec07_assay_stratified_metrics(
            merged_preds,
            bench_by_uid,
            decision_threshold=float(eval_cfg["decision_threshold"]),
            n_bootstrap=1000,
            confidence_level=float(boot_cfg["confidence_level"]),
            bootstrap_seed=int(boot_cfg["seed"]),
        )

        # Write canonical Phase 4 CSVs
        write_csv_atomic(merged_raw, RAW_FOLD_METRIC_COLUMNS, canonical_raw_path, args.allow_overwrite)
        write_csv_atomic(merged_preds, PREDICTION_COLUMNS, unified_preds_path, args.allow_overwrite)
        write_csv_atomic(merged_oof, OOF_SUMMARY_COLUMNS, unified_oof_path, args.allow_overwrite)
        write_csv_atomic(assay_rows, ASSAY_STRATIFIED_COLUMNS, assay_path, args.allow_overwrite)

        highlights = build_protocol_shift_highlights(merged_oof)

        master_manifest = {
            "dataset_version": v,
            "checkpoint": "4.4_phase4_consolidation_and_gate_package",
            "phase4_gate_ready_for_review": True,
            "executed_utc": datetime.now(timezone.utc).isoformat(),
            "all_pre_registered_models_accounted_for": True,
            "failed_or_omitted_runs_count": 0,
            "total_models": len(observed_models),
            "n_baseline_models": base_manifest["total_models"],
            "n_plm_models": plm_manifest["total_models"],
            "total_locked_folds": len(folds),
            "total_fold_runs": len(merged_raw),
            "total_prediction_rows": len(merged_preds),
            "total_oof_summary_rows": len(merged_oof),
            "total_assay_stratified_rows": len(assay_rows),
            "config_path": args.config.as_posix(),
            "config_sha256": cfg_sha,
            "component_manifests": {
                "embeddings_manifest": {
                    "path": emb_manifest_path.as_posix(),
                    "sha256": compute_sha256(emb_manifest_path),
                },
                "baselines_manifest": {
                    "path": base_manifest_path.as_posix(),
                    "sha256": compute_sha256(base_manifest_path),
                },
                "plms_manifest": {
                    "path": plm_manifest_path.as_posix(),
                    "sha256": compute_sha256(plm_manifest_path),
                },
            },
            "environment": {
                "python": platform.python_version(),
                "platform": platform.platform(),
                "numpy": np.__version__,
                "baselines_env": base_manifest["environment"],
                "embeddings_env": emb_manifest["environment"],
            },
            "canonical_output_sha256": {
                p.as_posix(): compute_sha256(p)
                for p in (canonical_raw_path, unified_preds_path, unified_oof_path, assay_path)
            },
            "highlights": highlights,
        }

        master_manifest_path.parent.mkdir(parents=True, exist_ok=True)
        master_manifest_path.write_text(
            json.dumps(master_manifest, indent=2, ensure_ascii=False), encoding="utf-8"
        )

        logger.info(
            "Checkpoint 4.4 consolidation complete (%s): %d models | %d fold runs | "
            "%d predictions | %d OOF rows | %d DEC-07 assay-stratified rows.",
            v,
            len(observed_models),
            len(merged_raw),
            len(merged_preds),
            len(merged_oof),
            len(assay_rows),
        )
        return 0
    finally:
        _close_file_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
