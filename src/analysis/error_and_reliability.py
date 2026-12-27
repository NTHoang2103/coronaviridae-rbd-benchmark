"""Phase 5 statistical protocol-shift, exposure-correlation, and error stratification (Checkpoint 5.1).

Strictly adheres to DEC-02 and DEC-12:
  - Purely retrospective statistical analysis on published wet-lab benchmark records (v1.1).
  - Never infers residue hotspots, never recommends mutations, never maps binding sites
    for receptor-affinity enhancement.
  - Explicitly labels every association between reference-database similarity / exposure
    proxy and model error as an *observational correlation* (never causal proof of
    confirmed pretraining leakage).

Outputs (results/analysis/):
  - protocol_shift_tests_v1.1.csv
  - exposure_similarity_correlations_v1.1.csv
  - error_stratification_v1.1.csv
  - hard_cases_retrospective_v1.1.csv
  - analysis_summary_v1.1.json
  - logs/checkpoint5_1_error_analysis.log
"""

from __future__ import annotations

import argparse
import collections
import csv
from datetime import datetime, timezone
import json
import logging
import math
from pathlib import Path
import statistics
import sys
from typing import Any, Mapping, Sequence

import numpy as np
from scipy import stats

from src.benchmark.evaluator import load_benchmark_config, write_csv_atomic
from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION

PROTOCOL_SHIFT_TEST_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "comparison_id",
    "target_receptor",
    "group_scope",
    "metric",
    "variant_a",
    "variant_b",
    "n_paired_models",
    "mean_a",
    "mean_b",
    "median_a",
    "median_b",
    "mean_delta_b_minus_a",
    "median_delta_b_minus_a",
    "n_models_decreased",
    "wilcoxon_stat",
    "p_value_raw",
    "p_value_bh_fdr",
    "significant_fdr_005",
)

EXPOSURE_CORRELATION_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "analysis_type",
    "causal_interpretation",
    "model_id",
    "model_family",
    "protocol",
    "variant",
    "target_receptor",
    "covariate_name",
    "n_samples",
    "spearman_rho_vs_brier",
    "spearman_p_raw",
    "spearman_p_bh_fdr",
    "group_high_exposure_label",
    "n_high_exposure",
    "mean_brier_high_exposure",
    "accuracy_high_exposure",
    "group_low_exposure_label",
    "n_low_exposure",
    "mean_brier_low_exposure",
    "accuracy_low_exposure",
    "mannwhitney_u",
    "mannwhitney_p_raw",
    "mannwhitney_p_bh_fdr",
)

ERROR_STRATIFICATION_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "stratification_axis",
    "stratum_value",
    "model_group",
    "protocol",
    "variant",
    "target_receptor",
    "n_models_in_group",
    "n_unique_samples",
    "n_pos",
    "n_neg",
    "mean_accuracy",
    "mean_error_rate",
    "mean_brier_score",
    "mean_fpr",
    "mean_fnr",
    "mean_pred_prob",
    "expected_calibration_error",
)

HARD_CASES_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "target_receptor",
    "protocol",
    "variant",
    "unique_rbd_sequence_id",
    "virus_name",
    "reference_anchor_id",
    "subgenus_or_clade",
    "y_true",
    "assay_categories",
    "n_measurements",
    "earliest_wetlab_pub_year",
    "earliest_public_db_year",
    "exposure_proxy_tier_esm2",
    "train_nn_blosum62_identity",
    "n_models_evaluated",
    "frac_models_misclassified",
    "frac_classical_misclassified",
    "frac_plm_misclassified",
    "mean_pred_prob_all",
    "mean_pred_prob_classical",
    "mean_pred_prob_plm",
    "mean_brier_all",
    "error_direction",
)


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("analysis.error_and_reliability")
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


def benjamini_hochberg_fdr(p_values: Sequence[float | None]) -> list[float | None]:
    """Apply Benjamini-Hochberg FDR adjustment, preserving None entries untouched."""
    indexed = [
        (idx, float(p))
        for idx, p in enumerate(p_values)
        if p is not None and not math.isnan(float(p))
    ]
    out: list[float | None] = [None] * len(p_values)
    m = len(indexed)
    if m == 0:
        return out
    indexed.sort(key=lambda item: item[1])
    raw_adj = [0.0] * m
    prev = 1.0
    for rank_idx in range(m - 1, -1, -1):
        rank = rank_idx + 1
        p = indexed[rank_idx][1]
        adj = min(prev, p * m / float(rank))
        adj = min(max(adj, 0.0), 1.0)
        raw_adj[rank_idx] = adj
        prev = adj
    for rank_idx, (orig_idx, _) in enumerate(indexed):
        out[orig_idx] = raw_adj[rank_idx]
    return out


def compute_ece(
    y_true: Sequence[int] | np.ndarray,
    y_prob: Sequence[float] | np.ndarray,
    n_bins: int = 5,
) -> float:
    """Compute Expected Calibration Error (ECE) over equal-width probability bins."""
    yt = np.asarray(y_true, dtype=np.float64)
    yp = np.asarray(y_prob, dtype=np.float64)
    n = len(yt)
    if n == 0:
        return 0.0
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    for b in range(n_bins):
        lo, hi = edges[b], edges[b + 1]
        if b == n_bins - 1:
            mask = (yp >= lo) & (yp <= hi)
        else:
            mask = (yp >= lo) & (yp < hi)
        cnt = int(np.sum(mask))
        if cnt > 0:
            avg_conf = float(np.mean(yp[mask]))
            avg_acc = float(np.mean(yt[mask]))
            ece += (cnt / float(n)) * abs(avg_acc - avg_conf)
    return float(ece)


def _fmt(val: float | None, digits: int = 6) -> str:
    if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
        return ""
    return f"{float(val):.{digits}f}"


def _safe_wilcoxon(vals_a: Sequence[float], vals_b: Sequence[float]) -> tuple[float | None, float | None]:
    diffs = np.asarray(vals_b, dtype=np.float64) - np.asarray(vals_a, dtype=np.float64)
    if len(diffs) < 2 or np.allclose(diffs, 0.0):
        return (0.0, 1.0) if len(diffs) >= 2 else (None, None)
    try:
        res = stats.wilcoxon(diffs, zero_method="wilcox", alternative="two-sided")
        return float(res.statistic), float(res.pvalue)
    except ValueError:
        return None, None


def _safe_spearman(x: Sequence[float], y: Sequence[float]) -> tuple[float | None, float | None]:
    xa = np.asarray(x, dtype=np.float64)
    ya = np.asarray(y, dtype=np.float64)
    if len(xa) < 3 or np.allclose(xa, xa[0]) or np.allclose(ya, ya[0]):
        return None, None
    res = stats.spearmanr(xa, ya)
    rho = float(res.statistic)
    pval = float(res.pvalue)
    if math.isnan(rho) or math.isnan(pval):
        return None, None
    return rho, pval


def _safe_mannwhitney(a: Sequence[float], b: Sequence[float]) -> tuple[float | None, float | None]:
    if len(a) < 2 or len(b) < 2:
        return None, None
    res = stats.mannwhitneyu(a, b, alternative="two-sided")
    return float(res.statistic), float(res.pvalue)


def compute_protocol_shift_tests(
    oof_rows: Sequence[Mapping[str, str]],
    dataset_version: str,
) -> list[dict[str, str]]:
    """Run paired Wilcoxon signed-rank tests (BH-FDR corrected) across protocols and model groups."""
    by_key = {(r["model_id"], r["variant"], r["target_receptor"]): r for r in oof_rows}
    all_models = sorted({r["model_id"] for r in oof_rows})
    classical_models = sorted(
        m for m in all_models if not m.startswith("plm_")
    )
    plm_models = sorted(m for m in all_models if m.startswith("plm_"))
    esm2_models = sorted(m for m in all_models if m.startswith("plm_esm2_"))

    groups = (
        ("all_22_models", all_models),
        ("classical_and_homology_7", classical_models),
        ("plm_all_15", plm_models),
        ("plm_esm2_9", esm2_models),
    )

    comparisons = (
        # hACE2 protocol shifts
        ("hACE2_random_vs_sim80", "hACE2", "random_5fold", "sim_80"),
        ("hACE2_random_vs_sim70", "hACE2", "random_5fold", "sim_70"),
        ("hACE2_random_vs_sim50", "hACE2", "random_5fold", "sim_50"),
        ("hACE2_random_vs_clade_loco", "hACE2", "random_5fold", "clade_anchor_loco"),
        ("hACE2_random_vs_temporal2020", "hACE2", "random_5fold", "temporal_cutoff_2020"),
        ("hACE2_temporal2020_vs_sim80", "hACE2", "temporal_cutoff_2020", "sim_80"),
        ("hACE2_sim80_vs_sim50", "hACE2", "sim_80", "sim_50"),
        # hDPP4 protocol shifts
        ("hDPP4_random_vs_sim80", "hDPP4", "random_5fold", "sim_80"),
        ("hDPP4_random_vs_sim70", "hDPP4", "random_5fold", "sim_70"),
        ("hDPP4_random_vs_subclade", "hDPP4", "random_5fold", "hdpp4_merbeco_subclade"),
        ("hDPP4_random_vs_temporal2020", "hDPP4", "random_5fold", "temporal_cutoff_2020"),
        ("hDPP4_sim80_vs_sim70", "hDPP4", "sim_80", "sim_70"),
    )

    interim: list[dict[str, Any]] = []
    for comp_id, target, var_a, var_b in comparisons:
        for group_name, model_list in groups:
            for metric in ("pr_auc", "roc_auc", "mcc", "brier_score"):
                va: list[float] = []
                vb: list[float] = []
                for m in model_list:
                    ra = by_key.get((m, var_a, target))
                    rb = by_key.get((m, var_b, target))
                    if ra and rb and ra.get(metric, "") != "" and rb.get(metric, "") != "":
                        va.append(float(ra[metric]))
                        vb.append(float(rb[metric]))
                stat_val, pval = _safe_wilcoxon(va, vb)
                deltas = [b - a for a, b in zip(va, vb)]
                interim.append(
                    {
                        "dataset_version": dataset_version,
                        "comparison_id": comp_id,
                        "target_receptor": target,
                        "group_scope": group_name,
                        "metric": metric,
                        "variant_a": var_a,
                        "variant_b": var_b,
                        "n_paired_models": len(va),
                        "mean_a": statistics.mean(va) if va else None,
                        "mean_b": statistics.mean(vb) if vb else None,
                        "median_a": statistics.median(va) if va else None,
                        "median_b": statistics.median(vb) if vb else None,
                        "mean_delta_b_minus_a": statistics.mean(deltas) if deltas else None,
                        "median_delta_b_minus_a": statistics.median(deltas) if deltas else None,
                        "n_models_decreased": sum(1 for d in deltas if d < -1e-9),
                        "wilcoxon_stat": stat_val,
                        "p_value_raw": pval,
                    }
                )

    fdrs = benjamini_hochberg_fdr([r["p_value_raw"] for r in interim])
    rows: list[dict[str, str]] = []
    for rec, fdr in zip(interim, fdrs):
        rows.append(
            {
                "dataset_version": rec["dataset_version"],
                "comparison_id": rec["comparison_id"],
                "target_receptor": rec["target_receptor"],
                "group_scope": rec["group_scope"],
                "metric": rec["metric"],
                "variant_a": rec["variant_a"],
                "variant_b": rec["variant_b"],
                "n_paired_models": str(rec["n_paired_models"]),
                "mean_a": _fmt(rec["mean_a"]),
                "mean_b": _fmt(rec["mean_b"]),
                "median_a": _fmt(rec["median_a"]),
                "median_b": _fmt(rec["median_b"]),
                "mean_delta_b_minus_a": _fmt(rec["mean_delta_b_minus_a"]),
                "median_delta_b_minus_a": _fmt(rec["median_delta_b_minus_a"]),
                "n_models_decreased": str(rec["n_models_decreased"]),
                "wilcoxon_stat": _fmt(rec["wilcoxon_stat"], 4),
                "p_value_raw": _fmt(rec["p_value_raw"]),
                "p_value_bh_fdr": _fmt(fdr),
                "significant_fdr_005": "True" if (fdr is not None and fdr < 0.05) else "False",
            }
        )
    return rows


def _build_per_sample_oof_probs(
    prediction_rows: Sequence[Mapping[str, str]],
) -> dict[tuple[str, str, str, str, str], dict[str, tuple[int, float]]]:
    """Average predicted probability per unique test UID across repeat_seeds & model_seeds.

    Key: (model_id, model_family, protocol, variant, target_receptor) -> {uid: (y_true, mean_y_prob)}.
    """
    acc: dict[tuple[str, str, str, str, str], dict[str, list[float]]] = (
        collections.defaultdict(lambda: collections.defaultdict(list))
    )
    labels: dict[tuple[str, str], int] = {}
    for row in prediction_rows:
        gkey = (
            row["model_id"],
            row["model_family"],
            row["protocol"],
            row["variant"],
            row["target_receptor"],
        )
        uid = row["unique_rbd_sequence_id"]
        acc[gkey][uid].append(float(row["y_prob"]))
        labels[(uid, row["target_receptor"])] = int(row["y_true"])

    out: dict[tuple[str, str, str, str, str], dict[str, tuple[int, float]]] = {}
    for gkey, umap in acc.items():
        target = gkey[4]
        out[gkey] = {
            uid: (labels[(uid, target)], statistics.mean(plist))
            for uid, plist in sorted(umap.items())
        }
    return out


def compute_sample_train_nn_identities(
    split_rows_by_proto: Mapping[str, Sequence[Mapping[str, str]]],
    pairwise_lookup: Mapping[tuple[str, str], float],
) -> dict[tuple[str, str, str], dict[str, float]]:
    """Compute mean nearest-neighbor training BLOSUM62 identity per test UID for each variant/target."""
    by_fold: dict[tuple[str, str, str, str, str], dict[str, list[str]]] = (
        collections.defaultdict(lambda: {"train": [], "test": []})
    )
    for proto, rows in split_rows_by_proto.items():
        for r in rows:
            fkey = (proto, r["variant"], r["target_receptor"], r["repeat_seed"], r["fold_id"])
            by_fold[fkey][r["role"]].append(r["unique_rbd_sequence_id"])

    nn_lists: dict[tuple[str, str, str], dict[str, list[float]]] = (
        collections.defaultdict(lambda: collections.defaultdict(list))
    )
    for (proto, variant, target, _, _), roles in by_fold.items():
        tr_uids = roles["train"]
        for tu in roles["test"]:
            best = max(
                1.0 if tu == tru else pairwise_lookup[(tu, tru) if tu < tru else (tru, tu)]
                for tru in tr_uids
            )
            nn_lists[(proto, variant, target)][tu].append(best)

    return {
        k: {uid: statistics.mean(vals) for uid, vals in umap.items()}
        for k, umap in nn_lists.items()
    }


def compute_exposure_and_similarity_correlations(
    oof_probs: Mapping[tuple[str, str, str, str, str], Mapping[str, tuple[int, float]]],
    exposure_by_uid: Mapping[str, Mapping[str, str]],
    train_nn_by_variant: Mapping[tuple[str, str, str], Mapping[str, float]],
    dataset_version: str,
) -> list[dict[str, str]]:
    """Quantify strictly observational associations (DEC-12) between similarity/exposure and Brier error."""
    target_variants = (
        ("random_stratified", "random_5fold"),
        ("temporal", "temporal_cutoff_2020"),
        ("sequence_similarity", "sim_80"),
        ("sequence_similarity", "sim_50"),
        ("clade_held_out", "clade_anchor_loco"),
        ("clade_held_out", "hdpp4_merbeco_subclade"),
    )
    allowed_pv = set(target_variants)

    # Representative models across every family + full pLM lineages
    interim: list[dict[str, Any]] = []
    for (mid, mfam, proto, variant, target), umap in sorted(oof_probs.items()):
        if (proto, variant) not in allowed_pv:
            continue
        uids = sorted(umap.keys())
        y_true = [umap[u][0] for u in uids]
        y_prob = [umap[u][1] for u in uids]
        briers = [(yp - yt) ** 2 for yt, yp in zip(y_true, y_prob)]
        correct = [1.0 if ((yp >= 0.5) == (yt == 1)) else 0.0 for yt, yp in zip(y_true, y_prob)]

        # 1. Train-fold nearest-neighbor BLOSUM62 identity vs sample Brier error
        nn_map = train_nn_by_variant[(proto, variant, target)]
        nn_ids = [nn_map[u] for u in uids]
        rho_nn, p_nn = _safe_spearman(nn_ids, briers)
        med_nn = statistics.median(nn_ids)
        hi_idx = [i for i, v in enumerate(nn_ids) if v >= med_nn]
        lo_idx = [i for i, v in enumerate(nn_ids) if v < med_nn]
        u_nn, pu_nn = _safe_mannwhitney([briers[i] for i in hi_idx], [briers[i] for i in lo_idx])
        interim.append(
            {
                "dataset_version": dataset_version,
                "analysis_type": "train_test_homology_correlation",
                "causal_interpretation": "observational_correlation_non_causal",
                "model_id": mid,
                "model_family": mfam,
                "protocol": proto,
                "variant": variant,
                "target_receptor": target,
                "covariate_name": "train_nn_blosum62_identity",
                "n_samples": len(uids),
                "spearman_rho_vs_brier": rho_nn,
                "spearman_p_raw": p_nn,
                "group_high_exposure_label": f"nn_ge_median({med_nn:.2f})",
                "n_high_exposure": len(hi_idx),
                "mean_brier_high_exposure": statistics.mean(briers[i] for i in hi_idx) if hi_idx else None,
                "accuracy_high_exposure": statistics.mean(correct[i] for i in hi_idx) if hi_idx else None,
                "group_low_exposure_label": f"nn_lt_median({med_nn:.2f})",
                "n_low_exposure": len(lo_idx),
                "mean_brier_low_exposure": statistics.mean(briers[i] for i in lo_idx) if lo_idx else None,
                "accuracy_low_exposure": statistics.mean(correct[i] for i in lo_idx) if lo_idx else None,
                "mannwhitney_u": u_nn,
                "mannwhitney_p_raw": pu_nn,
            }
        )

        # 2. DEC-12 reference-database exposure proxy vs Brier error (for pLM models against own cutoff)
        if mfam in ("plm_esm1b", "plm_prott5", "plm_esm2"):
            mkey = mfam.replace("plm_", "")
            ref_ids = [float(exposure_by_uid[u][f"max_id_to_pre_{mkey}_rbd"]) for u in uids]
            exact_pre = [exposure_by_uid[u][f"exact_public_before_{mkey}"] == "True" for u in uids]
            rho_ref, p_ref = _safe_spearman(ref_ids, briers)
            pre_idx = [i for i, flag in enumerate(exact_pre) if flag]
            post_idx = [i for i, flag in enumerate(exact_pre) if not flag]
            u_ref, pu_ref = _safe_mannwhitney(
                [briers[i] for i in pre_idx], [briers[i] for i in post_idx]
            )
            interim.append(
                {
                    "dataset_version": dataset_version,
                    "analysis_type": "reference_db_exposure_proxy_correlation_DEC12",
                    "causal_interpretation": "observational_correlation_non_causal",
                    "model_id": mid,
                    "model_family": mfam,
                    "protocol": proto,
                    "variant": variant,
                    "target_receptor": target,
                    "covariate_name": f"max_id_to_pre_{mkey}_public_rbd",
                    "n_samples": len(uids),
                    "spearman_rho_vs_brier": rho_ref,
                    "spearman_p_raw": p_ref,
                    "group_high_exposure_label": f"exact_public_before_{mkey}",
                    "n_high_exposure": len(pre_idx),
                    "mean_brier_high_exposure": statistics.mean(briers[i] for i in pre_idx) if pre_idx else None,
                    "accuracy_high_exposure": statistics.mean(correct[i] for i in pre_idx) if pre_idx else None,
                    "group_low_exposure_label": f"post_{mkey}_cutoff",
                    "n_low_exposure": len(post_idx),
                    "mean_brier_low_exposure": statistics.mean(briers[i] for i in post_idx) if post_idx else None,
                    "accuracy_low_exposure": statistics.mean(correct[i] for i in post_idx) if post_idx else None,
                    "mannwhitney_u": u_ref,
                    "mannwhitney_p_raw": pu_ref,
                }
            )

    sp_fdr = benjamini_hochberg_fdr([r["spearman_p_raw"] for r in interim])
    mw_fdr = benjamini_hochberg_fdr([r["mannwhitney_p_raw"] for r in interim])

    rows: list[dict[str, str]] = []
    for rec, sf, mf in zip(interim, sp_fdr, mw_fdr):
        rows.append(
            {
                "dataset_version": rec["dataset_version"],
                "analysis_type": rec["analysis_type"],
                "causal_interpretation": rec["causal_interpretation"],
                "model_id": rec["model_id"],
                "model_family": rec["model_family"],
                "protocol": rec["protocol"],
                "variant": rec["variant"],
                "target_receptor": rec["target_receptor"],
                "covariate_name": rec["covariate_name"],
                "n_samples": str(rec["n_samples"]),
                "spearman_rho_vs_brier": _fmt(rec["spearman_rho_vs_brier"]),
                "spearman_p_raw": _fmt(rec["spearman_p_raw"]),
                "spearman_p_bh_fdr": _fmt(sf),
                "group_high_exposure_label": rec["group_high_exposure_label"],
                "n_high_exposure": str(rec["n_high_exposure"]),
                "mean_brier_high_exposure": _fmt(rec["mean_brier_high_exposure"]),
                "accuracy_high_exposure": _fmt(rec["accuracy_high_exposure"]),
                "group_low_exposure_label": rec["group_low_exposure_label"],
                "n_low_exposure": str(rec["n_low_exposure"]),
                "mean_brier_low_exposure": _fmt(rec["mean_brier_low_exposure"]),
                "accuracy_low_exposure": _fmt(rec["accuracy_low_exposure"]),
                "mannwhitney_u": _fmt(rec["mannwhitney_u"], 4),
                "mannwhitney_p_raw": _fmt(rec["mannwhitney_p_raw"]),
                "mannwhitney_p_bh_fdr": _fmt(mf),
            }
        )
    return rows


def compute_error_stratification(
    oof_probs: Mapping[tuple[str, str, str, str, str], Mapping[str, tuple[int, float]]],
    bench_by_uid: Mapping[str, Mapping[str, str]],
    exposure_by_uid: Mapping[str, Mapping[str, str]],
    dataset_version: str,
) -> list[dict[str, str]]:
    """Stratify model errors and calibration by clade, assay, measurement count, pub era, and exposure lag."""
    selected_variants = {
        ("random_stratified", "random_5fold"),
        ("sequence_similarity", "sim_80"),
        ("sequence_similarity", "sim_70"),
        ("sequence_similarity", "sim_50"),
        ("temporal", "temporal_cutoff_2020"),
        ("clade_held_out", "clade_anchor_loco"),
        ("clade_held_out", "hdpp4_merbeco_subclade"),
        ("clade_held_out", "hdpp4_non_merbeco_specificity"),
    }

    def _model_groups(mid: str, mfam: str) -> list[str]:
        groups = ["all_22_models"]
        if mfam in ("alignment_homology", "classical_tabular", "sequence_ngram"):
            groups.append("classical_and_homology_7")
        else:
            groups.append("plm_all_15")
            groups.append(mfam)
        return groups

    def _stratum_labels_for_sample(uid: str, target: str) -> list[tuple[str, str]]:
        b = bench_by_uid[uid]
        e = exposure_by_uid[uid]
        cats = b[f"binds_{target}_assay_categories"]
        if "biochemical_binding" in cats and "functional_entry" in cats:
            assay_lbl = "dual_evidenced"
        elif "biochemical_binding" in cats:
            assay_lbl = "biochemical_only"
        else:
            assay_lbl = "functional_entry_only"

        n_meas = int(b[f"binds_{target}_n_measurements"])
        meas_lbl = "single_measurement_n1" if n_meas == 1 else "multi_measurement_n_ge2"

        pub_yr = int(b["earliest_publication_year"])
        if pub_yr <= 2020:
            era_lbl = "wetlab_le_2020"
        elif pub_yr <= 2022:
            era_lbl = "wetlab_2021_2022"
        else:
            era_lbl = "wetlab_2025"

        lag_lbl = (
            "wetlab_ge2021_seq_pre_esm2"
            if e["wetlab_post_2020_but_seq_pre_esm2"] == "True"
            else (
                "wetlab_le2020_seq_pre_esm2"
                if e["exact_public_before_esm2"] == "True"
                else "seq_post_esm2_cutoff"
            )
        )
        return [
            ("clade_anchor", b["reference_anchor_id"]),
            ("assay_modality_DEC07", assay_lbl),
            ("label_measurement_support", meas_lbl),
            ("wetlab_publication_era", era_lbl),
            ("sequence_vs_wetlab_lag_DEC12", lag_lbl),
            ("esm2_exposure_proxy_tier", e["exposure_proxy_tier_esm2"]),
        ]

    # Collect per-(axis, stratum, model_group, proto, variant, target) metrics per model
    bucket: dict[
        tuple[str, str, str, str, str, str], dict[str, list[tuple[str, int, float]]]
    ] = collections.defaultdict(lambda: collections.defaultdict(list))

    for (mid, mfam, proto, variant, target), umap in oof_probs.items():
        if (proto, variant) not in selected_variants:
            continue
        mgroups = _model_groups(mid, mfam)
        for uid, (yt, yp) in umap.items():
            for axis, sval in _stratum_labels_for_sample(uid, target):
                for mg in mgroups:
                    bucket[(axis, sval, mg, proto, variant, target)][mid].append((uid, yt, yp))

    out_rows: list[dict[str, str]] = []
    for key in sorted(bucket.keys()):
        axis, sval, mg, proto, variant, target = key
        per_model = bucket[key]
        sample_model = next(iter(per_model.values()))
        n_unique = len(sample_model)
        n_pos = sum(1 for _, yt, _ in sample_model if yt == 1)
        n_neg = n_unique - n_pos

        accs: list[float] = []
        briers: list[float] = []
        fprs: list[float] = []
        fnrs: list[float] = []
        mprobs: list[float] = []
        eces: list[float] = []

        for mid, entries in per_model.items():
            yt_arr = np.asarray([e[1] for e in entries], dtype=np.int64)
            yp_arr = np.asarray([e[2] for e in entries], dtype=np.float64)
            yhat = (yp_arr >= 0.5).astype(np.int64)
            accs.append(float(np.mean(yhat == yt_arr)))
            briers.append(float(np.mean((yp_arr - yt_arr) ** 2)))
            mprobs.append(float(np.mean(yp_arr)))
            eces.append(compute_ece(yt_arr, yp_arr, n_bins=5))
            if n_neg > 0:
                fprs.append(float(np.sum((yt_arr == 0) & (yhat == 1)) / float(n_neg)))
            if n_pos > 0:
                fnrs.append(float(np.sum((yt_arr == 1) & (yhat == 0)) / float(n_pos)))

        mean_acc = statistics.mean(accs)
        out_rows.append(
            {
                "dataset_version": dataset_version,
                "stratification_axis": axis,
                "stratum_value": sval,
                "model_group": mg,
                "protocol": proto,
                "variant": variant,
                "target_receptor": target,
                "n_models_in_group": str(len(per_model)),
                "n_unique_samples": str(n_unique),
                "n_pos": str(n_pos),
                "n_neg": str(n_neg),
                "mean_accuracy": _fmt(mean_acc),
                "mean_error_rate": _fmt(1.0 - mean_acc),
                "mean_brier_score": _fmt(statistics.mean(briers)),
                "mean_fpr": _fmt(statistics.mean(fprs)) if fprs else "",
                "mean_fnr": _fmt(statistics.mean(fnrs)) if fnrs else "",
                "mean_pred_prob": _fmt(statistics.mean(mprobs)),
                "expected_calibration_error": _fmt(statistics.mean(eces)),
            }
        )
    return out_rows


def compute_hard_cases_retrospective(
    oof_probs: Mapping[tuple[str, str, str, str, str], Mapping[str, tuple[int, float]]],
    bench_by_uid: Mapping[str, Mapping[str, str]],
    exposure_by_uid: Mapping[str, Mapping[str, str]],
    train_nn_by_variant: Mapping[tuple[str, str, str], Mapping[str, float]],
    dataset_version: str,
) -> list[dict[str, str]]:
    """Aggregate retrospective per-sample error profiles across all 22 models under key OOD splits."""
    ood_variants = (
        ("sequence_similarity", "sim_80"),
        ("sequence_similarity", "sim_70"),
        ("sequence_similarity", "sim_50"),
        ("clade_held_out", "clade_anchor_loco"),
        ("clade_held_out", "hdpp4_merbeco_subclade"),
        ("clade_held_out", "hdpp4_non_merbeco_specificity"),
        ("temporal", "temporal_cutoff_2020"),
    )
    allowed = set(ood_variants)

    by_sample: dict[
        tuple[str, str, str, str], list[tuple[str, str, int, float]]
    ] = collections.defaultdict(list)
    for (mid, mfam, proto, variant, target), umap in oof_probs.items():
        if (proto, variant) not in allowed:
            continue
        for uid, (yt, yp) in umap.items():
            by_sample[(target, proto, variant, uid)].append((mid, mfam, yt, yp))

    out_rows: list[dict[str, str]] = []
    for (target, proto, variant, uid), entries in sorted(by_sample.items()):
        b = bench_by_uid[uid]
        e = exposure_by_uid[uid]
        yt = entries[0][2]
        nn_id = train_nn_by_variant[(proto, variant, target)][uid]

        all_probs = [p for _, _, _, p in entries]
        cl_probs = [p for m, _, _, p in entries if not m.startswith("plm_")]
        plm_probs = [p for m, _, _, p in entries if m.startswith("plm_")]

        def _err_frac(ps: Sequence[float]) -> float:
            if not ps:
                return 0.0
            return sum(1 for p in ps if (p >= 0.5) != (yt == 1)) / float(len(ps))

        frac_all = _err_frac(all_probs)
        mean_brier = statistics.mean((p - yt) ** 2 for p in all_probs)
        err_dir = "false_negative_prone" if yt == 1 else "false_positive_prone"

        out_rows.append(
            {
                "dataset_version": dataset_version,
                "target_receptor": target,
                "protocol": proto,
                "variant": variant,
                "unique_rbd_sequence_id": uid,
                "virus_name": b["virus_name"],
                "reference_anchor_id": b["reference_anchor_id"],
                "subgenus_or_clade": b["subgenus_or_clade"],
                "y_true": str(yt),
                "assay_categories": b[f"binds_{target}_assay_categories"],
                "n_measurements": b[f"binds_{target}_n_measurements"],
                "earliest_wetlab_pub_year": b["earliest_publication_year"],
                "earliest_public_db_year": e["earliest_public_db_year"],
                "exposure_proxy_tier_esm2": e["exposure_proxy_tier_esm2"],
                "train_nn_blosum62_identity": _fmt(nn_id),
                "n_models_evaluated": str(len(entries)),
                "frac_models_misclassified": _fmt(frac_all, 4),
                "frac_classical_misclassified": _fmt(_err_frac(cl_probs), 4),
                "frac_plm_misclassified": _fmt(_err_frac(plm_probs), 4),
                "mean_pred_prob_all": _fmt(statistics.mean(all_probs)),
                "mean_pred_prob_classical": _fmt(statistics.mean(cl_probs)) if cl_probs else "",
                "mean_pred_prob_plm": _fmt(statistics.mean(plm_probs)) if plm_probs else "",
                "mean_brier_all": _fmt(mean_brier),
                "error_direction": err_dir,
            }
        )

    # Sort hardest cases first within each (target, variant)
    out_rows.sort(
        key=lambda r: (
            r["target_receptor"],
            r["variant"],
            -float(r["frac_models_misclassified"]),
            -float(r["mean_brier_all"]),
            r["unique_rbd_sequence_id"],
        )
    )
    return out_rows


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run Checkpoint 5.1 statistical protocol-shift, exposure correlation, and error stratification."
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
        "--analysis-dir",
        type=Path,
        default=Path("results/analysis"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint5_1_error_analysis.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    try:
        config = load_benchmark_config(args.config)
        v = str(config["inputs"]["dataset_version"])

        shift_path = args.analysis_dir / f"protocol_shift_tests_{v}.csv"
        corr_path = args.analysis_dir / f"exposure_similarity_correlations_{v}.csv"
        strat_path = args.analysis_dir / f"error_stratification_{v}.csv"
        hard_path = args.analysis_dir / f"hard_cases_retrospective_{v}.csv"
        summary_path = args.analysis_dir / f"analysis_summary_{v}.json"

        all_outputs = (shift_path, corr_path, strat_path, hard_path, summary_path)
        if not args.allow_overwrite:
            existing = [p for p in all_outputs if p.exists()]
            if existing:
                raise FileExistsError(
                    "Refusing to overwrite existing Checkpoint 5.1 output(s) without --allow-overwrite: "
                    + ", ".join(str(p) for p in existing)
                )

        # Load locked Phase 2, 3, and 4 artifacts
        with Path(config["inputs"]["benchmark_csv"]).open("r", encoding="utf-8", newline="") as f:
            bench_by_uid = {r["unique_rbd_sequence_id"]: r for r in csv.DictReader(f)}
        with Path(config["inputs"]["exposure_proxy_csv"]).open("r", encoding="utf-8", newline="") as f:
            exposure_by_uid = {r["unique_rbd_sequence_id"]: r for r in csv.DictReader(f)}
        pairwise_lookup: dict[tuple[str, str], float] = {}
        with Path(config["inputs"]["pairwise_identity_csv"]).open("r", encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                a, b = r["uid_a"], r["uid_b"]
                pairwise_lookup[(a, b) if a < b else (b, a)] = float(r["identity_max_len"])

        split_rows_by_proto: dict[str, list[dict[str, str]]] = {}
        for proto, sinfo in config["inputs"]["split_files"].items():
            with Path(sinfo["path"]).open("r", encoding="utf-8", newline="") as f:
                split_rows_by_proto[proto] = list(csv.DictReader(f))

        with (args.results_dir / f"benchmark_predictions_{v}.csv").open(
            "r", encoding="utf-8", newline=""
        ) as f:
            pred_rows = list(csv.DictReader(f))
        with (args.results_dir / f"benchmark_oof_summary_{v}.csv").open(
            "r", encoding="utf-8", newline=""
        ) as f:
            oof_rows = list(csv.DictReader(f))

        logger.info(
            "Loaded %d predictions and %d OOF summaries for Checkpoint 5.1 analysis (%s).",
            len(pred_rows),
            len(oof_rows),
            v,
        )

        oof_probs = _build_per_sample_oof_probs(pred_rows)
        train_nn_by_variant = compute_sample_train_nn_identities(
            split_rows_by_proto, pairwise_lookup
        )

        shift_rows = compute_protocol_shift_tests(oof_rows, v)
        corr_rows = compute_exposure_and_similarity_correlations(
            oof_probs, exposure_by_uid, train_nn_by_variant, v
        )
        strat_rows = compute_error_stratification(
            oof_probs, bench_by_uid, exposure_by_uid, v
        )
        hard_rows = compute_hard_cases_retrospective(
            oof_probs, bench_by_uid, exposure_by_uid, train_nn_by_variant, v
        )

        write_csv_atomic(shift_rows, PROTOCOL_SHIFT_TEST_COLUMNS, shift_path, args.allow_overwrite)
        write_csv_atomic(corr_rows, EXPOSURE_CORRELATION_COLUMNS, corr_path, args.allow_overwrite)
        write_csv_atomic(strat_rows, ERROR_STRATIFICATION_COLUMNS, strat_path, args.allow_overwrite)
        write_csv_atomic(hard_rows, HARD_CASES_COLUMNS, hard_path, args.allow_overwrite)

        # Build structured JSON summary for downstream Checkpoint 5.2 & 5.3 reporting
        sig_shifts = [
            r
            for r in shift_rows
            if r["group_scope"] == "all_22_models"
            and r["metric"] == "pr_auc"
            and r["significant_fdr_005"] == "True"
        ]
        summary = {
            "dataset_version": v,
            "checkpoint": "5.1_error_and_reliability_statistics",
            "executed_utc": datetime.now(timezone.utc).isoformat(),
            "compliance": {
                "dec02_retrospective_only_no_hotspot_or_mutation_inference": True,
                "dec12_observational_correlation_only_no_causal_pretraining_claim": True,
            },
            "row_counts": {
                "protocol_shift_tests": len(shift_rows),
                "exposure_similarity_correlations": len(corr_rows),
                "error_stratification": len(strat_rows),
                "hard_cases_retrospective": len(hard_rows),
            },
            "significant_all22_pr_auc_shifts_fdr_lt_005": [
                {
                    "comparison_id": r["comparison_id"],
                    "mean_a": float(r["mean_a"]),
                    "mean_b": float(r["mean_b"]),
                    "mean_delta": float(r["mean_delta_b_minus_a"]),
                    "n_decreased": int(r["n_models_decreased"]),
                    "p_value_bh_fdr": float(r["p_value_bh_fdr"]),
                }
                for r in sig_shifts
            ],
            "output_artifact_sha256": {
                p.as_posix(): compute_sha256(p)
                for p in (shift_path, corr_path, strat_path, hard_path)
            },
        }
        summary_path.parent.mkdir(parents=True, exist_ok=True)
        summary_path.write_text(
            json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        logger.info(
            "Checkpoint 5.1 complete: shifts=%d | correlations=%d | strata=%d | hard_cases=%d",
            len(shift_rows),
            len(corr_rows),
            len(strat_rows),
            len(hard_rows),
        )
        return 0
    finally:
        _close_file_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
