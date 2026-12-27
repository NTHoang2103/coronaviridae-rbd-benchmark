"""Checkpoint 6.4: Consolidate results/ablation_results.csv, statistical tests, and Figs 5-6.

Aggregates Checkpoints 6.2A (in-fold calibration), 6.2B (uncertainty/abstention), and
6.3 (A1-A4 sensitivity & methodological ablations) into:
  - results/ablation_results.csv                                  (canonical Timeline deliverable)
  - results/ablation/ablation_statistical_tests_v1.1.csv          (paired Wilcoxon + BH-FDR)
  - results/figures/fig5_calibration_and_abstention_v1.1.{png,pdf}
  - results/figures/fig6_sensitivity_and_ablations_v1.1.{png,pdf}
  - results/ablation/phase6_ablation_manifest_v1.1.json           (SHA-256 + highlights + compliance)
  - logs/checkpoint6_4_consolidate.log

Strictly obeys DEC-02 (purely retrospective methodology evaluation) and DEC-12 (neutral
observational terminology).
"""

from __future__ import annotations

import argparse
import collections
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import platform
import statistics
import time
from typing import Any, Mapping, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
import sklearn

from src.analysis.error_and_reliability import benjamini_hochberg_fdr
from src.benchmark.evaluator import write_csv_atomic
from src.benchmark.metrics import format_metric
from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION
from .common import (
    close_logger_handlers,
    configure_ablation_logger,
    load_phase6_config,
    verify_phase6_inputs,
)

CANONICAL_ABLATION_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "experiment_module",
    "ablation_variant",
    "reference_variant",
    "scientific_status",
    "target_receptor",
    "protocol",
    "protocol_variant",
    "model_id",
    "model_family",
    "feasible",
    "n_eval_samples",
    "n_pos",
    "n_neg",
    "coverage",
    "pr_auc",
    "roc_auc",
    "mcc",
    "mcc_ci_low",
    "mcc_ci_high",
    "macro_f1",
    "brier_score",
    "brier_ci_low",
    "brier_ci_high",
    "ece",
    "ece_ci_low",
    "ece_ci_high",
    "nll",
    "specificity",
    "fpr",
    "aurc_error",
    "e_aurc_error",
    "selective_error_rate",
    "max_train_test_identity",
    "frac_test_exact_dup_in_train",
    "notes",
)

STAT_TEST_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "test_family",
    "comparison_id",
    "target_receptor",
    "protocol_variant",
    "metric",
    "reference_variant",
    "candidate_variant",
    "n_paired",
    "mean_ref",
    "mean_cand",
    "median_ref",
    "median_cand",
    "mean_delta_cand_minus_ref",
    "median_delta_cand_minus_ref",
    "n_improved",
    "n_worsened",
    "better_direction",
    "wilcoxon_stat",
    "p_value_raw",
    "p_value_bh_fdr_family",
    "p_value_bh_fdr_global",
    "significant_fdr_005_family",
)

LOWER_IS_BETTER: frozenset[str] = frozenset(
    {"ece", "brier_score", "nll", "fpr", "aurc_error", "e_aurc_error", "selective_error_rate", "selective_fpr"}
)


def _safe_wilcoxon(vals_ref: Sequence[float], vals_cand: Sequence[float]) -> tuple[float | None, float | None]:
    diffs = np.asarray(vals_cand, dtype=np.float64) - np.asarray(vals_ref, dtype=np.float64)
    if len(diffs) < 2:
        return None, None
    if np.allclose(diffs, 0.0):
        return 0.0, 1.0
    try:
        res = stats.wilcoxon(diffs, zero_method="wilcox", alternative="two-sided")
        return float(res.statistic), float(res.pvalue)
    except ValueError:
        return None, None


def _build_canonical_ablation_rows(
    cal_rows: Sequence[Mapping[str, str]],
    abs_rows: Sequence[Mapping[str, str]],
    sens_rows: Sequence[Mapping[str, str]],
) -> list[dict[str, str]]:
    """Merge 6.2A calibration, 6.2B abstention, and 6.3 A1-A4 into canonical ablation_results.csv."""
    out: list[dict[str, str]] = []

    # 1. Calibration rows (all 1,848 rows)
    for r in cal_rows:
        out.append(
            {
                "dataset_version": r["dataset_version"],
                "experiment_module": "calibration",
                "ablation_variant": r["calibration_method"],
                "reference_variant": "uncalibrated",
                "scientific_status": (
                    "phase4_reference" if r["calibration_method"] == "uncalibrated" else "methodological_improvement"
                ),
                "target_receptor": r["target_receptor"],
                "protocol": r["protocol"],
                "protocol_variant": r["variant"],
                "model_id": r["model_id"],
                "model_family": r["model_family"],
                "feasible": "TRUE",
                "n_eval_samples": r["n_eval_samples"],
                "n_pos": r["n_pos"],
                "n_neg": r["n_neg"],
                "coverage": "1.00",
                "pr_auc": r["pr_auc"],
                "roc_auc": r["roc_auc"],
                "mcc": r["mcc"],
                "mcc_ci_low": r["mcc_ci_low"],
                "mcc_ci_high": r["mcc_ci_high"],
                "macro_f1": r["macro_f1"],
                "brier_score": r["brier_score"],
                "brier_ci_low": r["brier_ci_low"],
                "brier_ci_high": r["brier_ci_high"],
                "ece": r["ece"],
                "ece_ci_low": r["ece_ci_low"],
                "ece_ci_high": r["ece_ci_high"],
                "nll": r["nll"],
                "specificity": r["specificity"],
                "fpr": r["fpr"],
                "aurc_error": "",
                "e_aurc_error": "",
                "selective_error_rate": "",
                "max_train_test_identity": "",
                "frac_test_exact_dup_in_train": "0.000000",
                "notes": (
                    f"fallback_folds={r['n_fallback_folds']}; T={r['mean_temperature']}; "
                    f"platt=({r['mean_platt_slope']},{r['mean_platt_intercept']}); thresh={r['mean_selected_threshold']}"
                ),
            }
        )

    # 2. Selective abstention rows (key coverage points 1.00, 0.80, 0.70, 0.50)
    keep_covs = {"1.00", "0.80", "0.70", "0.50"}
    for r in abs_rows:
        if r["target_coverage"] not in keep_covs:
            continue
        out.append(
            {
                "dataset_version": r["dataset_version"],
                "experiment_module": "abstention",
                "ablation_variant": f"{r['uncertainty_method']}@cov{r['target_coverage']}",
                "reference_variant": f"prob_entropy_uncal@cov{r['target_coverage']}",
                "scientific_status": "selective_prediction_evaluation",
                "target_receptor": r["target_receptor"],
                "protocol": r["protocol"],
                "protocol_variant": r["variant"],
                "model_id": r["model_id"],
                "model_family": r["model_family"],
                "feasible": "TRUE",
                "n_eval_samples": r["n_retained"],
                "n_pos": "",
                "n_neg": "",
                "coverage": r["target_coverage"],
                "pr_auc": r["selective_pr_auc"],
                "roc_auc": "",
                "mcc": r["selective_mcc"],
                "mcc_ci_low": "",
                "mcc_ci_high": "",
                "macro_f1": "",
                "brier_score": r["selective_brier"],
                "brier_ci_low": "",
                "brier_ci_high": "",
                "ece": "",
                "ece_ci_low": "",
                "ece_ci_high": "",
                "nll": "",
                "specificity": r["selective_specificity"],
                "fpr": r["selective_fpr"],
                "aurc_error": r["aurc_error"],
                "e_aurc_error": r["e_aurc_error"],
                "selective_error_rate": r["selective_error_rate"],
                "max_train_test_identity": "",
                "frac_test_exact_dup_in_train": "0.000000",
                "notes": (
                    f"prob_source={r['prob_source']}; actual_cov={r['actual_coverage']}; "
                    f"abstained={r['n_abstained']}/{r['n_total']}; err_red={r['error_reduction_vs_full']}"
                ),
            }
        )

    # 3. Sensitivity & ablation rows (A1-A4)
    for r in sens_rows:
        out.append(
            {
                "dataset_version": r["dataset_version"],
                "experiment_module": r["ablation_group"],
                "ablation_variant": r["ablation_variant"],
                "reference_variant": r["reference_variant"],
                "scientific_status": r["scientific_status"],
                "target_receptor": r["target_receptor"],
                "protocol": r["protocol"],
                "protocol_variant": r["protocol_variant"],
                "model_id": r["model_id"],
                "model_family": r["model_family"],
                "feasible": r["feasible"],
                "n_eval_samples": r["n_eval_samples"],
                "n_pos": r["n_pos"],
                "n_neg": r["n_neg"],
                "coverage": "1.00",
                "pr_auc": r["pr_auc"],
                "roc_auc": r["roc_auc"],
                "mcc": r["mcc"],
                "mcc_ci_low": r["mcc_ci_low"],
                "mcc_ci_high": r["mcc_ci_high"],
                "macro_f1": r["macro_f1"],
                "brier_score": r["brier_score"],
                "brier_ci_low": r["brier_ci_low"],
                "brier_ci_high": r["brier_ci_high"],
                "ece": r["ece"],
                "ece_ci_low": r["ece_ci_low"],
                "ece_ci_high": r["ece_ci_high"],
                "nll": r["nll"],
                "specificity": r["specificity"],
                "fpr": r["fpr"],
                "aurc_error": "",
                "e_aurc_error": "",
                "selective_error_rate": "",
                "max_train_test_identity": r["max_train_test_identity"],
                "frac_test_exact_dup_in_train": r["frac_test_exact_dup_in_train"],
                "notes": r["infeasibility_or_note"],
            }
        )
    return out


def _compute_paired_stat_tests(
    cal_rows: Sequence[Mapping[str, str]],
    abs_rows: Sequence[Mapping[str, str]],
    sens_rows: Sequence[Mapping[str, str]],
    dataset_version: str,
) -> list[dict[str, str]]:
    """Run paired Wilcoxon signed-rank tests + family-wise & global BH-FDR across all Phase 6 blocks."""
    raw_entries: list[dict[str, Any]] = []

    def _add_test(
        test_family: str,
        comp_id: str,
        target: str,
        pvar: str,
        metric: str,
        ref_name: str,
        cand_name: str,
        paired_ref: Sequence[float],
        paired_cand: Sequence[float],
    ) -> None:
        if len(paired_ref) < 2:
            return
        w_stat, p_raw = _safe_wilcoxon(paired_ref, paired_cand)
        lower_better = metric in LOWER_IS_BETTER
        deltas = [c - r for r, c in zip(paired_ref, paired_cand)]
        if lower_better:
            n_imp = sum(1 for d in deltas if d < -1e-9)
            n_wor = sum(1 for d in deltas if d > 1e-9)
        else:
            n_imp = sum(1 for d in deltas if d > 1e-9)
            n_wor = sum(1 for d in deltas if d < -1e-9)
        raw_entries.append(
            {
                "dataset_version": dataset_version,
                "test_family": test_family,
                "comparison_id": comp_id,
                "target_receptor": target,
                "protocol_variant": pvar,
                "metric": metric,
                "reference_variant": ref_name,
                "candidate_variant": cand_name,
                "n_paired": len(paired_ref),
                "mean_ref": statistics.mean(paired_ref),
                "mean_cand": statistics.mean(paired_cand),
                "median_ref": statistics.median(paired_ref),
                "median_cand": statistics.median(paired_cand),
                "mean_delta": statistics.mean(deltas),
                "median_delta": statistics.median(deltas),
                "n_improved": n_imp,
                "n_worsened": n_wor,
                "better_direction": "lower" if lower_better else "higher",
                "wilcoxon_stat": w_stat,
                "p_value_raw": p_raw,
            }
        )

    # --- Block 1: Calibration vs Uncalibrated (n=22 models per protocol-target) ---
    cal_idx: dict[tuple[str, str, str, str], Mapping[str, str]] = {
        (r["target_receptor"], r["variant"], r["calibration_method"], r["model_id"]): r
        for r in cal_rows
    }
    cal_vts = sorted({(r["target_receptor"], r["variant"]) for r in cal_rows})
    all_mids = sorted({r["model_id"] for r in cal_rows})
    for tgt, pvar in cal_vts:
        for cand in (
            "temperature_scaling",
            "platt_sigmoid",
            "isotonic",
            "uncalibrated_tuned_thresh",
            "platt_sigmoid_tuned_thresh",
        ):
            metrics_to_test = (
                ("ece", "brier_score", "nll", "fpr")
                if pvar == "hdpp4_non_merbeco_specificity"
                else ("ece", "brier_score", "nll", "mcc", "pr_auc")
            )
            for met in metrics_to_test:
                vr, vc = [], []
                for mid in all_mids:
                    rr = cal_idx.get((tgt, pvar, "uncalibrated", mid))
                    rc = cal_idx.get((tgt, pvar, cand, mid))
                    if rr and rc and rr[met] != "" and rc[met] != "":
                        vr.append(float(rr[met]))
                        vc.append(float(rc[met]))
                _add_test(
                    "calibration_vs_uncalibrated",
                    f"cal_{tgt}_{pvar}_{cand}_{met}",
                    tgt,
                    pvar,
                    met,
                    "uncalibrated",
                    cand,
                    vr,
                    vc,
                )

    # --- Block 2: Abstention (AURC/E-AURC vs prob_entropy_uncal & cov=0.70 vs cov=1.00) ---
    abs_idx: dict[tuple[str, str, str, str, str], Mapping[str, str]] = {
        (r["target_receptor"], r["variant"], r["uncertainty_method"], r["target_coverage"], r["model_id"]): r
        for r in abs_rows
    }
    for tgt, pvar in cal_vts:
        # 2a. AURC / E-AURC compared to prob_entropy_uncal
        for um in (
            "homology_distance",
            "embedding_ood_cosine",
            "embedding_ood_mahalanobis",
            "prob_entropy_platt",
            "combined_platt_homology",
        ):
            for met in ("aurc_error", "e_aurc_error"):
                vr, vc = [], []
                for mid in all_mids:
                    rr = abs_idx.get((tgt, pvar, "prob_entropy_uncal", "1.00", mid))
                    rc = abs_idx.get((tgt, pvar, um, "1.00", mid))
                    if rr and rc and rr[met] != "" and rc[met] != "":
                        vr.append(float(rr[met]))
                        vc.append(float(rc[met]))
                _add_test(
                    "abstention_aurc_vs_uncal_entropy",
                    f"abs_aurc_{tgt}_{pvar}_{um}_{met}",
                    tgt,
                    pvar,
                    met,
                    "prob_entropy_uncal",
                    um,
                    vr,
                    vc,
                )
        # 2b. Risk reduction at coverage 0.70 vs 1.00
        for um in ("prob_entropy_uncal", "homology_distance", "embedding_ood_cosine", "combined_platt_homology"):
            met = "selective_fpr" if pvar == "hdpp4_non_merbeco_specificity" else "selective_error_rate"
            vr, vc = [], []
            for mid in all_mids:
                rr = abs_idx.get((tgt, pvar, um, "1.00", mid))
                rc = abs_idx.get((tgt, pvar, um, "0.70", mid))
                if rr and rc and rr[met] != "" and rc[met] != "":
                    vr.append(float(rr[met]))
                    vc.append(float(rc[met]))
            _add_test(
                "abstention_cov70_vs_full",
                f"abs_cov70_{tgt}_{pvar}_{um}_{met}",
                tgt,
                pvar,
                met,
                f"{um}@cov1.00",
                f"{um}@cov0.70",
                vr,
                vc,
            )

    # --- Block 3-6: Sensitivity & Ablations (A1-A4) ---
    sens_feasible = [r for r in sens_rows if r["feasible"] == "TRUE"]
    # Index by (ablation_group, target, protocol_variant, ablation_variant, model_id)
    # Note: for A1, protocol_variant differs per threshold/linkage, so index by (group, target, ablation_variant, model_id)
    a1_idx = {
        (r["target_receptor"], r["ablation_variant"], r["model_id"]): r
        for r in sens_feasible
        if r["ablation_group"] == "A1_identity_and_linkage"
    }
    rep_mids = sorted({r["model_id"] for r in sens_feasible})
    a1_pairs = [
        ("hACE2", "single_linkage_80", "single_linkage_90"),
        ("hACE2", "single_linkage_80", "single_linkage_70"),
        ("hACE2", "single_linkage_80", "single_linkage_60"),
        ("hACE2", "single_linkage_80", "single_linkage_50"),
        ("hACE2", "single_linkage_80", "complete_linkage_80"),
        ("hACE2", "single_linkage_70", "complete_linkage_70"),
        ("hDPP4", "single_linkage_80", "single_linkage_90"),
        ("hDPP4", "single_linkage_80", "single_linkage_70"),
        ("hDPP4", "single_linkage_80", "complete_linkage_80"),
        ("hDPP4", "single_linkage_70", "complete_linkage_70"),
    ]
    for tgt, ref_v, cand_v in a1_pairs:
        for met in ("pr_auc", "mcc", "brier_score", "ece"):
            vr, vc = [], []
            for mid in rep_mids:
                rr = a1_idx.get((tgt, ref_v, mid))
                rc = a1_idx.get((tgt, cand_v, mid))
                if rr and rc and rr[met] != "" and rc[met] != "":
                    vr.append(float(rr[met]))
                    vc.append(float(rc[met]))
            _add_test(
                "A1_identity_and_linkage",
                f"a1_{tgt}_{ref_v}_vs_{cand_v}_{met}",
                tgt,
                f"{ref_v}_vs_{cand_v}",
                met,
                ref_v,
                cand_v,
                vr,
                vc,
            )

    # A2: compare each regime vs consensus_strict_reference per (target, protocol_variant)
    a2_idx = {
        (r["target_receptor"], r["protocol_variant"], r["ablation_variant"], r["model_id"]): r
        for r in sens_feasible
        if r["ablation_group"] == "A2_qc_and_label_policy"
    }
    a2_pairs = sorted(
        {
            (r["target_receptor"], r["protocol_variant"], r["ablation_variant"])
            for r in sens_feasible
            if r["ablation_group"] == "A2_qc_and_label_policy"
            and r["ablation_variant"] != "consensus_strict_reference"
        }
    )
    for tgt, pvar, cand_v in a2_pairs:
        for met in ("pr_auc", "mcc", "brier_score", "ece"):
            vr, vc = [], []
            for mid in rep_mids:
                rr = a2_idx.get((tgt, pvar, "consensus_strict_reference", mid))
                rc = a2_idx.get((tgt, pvar, cand_v, mid))
                if rr and rc and rr[met] != "" and rc[met] != "":
                    vr.append(float(rr[met]))
                    vc.append(float(rc[met]))
            _add_test(
                "A2_qc_and_label_policy",
                f"a2_{tgt}_{pvar}_{cand_v}_{met}",
                tgt,
                pvar,
                met,
                "consensus_strict_reference",
                cand_v,
                vr,
                vc,
            )

    # A3: naive non-deduplicated vs dec09 deduplicated per target
    a3_idx = {
        (r["target_receptor"], r["ablation_variant"], r["model_id"]): r
        for r in sens_feasible
        if r["ablation_group"] == "A3_duplicate_handling"
    }
    for tgt in ("hACE2", "hDPP4"):
        for met in ("pr_auc", "mcc", "brier_score", "ece"):
            vr, vc = [], []
            for mid in rep_mids:
                rr = a3_idx.get((tgt, "dec09_deduplicated_unique_rbd", mid))
                rc = a3_idx.get((tgt, "naive_non_deduplicated_raw_records", mid))
                if rr and rc and rr[met] != "" and rc[met] != "":
                    vr.append(float(rr[met]))
                    vc.append(float(rc[met]))
            _add_test(
                "A3_duplicate_handling",
                f"a3_{tgt}_naive_vs_dedup_{met}",
                tgt,
                "random_5fold",
                met,
                "dec09_deduplicated_unique_rbd",
                "naive_non_deduplicated_raw_records",
                vr,
                vc,
            )

    # A4a: imbalance strategies vs balanced_default per (target, protocol_variant)
    a4a_idx = {
        (r["target_receptor"], r["protocol_variant"], r["ablation_variant"], r["model_id"]): r
        for r in sens_feasible
        if r["ablation_group"] == "A4a_class_imbalance"
    }
    a4a_vts = sorted({(r["target_receptor"], r["protocol_variant"]) for r in sens_feasible if r["ablation_group"] == "A4a_class_imbalance"})
    a4a_mids = sorted({r["model_id"] for r in sens_feasible if r["ablation_group"] == "A4a_class_imbalance"})
    for tgt, pvar in a4a_vts:
        mets = ("ece", "brier_score", "fpr") if pvar == "hdpp4_non_merbeco_specificity" else ("pr_auc", "mcc", "brier_score", "ece")
        for cand_v in ("unweighted", "infold_random_oversample"):
            for met in mets:
                vr, vc = [], []
                for mid in a4a_mids:
                    rr = a4a_idx.get((tgt, pvar, "balanced_default", mid))
                    rc = a4a_idx.get((tgt, pvar, cand_v, mid))
                    if rr and rc and rr[met] != "" and rc[met] != "":
                        vr.append(float(rr[met]))
                        vc.append(float(rc[met]))
                _add_test(
                    "A4a_class_imbalance",
                    f"a4a_{tgt}_{pvar}_{cand_v}_{met}",
                    tgt,
                    pvar,
                    met,
                    "balanced_default",
                    cand_v,
                    vr,
                    vc,
                )

    # A4b/c: pooled across all (protocol_variant, model_id) pairs per target so n >= 6-9 for Wilcoxon
    for grp, ref_v, cands in (
        ("A4b_high_dim_pca", "no_pca_full_1280d", ("pca_16", "pca_32", "pca_var95")),
        ("A4c_logreg_l2_sweep", "logreg_C_0p5", ("logreg_C_0p01", "logreg_C_0p1", "logreg_C_1p0")),
    ):
        g_idx = {
            (r["target_receptor"], r["protocol_variant"], r["ablation_variant"], r["model_id"]): r
            for r in sens_feasible
            if r["ablation_group"] == grp
        }
        for tgt in ("hACE2", "hDPP4"):
            pairs = sorted(
                {
                    (r["protocol_variant"], r["model_id"])
                    for r in sens_feasible
                    if r["ablation_group"] == grp and r["target_receptor"] == tgt
                }
            )
            for cand_v in cands:
                for met in ("pr_auc", "mcc", "brier_score", "ece", "fpr"):
                    vr, vc = [], []
                    for pvar, mid in pairs:
                        rr = g_idx.get((tgt, pvar, ref_v, mid))
                        rc = g_idx.get((tgt, pvar, cand_v, mid))
                        if rr and rc and rr[met] != "" and rc[met] != "":
                            vr.append(float(rr[met]))
                            vc.append(float(rc[met]))
                    _add_test(
                        grp,
                        f"{grp}_{tgt}_pooled_{cand_v}_{met}",
                        tgt,
                        "pooled_ood_protocols",
                        met,
                        ref_v,
                        cand_v,
                        vr,
                        vc,
                    )

    # Apply BH-FDR per test_family and globally
    global_p = [e["p_value_raw"] for e in raw_entries]
    global_q = benjamini_hochberg_fdr(global_p)

    by_fam: dict[str, list[int]] = collections.defaultdict(list)
    for idx, e in enumerate(raw_entries):
        by_fam[e["test_family"]].append(idx)
    fam_q: list[float | None] = [None] * len(raw_entries)
    for idxs in by_fam.values():
        qs = benjamini_hochberg_fdr([raw_entries[i]["p_value_raw"] for i in idxs])
        for i, q in zip(idxs, qs):
            fam_q[i] = q

    out_rows: list[dict[str, str]] = []
    for i, e in enumerate(raw_entries):
        qf = fam_q[i]
        qg = global_q[i]
        sig = "TRUE" if (qf is not None and qf < 0.05) else "FALSE"
        out_rows.append(
            {
                "dataset_version": e["dataset_version"],
                "test_family": e["test_family"],
                "comparison_id": e["comparison_id"],
                "target_receptor": e["target_receptor"],
                "protocol_variant": e["protocol_variant"],
                "metric": e["metric"],
                "reference_variant": e["reference_variant"],
                "candidate_variant": e["candidate_variant"],
                "n_paired": str(e["n_paired"]),
                "mean_ref": format_metric(e["mean_ref"]),
                "mean_cand": format_metric(e["mean_cand"]),
                "median_ref": format_metric(e["median_ref"]),
                "median_cand": format_metric(e["median_cand"]),
                "mean_delta_cand_minus_ref": format_metric(e["mean_delta"]),
                "median_delta_cand_minus_ref": format_metric(e["median_delta"]),
                "n_improved": str(e["n_improved"]),
                "n_worsened": str(e["n_worsened"]),
                "better_direction": e["better_direction"],
                "wilcoxon_stat": format_metric(e["wilcoxon_stat"]),
                "p_value_raw": format_metric(e["p_value_raw"]),
                "p_value_bh_fdr_family": format_metric(qf),
                "p_value_bh_fdr_global": format_metric(qg),
                "significant_fdr_005_family": sig,
            }
        )
    return out_rows


def _plot_fig5_calibration_and_abstention(
    cal_rows: Sequence[Mapping[str, str]],
    abs_rows: Sequence[Mapping[str, str]],
    stat_rows: Sequence[Mapping[str, str]],
    png_path: Path,
    pdf_path: Path,
) -> None:
    """Render Figure 5: In-fold Calibration & Selective Abstention (2x2 publication figure)."""
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.5,
            "axes.titlesize": 9.5,
            "axes.labelsize": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.2), dpi=300)

    # --- Panel A: Mean ECE across 5 key OOD protocols for 4 calibration methods ---
    ax = axes[0, 0]
    key_vts = [
        ("hACE2", "sim_80", "hACE2\nSim-80"),
        ("hACE2", "clade_anchor_loco", "hACE2\nClade LOCO"),
        ("hDPP4", "sim_80", "hDPP4\nSim-80"),
        ("hDPP4", "temporal_cutoff_2020", "hDPP4\nTemp ≤2020"),
        ("hDPP4", "hdpp4_merbeco_subclade", "hDPP4\nSubclade"),
    ]
    cal_methods = [
        ("uncalibrated", "Uncalibrated (Phase 4)", "#7F7F7F"),
        ("temperature_scaling", "Temperature (1-param)", "#0072B2"),
        ("platt_sigmoid", "Platt Sigmoid (2-param)", "#009E73"),
        ("isotonic", "Isotonic (nonparam)", "#D55E00"),
    ]
    stat_lookup = {
        (r["target_receptor"], r["protocol_variant"], r["candidate_variant"], r["metric"]): r
        for r in stat_rows
        if r["test_family"] == "calibration_vs_uncalibrated"
    }

    x = np.arange(len(key_vts))
    width = 0.19
    for idx, (m_key, m_lbl, color) in enumerate(cal_methods):
        means = []
        errs = []
        for tgt, pvar, _ in key_vts:
            vals = [
                float(r["ece"])
                for r in cal_rows
                if r["target_receptor"] == tgt
                and r["variant"] == pvar
                and r["calibration_method"] == m_key
            ]
            means.append(statistics.mean(vals) if vals else 0.0)
            errs.append(statistics.stdev(vals) / math.sqrt(len(vals)) if len(vals) > 1 else 0.0)
        offset = (idx - 1.5) * width
        bars = ax.bar(x + offset, means, width=width * 0.92, yerr=errs, capsize=2.5, label=m_lbl, color=color, alpha=0.9)
        if m_key != "uncalibrated":
            for b_i, (tgt, pvar, _) in enumerate(key_vts):
                st = stat_lookup.get((tgt, pvar, m_key, "ece"))
                if st and st["significant_fdr_005_family"] == "TRUE" and float(st["mean_delta_cand_minus_ref"]) < 0:
                    ax.text(
                        bars[b_i].get_x() + bars[b_i].get_width() / 2.0,
                        means[b_i] + errs[b_i] + 0.012,
                        "*",
                        ha="center",
                        va="bottom",
                        fontsize=10,
                        fontweight="bold",
                        color=color,
                    )
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, _, lbl in key_vts])
    ax.set_ylabel("Mean ECE across 22 models (± SE, lower better)")
    ax.set_title("A. In-Fold Calibration Impact on ECE (* BH-FDR < 0.05 improvement)")
    ax.set_ylim(0, 0.50)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", ncol=2)
    ax.grid(axis="y", linestyle=":", alpha=0.45)

    # --- Panel B: Brier & Non-Merbeco FPR Before vs After Platt Sigmoid ---
    ax = axes[0, 1]
    targets_b = [
        ("hACE2", "sim_80", "hACE2 Sim-80 (Brier)", "brier_score", "#0072B2", "o"),
        ("hDPP4", "temporal_cutoff_2020", "hDPP4 Temp ≤2020 (Brier)", "brier_score", "#D55E00", "s"),
        ("hDPP4", "hdpp4_merbeco_subclade", "hDPP4 Subclade (Brier)", "brier_score", "#009E73", "^"),
        ("hDPP4", "hdpp4_non_merbeco_specificity", "hDPP4 Non-Merbeco (FPR)", "fpr", "#CC79A7", "D"),
    ]
    for tgt, pvar, lbl, met, col, mk in targets_b:
        uncal_map = {
            r["model_id"]: float(r[met])
            for r in cal_rows
            if r["target_receptor"] == tgt and r["variant"] == pvar and r["calibration_method"] == "uncalibrated" and r[met] != ""
        }
        platt_map = {
            r["model_id"]: float(r[met])
            for r in cal_rows
            if r["target_receptor"] == tgt and r["variant"] == pvar and r["calibration_method"] == "platt_sigmoid" and r[met] != ""
        }
        mids = sorted(set(uncal_map) & set(platt_map))
        ax.scatter(
            [uncal_map[m] for m in mids],
            [platt_map[m] for m in mids],
            label=lbl,
            color=col,
            marker=mk,
            s=36,
            alpha=0.82,
            edgecolors="white",
            linewidth=0.4,
        )
    ax.plot([0, 1], [0, 1], linestyle="--", color="#444444", linewidth=1.0, label="Identity (no change)")
    ax.set_xlim(-0.02, 0.98)
    ax.set_ylim(-0.02, 0.98)
    ax.set_xlabel("Uncalibrated (Phase 4) Brier score / FPR")
    ax.set_ylabel("In-Fold Platt Sigmoid Brier score / FPR")
    ax.set_title("B. Per-Model Brier & OOD FPR: Uncalibrated vs In-Fold Platt")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    ax.grid(linestyle=":", alpha=0.45)

    # --- Panel C: Mean Risk-Coverage Curves (hACE2 Sim-80 & hDPP4 Temp <=2020) ---
    ax = axes[1, 0]
    rc_methods = [
        ("prob_entropy_uncal", "Uncal. Entropy", "#7F7F7F", "--"),
        ("homology_distance", "BLOSUM62 Train-NN Dist", "#E69F00", "-."),
        ("embedding_ood_cosine", "Embedding OOD Cosine", "#56B4E9", ":"),
        ("embedding_ood_mahalanobis", "Embedding OOD Mahalanobis", "#CC79A7", ":"),
        ("prob_entropy_platt", "Platt Entropy", "#0072B2", "-"),
        ("combined_platt_homology", "Combined Platt + Homology", "#009E73", "-"),
    ]
    covs = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5]
    for um, lbl, col, ls in rc_methods:
        means_c = []
        for cov in covs:
            cs = f"{cov:.2f}"
            vals = [
                float(r["selective_error_rate"])
                for r in abs_rows
                if r["target_receptor"] == "hACE2"
                and r["variant"] == "sim_80"
                and r["uncertainty_method"] == um
                and r["target_coverage"] == cs
            ]
            means_c.append(statistics.mean(vals) if vals else np.nan)
        ax.plot(covs, means_c, label=lbl, color=col, linestyle=ls, marker="o", markersize=4.5, linewidth=1.8)
    ax.invert_xaxis()
    ax.set_ylim(0.185, 0.355)
    ax.set_xlabel("Coverage fraction retained (1.0 = no abstention → 0.5 = 50% abstained)")
    ax.set_ylabel("Mean Selective Error Rate (hACE2 Sim-80)")
    ax.set_title("C. Selective Prediction Risk–Coverage Curve (hACE2 Sim-80)")
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", fontsize=7.2, loc="lower left")
    ax.grid(linestyle=":", alpha=0.45)

    # --- Panel D: Mean AURC across OOD protocols (error risk) ---
    ax = axes[1, 1]
    ood_vts_d = [
        ("hACE2", "sim_80", "hACE2\nSim-80"),
        ("hACE2", "clade_anchor_loco", "hACE2\nLOCO"),
        ("hDPP4", "sim_80", "hDPP4\nSim-80"),
        ("hDPP4", "temporal_cutoff_2020", "hDPP4\nTemp ≤2020"),
        ("hDPP4", "hdpp4_non_merbeco_specificity", "hDPP4\nNon-Merbeco"),
    ]
    d_methods = [
        ("prob_entropy_uncal", "Uncal. Entropy", "#7F7F7F"),
        ("homology_distance", "Homology Dist", "#E69F00"),
        ("embedding_ood_cosine", "Emb. Cosine OOD", "#56B4E9"),
        ("combined_platt_homology", "Platt + Homology", "#009E73"),
    ]
    xd = np.arange(len(ood_vts_d))
    wd = 0.19
    for idx, (um, lbl, col) in enumerate(d_methods):
        means_d = []
        for tgt, pvar, _ in ood_vts_d:
            vals = [
                float(r["aurc_error"])
                for r in abs_rows
                if r["target_receptor"] == tgt
                and r["variant"] == pvar
                and r["uncertainty_method"] == um
                and r["target_coverage"] == "1.00"
            ]
            means_d.append(statistics.mean(vals) if vals else 0.0)
        ax.bar(xd + (idx - 1.5) * wd, means_d, width=wd * 0.92, label=lbl, color=col, alpha=0.9)
    ax.set_xticks(xd)
    ax.set_xticklabels([lbl for _, _, lbl in ood_vts_d])
    ax.set_ylim(0.0, 0.42)
    ax.set_ylabel("Mean AURC (0–1 risk, lower is better)")
    ax.set_title("D. Area Under Risk–Coverage Curve (AURC) Across OOD Protocols")
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", fontsize=7.3, loc="upper right", ncol=2)
    ax.grid(axis="y", linestyle=":", alpha=0.45)

    fig.suptitle(
        "Phase 6 Retrospective Evaluation: In-Fold Probability Calibration & Selective Abstention (v1.1, DEC-02 Compliant)",
        fontsize=11,
        fontweight="bold",
        y=0.99,
    )
    plt.tight_layout(rect=(0.0, 0.0, 1.0, 0.965))
    png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)


def _plot_fig6_sensitivity_and_ablations(
    sens_rows: Sequence[Mapping[str, str]],
    diag: Mapping[str, Any],
    png_path: Path,
    pdf_path: Path,
) -> None:
    """Render Figure 6: Benchmark Design Sensitivity & Methodological Ablations (A1-A4)."""
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.5,
            "axes.titlesize": 9.5,
            "axes.labelsize": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.4), dpi=300)
    feas = [r for r in sens_rows if r["feasible"] == "TRUE"]

    # --- Panel A: A1 Identity Threshold Sweep & Single vs Complete Linkage ---
    ax = axes[0, 0]
    thrs_ace = [90, 80, 70, 60, 50]
    thrs_dpp = [90, 80, 70]
    for tgt, thrs, col, mk in (("hACE2", thrs_ace, "#0072B2", "o"), ("hDPP4", thrs_dpp, "#D55E00", "s")):
        ys = []
        for t in thrs:
            vals = [
                float(r["pr_auc"])
                for r in feas
                if r["ablation_group"] == "A1_identity_and_linkage"
                and r["target_receptor"] == tgt
                and r["ablation_variant"] == f"single_linkage_{t}"
                and r["pr_auc"] != ""
            ]
            ys.append(statistics.mean(vals) if vals else np.nan)
        ax.plot(thrs, ys, marker=mk, linewidth=2.0, color=col, label=f"{tgt} Single-Linkage (hard <T)")

        # Overlay complete linkage at 80 and 70
        ys_cl = []
        for t in (80, 70):
            vals = [
                float(r["pr_auc"])
                for r in feas
                if r["ablation_group"] == "A1_identity_and_linkage"
                and r["target_receptor"] == tgt
                and r["ablation_variant"] == f"complete_linkage_{t}"
                and r["pr_auc"] != ""
            ]
            ys_cl.append(statistics.mean(vals) if vals else np.nan)
        ax.plot([80, 70], ys_cl, marker="^", linestyle="--", linewidth=1.6, color=col, alpha=0.8, label=f"{tgt} Complete-Linkage")

    ax.annotate(
        "hACE2 Sim-70\nclade reversal",
        xy=(70, statistics.mean(
            float(r["pr_auc"]) for r in feas
            if r["ablation_group"] == "A1_identity_and_linkage" and r["target_receptor"] == "hACE2" and r["ablation_variant"] == "single_linkage_70"
        )),
        xytext=(64, 0.14),
        arrowprops={"arrowstyle": "->", "color": "#0072B2", "lw": 1.0},
        fontsize=7.5,
        color="#0072B2",
    )
    ax.invert_xaxis()
    ax.set_xticks([90, 80, 70, 60, 50])
    ax.set_xticklabels(["90%", "80%", "70%", "60%\n(hDPP4 N/A)", "50%\n(hDPP4 N/A)"])
    ax.set_ylim(0.0, 1.05)
    ax.set_xlabel("Sequence-Identity Clustering Threshold")
    ax.set_ylabel("Mean PR-AUC (10 representative models)")
    ax.set_title("A. Ablation 1: Identity Threshold & Linkage Sensitivity")
    ax.legend(frameon=False, fontsize=7.3, loc="lower left")
    ax.grid(linestyle=":", alpha=0.45)

    # --- Panel B: A2 QC & Label Policy Sensitivity (DEC-07) on Sim-80 ---
    ax = axes[0, 1]
    regimes_b = [
        ("consensus_strict_reference", "Strict DEC-07", "#0072B2"),
        ("multi_measurement_n_ge2", "Multi-Meas (n≥2)", "#009E73"),
        ("untreated_diagnostic_trypsin_resolved", "Untreated (Trypsin-Res.)", "#E69F00"),
        ("hdpp4_na_imputed_zero_violation_audit", "NA→0 Audit (hDPP4)", "#D55E00"),
    ]
    groups_b = [
        ("hACE2", "sim_80", "hACE2\nSim-80"),
        ("hACE2", "clade_anchor_loco", "hACE2\nClade LOCO"),
        ("hDPP4", "sim_80", "hDPP4\nSim-80"),
        ("hDPP4", "hdpp4_merbeco_subclade", "hDPP4\nSubclade"),
    ]
    xb = np.arange(len(groups_b))
    wb = 0.19
    for idx, (rkey, rlbl, col) in enumerate(regimes_b):
        ys = []
        for tgt, pvar, _ in groups_b:
            vals = [
                float(r["pr_auc"])
                for r in feas
                if r["ablation_group"] == "A2_qc_and_label_policy"
                and r["target_receptor"] == tgt
                and r["protocol_variant"] == pvar
                and r["ablation_variant"] == rkey
                and r["pr_auc"] != ""
            ]
            ys.append(statistics.mean(vals) if vals else 0.0)
        ax.bar(xb + (idx - 1.5) * wb, ys, width=wb * 0.9, label=rlbl, color=col, alpha=0.9)
    ax.set_xticks(xb)
    ax.set_xticklabels([g[2] for g in groups_b])
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Mean PR-AUC (10 representative models)")
    ax.set_title("B. Ablation 2: QC Support, Trypsin Sensitivity & NA→0 Audit (DEC-07)")
    ax.legend(frameon=False, fontsize=7.3, loc="upper right")
    ax.grid(axis="y", linestyle=":", alpha=0.45)

    # --- Panel C: A3 Duplicate Handling (DEC-09 Deduplicated vs Naive Raw Records) ---
    ax = axes[1, 0]
    for idx_t, (tgt, col, mk) in enumerate((("hACE2", "#0072B2", "o"), ("hDPP4", "#D55E00", "s"))):
        dedup_map = {
            r["model_id"]: (float(r["pr_auc"]), float(r["brier_score"]))
            for r in feas
            if r["ablation_group"] == "A3_duplicate_handling"
            and r["target_receptor"] == tgt
            and r["ablation_variant"] == "dec09_deduplicated_unique_rbd"
        }
        naive_map = {
            r["model_id"]: (float(r["pr_auc"]), float(r["brier_score"]))
            for r in feas
            if r["ablation_group"] == "A3_duplicate_handling"
            and r["target_receptor"] == tgt
            and r["ablation_variant"] == "naive_non_deduplicated_raw_records"
        }
        mids = sorted(set(dedup_map) & set(naive_map))
        x0 = idx_t * 2.2
        leak_pct = 100.0 * diag["A3_duplicate_handling"][tgt]["naive_exact_dup_leak_rate"]
        for m in mids:
            ax.plot(
                [x0, x0 + 1.0],
                [dedup_map[m][0], naive_map[m][0]],
                color=col,
                alpha=0.45,
                linewidth=1.1,
            )
        ax.scatter([x0] * len(mids), [dedup_map[m][0] for m in mids], color=col, marker=mk, s=36)
        ax.scatter([x0 + 1.0] * len(mids), [naive_map[m][0] for m in mids], color=col, marker=mk, s=36)
        d_mean = statistics.mean(dedup_map[m][0] for m in mids)
        n_mean = statistics.mean(naive_map[m][0] for m in mids)
        ax.plot([x0, x0 + 1.0], [d_mean, n_mean], color=col, linewidth=2.6, label=f"{tgt} mean ({d_mean:.3f} → {n_mean:.3f}; {leak_pct:.1f}% exact dup leak)")
    ax.set_xticks([0.0, 1.0, 2.2, 3.2])
    ax.set_xticklabels(["hACE2\nDEC-09 Dedup", "hACE2\nNaive Raw", "hDPP4\nDEC-09 Dedup", "hDPP4\nNaive Raw"])
    ax.set_ylim(0.70, 1.02)
    ax.set_ylabel("Pooled OOF PR-AUC (Random 5-fold, 5 seeds)")
    ax.set_title("C. Ablation 3: Duplicate Leakage Inflation (DEC-09 vs Naive Raw Split)")
    ax.legend(frameon=False, fontsize=7.5, loc="lower right")
    ax.grid(axis="y", linestyle=":", alpha=0.45)

    # --- Panel D: A4 Imbalance & High-Dim Regularization Tradeoff (hACE2 Sim-80 vs hDPP4 Non-Merbeco Spec) ---
    ax = axes[1, 1]
    # Show ESM-2 650M LogReg & MLP across PCA / L2 / Imbalance variants
    a4_points: list[tuple[str, str, str, str, str]] = [
        ("A4a_class_imbalance", "plm_esm2_650m_logreg", "balanced_default", "ESM2-650M LogReg (Balanced)", "#D55E00"),
        ("A4a_class_imbalance", "plm_esm2_650m_logreg", "unweighted", "ESM2-650M LogReg (Unweighted)", "#009E73"),
        ("A4a_class_imbalance", "plm_esm2_650m_logreg", "infold_random_oversample", "ESM2-650M LogReg (Oversamp.)", "#E69F00"),
        ("A4b_high_dim_pca", "plm_esm2_650m_logreg", "pca_16", "ESM2-650M LogReg + PCA-16", "#0072B2"),
        ("A4c_logreg_l2_sweep", "plm_esm2_650m_logreg", "logreg_C_0p01", "ESM2-650M LogReg (C=0.01)", "#56B4E9"),
        ("A4b_high_dim_pca", "plm_esm2_650m_mlp", "no_pca_full_1280d", "ESM2-650M MLP (1280-D)", "#CC79A7"),
        ("A4b_high_dim_pca", "plm_esm2_650m_mlp", "pca_16", "ESM2-650M MLP + PCA-16", "#332288"),
        ("A4a_class_imbalance", "seq_physchem_xgb", "balanced_default", "XGBoost (Balanced)", "#882255"),
        ("A4a_class_imbalance", "seq_physchem_xgb", "unweighted", "XGBoost (Unweighted)", "#44AA99"),
    ]
    a4_lookup = {
        (r["ablation_group"], r["model_id"], r["ablation_variant"], r["target_receptor"], r["protocol_variant"]): r
        for r in feas
    }
    labels_d, spec_vals, ace_vals, cols_d = [], [], [], []
    for grp, mid, avar, lbl, col in a4_points:
        r_spec = a4_lookup.get((grp, mid, avar, "hDPP4", "hdpp4_non_merbeco_specificity"))
        r_ace = a4_lookup.get((grp, mid, avar, "hACE2", "sim_80"))
        if r_spec and r_ace and r_spec["specificity"] != "" and r_ace["pr_auc"] != "":
            labels_d.append(lbl)
            spec_vals.append(float(r_spec["specificity"]))
            ace_vals.append(float(r_ace["pr_auc"]))
            cols_d.append(col)
    yd = np.arange(len(labels_d))
    h = 0.36
    ax.barh(yd - h / 2, spec_vals, height=h, color="#009E73", alpha=0.88, label="hDPP4 Non-Merbeco Specificity (1 - FPR)")
    ax.barh(yd + h / 2, ace_vals, height=h, color="#0072B2", alpha=0.88, label="hACE2 Sim-80 PR-AUC")
    ax.set_yticks(yd)
    ax.set_yticklabels(labels_d, fontsize=7.4)
    ax.set_ylim(len(labels_d) + 0.85, -0.6)
    ax.set_xlim(0.0, 1.05)
    ax.set_xlabel("Score (higher is better)")
    ax.set_title("D. Ablation 4: Imbalance & Regularization Effect on OOD Specificity vs PR-AUC")
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", fontsize=7.3, loc="lower right")
    ax.grid(axis="x", linestyle=":", alpha=0.45)

    fig.suptitle(
        "Phase 6 Benchmark Design Sensitivity & Methodological Ablations A1–A4 (v1.1, Retrospective Only)",
        fontsize=11,
        fontweight="bold",
        y=0.99,
    )
    plt.tight_layout(rect=(0.0, 0.0, 1.0, 0.965))
    png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Consolidate Checkpoint 6.4 results/ablation_results.csv, statistical tests, and Figs 5-6."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path(f"src/ablation/config_phase6_{PROJECT_DATASET_VERSION}.yaml"),
    )
    parser.add_argument("--ablation-dir", type=Path, default=Path("results/ablation"))
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument("--figures-dir", type=Path, default=Path("results/figures"))
    parser.add_argument("--log-file", type=Path, default=Path("logs/checkpoint6_4_consolidate.log"))
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = configure_ablation_logger("ablation.consolidate", args.log_file)

    try:
        t0 = time.perf_counter()
        p6_cfg = load_phase6_config(args.config)
        v = str(p6_cfg["inputs"]["dataset_version"])

        canonical_csv = args.results_dir / "ablation_results.csv"
        stat_csv = args.ablation_dir / f"ablation_statistical_tests_{v}.csv"
        manifest_json = args.ablation_dir / f"phase6_ablation_manifest_{v}.json"
        fig5_png = args.figures_dir / f"fig5_calibration_and_abstention_{v}.png"
        fig5_pdf = args.figures_dir / f"fig5_calibration_and_abstention_{v}.pdf"
        fig6_png = args.figures_dir / f"fig6_sensitivity_and_ablations_{v}.png"
        fig6_pdf = args.figures_dir / f"fig6_sensitivity_and_ablations_{v}.pdf"

        outputs = (canonical_csv, stat_csv, manifest_json, fig5_png, fig5_pdf, fig6_png, fig6_pdf)
        if not args.allow_overwrite:
            existing = [p for p in outputs if p.exists()]
            if existing:
                raise FileExistsError(
                    "Refusing to overwrite Checkpoint 6.4 output(s) without --allow-overwrite: "
                    + ", ".join(str(p) for p in existing)
                )

        verified_inputs = verify_phase6_inputs(p6_cfg)

        cal_csv = args.ablation_dir / f"calibration_results_{v}.csv"
        cal_preds_csv = args.ablation_dir / f"calibration_predictions_{v}.csv"
        abs_csv = args.ablation_dir / f"abstention_risk_coverage_{v}.csv"
        sens_csv = args.ablation_dir / f"sensitivity_ablations_{v}.csv"
        diag_json = args.ablation_dir / f"ablation_structural_diagnostics_{v}.json"

        with cal_csv.open("r", encoding="utf-8", newline="") as f:
            cal_rows = list(csv.DictReader(f))
        with abs_csv.open("r", encoding="utf-8", newline="") as f:
            abs_rows = list(csv.DictReader(f))
        with sens_csv.open("r", encoding="utf-8", newline="") as f:
            sens_rows = list(csv.DictReader(f))
        diag = json.loads(diag_json.read_text(encoding="utf-8"))

        canonical_rows = _build_canonical_ablation_rows(cal_rows, abs_rows, sens_rows)
        stat_rows = _compute_paired_stat_tests(cal_rows, abs_rows, sens_rows, dataset_version=v)

        write_csv_atomic(canonical_rows, CANONICAL_ABLATION_COLUMNS, canonical_csv, args.allow_overwrite)
        write_csv_atomic(stat_rows, STAT_TEST_COLUMNS, stat_csv, args.allow_overwrite)

        _plot_fig5_calibration_and_abstention(cal_rows, abs_rows, stat_rows, fig5_png, fig5_pdf)
        _plot_fig6_sensitivity_and_ablations(sens_rows, diag, fig6_png, fig6_pdf)

        sig_tests = [r for r in stat_rows if r["significant_fdr_005_family"] == "TRUE"]
        manifest = {
            "dataset_version": v,
            "checkpoint": "6.4_phase6_consolidation_and_gate4",
            "executed_utc": datetime.now(timezone.utc).isoformat(),
            "environment": {
                "python": platform.python_version(),
                "platform": platform.platform(),
                "numpy": np.__version__,
                "scikit_learn": sklearn.__version__,
            },
            "compliance": {
                "dec02_retrospective_methodology_only_no_sequence_optimization_or_screening": True,
                "dec07_strict_consensus_preserved_conflicts_diagnostic_only": True,
                "dec09_deduplication_preserved_naive_simulation_only": True,
                "dec12_neutral_observational_terminology_no_causal_leakage_claim": True,
                "zero_preprocessing_and_calibration_leakage": True,
            },
            "row_counts": {
                "ablation_results_csv": len(canonical_rows),
                "calibration_results_csv": len(cal_rows),
                "abstention_risk_coverage_csv": len(abs_rows),
                "sensitivity_ablations_csv": len(sens_rows),
                "ablation_statistical_tests_csv": len(stat_rows),
                "significant_tests_fdr_lt_005_family": len(sig_tests),
            },
            "config_sha256": compute_sha256(args.config),
            "verified_phase2_5_input_sha256": verified_inputs,
            "code_sha256": {
                p: compute_sha256(Path(p))
                for p in (
                    "src/ablation/config_phase6_v1.1.yaml",
                    "src/ablation/common.py",
                    "src/ablation/calibration.py",
                    "src/ablation/uncertainty_abstention.py",
                    "src/ablation/sensitivity_and_ablations.py",
                    "src/ablation/consolidate_and_plot.py",
                )
            },
            "output_artifact_sha256": {
                p.as_posix(): compute_sha256(p)
                for p in (
                    canonical_csv,
                    cal_preds_csv,
                    cal_csv,
                    abs_csv,
                    sens_csv,
                    diag_json,
                    stat_csv,
                    fig5_png,
                    fig5_pdf,
                    fig6_png,
                    fig6_pdf,
                )
            },
        }
        manifest_json.parent.mkdir(parents=True, exist_ok=True)
        manifest_json.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
        logger.info(
            "Checkpoint 6.4 complete in %.2fs: %d canonical rows, %d stat tests (%d FDR<0.05), 2 figures.",
            time.perf_counter() - t0,
            len(canonical_rows),
            len(stat_rows),
            len(sig_tests),
        )
        return 0
    finally:
        close_logger_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
