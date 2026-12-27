"""Checkpoint 6.3: Benchmark sensitivity analyses and methodological ablations (A1-A4).

Strictly adheres to DEC-02 (purely retrospective evaluation on published wet-lab labels),
DEC-07 (consensus_strict preserved as primary; CONFLICT/NA ablations explicitly tagged
as diagnostic), DEC-09 (deduplication preserved; non-deduplicated split simulated solely
to quantify leakage), and zero train-test preprocessing leakage.

Implements four pre-registered ablations (src/ablation/config_phase6_v1.1.yaml):
  A1 (identity_and_linkage):     Single-linkage sweep (90/80/70/60/50%) + complete-linkage
                                 comparison (80/70%) diagnosing hACE2 Sim-70 clade reversal.
  A2 (qc_and_label_policy):      DEC-07 sensitivity across consensus_strict, multi-measurement
                                 (n>=2), untreated_diagnostic (trypsin-resolved), and train-only
                                 hDPP4 NA->0 negative-imputation violation audit (evaluated
                                 strictly on verified wet-lab hDPP4 test records per DEC-02).
  A3 (duplicate_handling):       DEC-09 deduplicated unique_rbd_sequence_id random 5-fold vs
                                 naive non-deduplicated raw-record random 5-fold (159 records).
  A4 (imbalance_and_reg):        Class-imbalance strategies (balanced / unweighted / in-fold
                                 oversampling) and high-dim 1280-D pLM regularization
                                 (in-fold PCA k=16/32/var95 + L2 C sweep).

Outputs:
  - results/ablation/sensitivity_ablations_v1.1.csv
  - results/ablation/ablation_structural_diagnostics_v1.1.json
  - logs/checkpoint6_3_sensitivity_ablations.log
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
from pathlib import Path
import statistics
import time
from typing import Any, Callable, Mapping, Sequence

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
import xgboost as xgb

from src.benchmark.evaluator import (
    FoldSpec,
    SafeRBFSVMClassifier,
    evaluate_model_across_folds,
    load_benchmark_config,
    load_locked_benchmark_and_folds,
    make_tabular_pipeline,
    write_csv_atomic,
)
from src.benchmark.features import (
    build_kmer_tfidf_logreg_pipeline,
    load_pairwise_identity_lookup,
)
from src.benchmark.metrics import compute_binary_metrics, format_metric
from src.curation.schemas import PROJECT_DATASET_VERSION
from .calibration import _vectorized_calibration_bootstrap_ci
from .common import (
    build_all_22_model_registry,
    close_logger_handlers,
    compute_ece,
    compute_nll,
    compute_train_nn_homology_distance,
    configure_ablation_logger,
    load_phase6_config,
    verify_phase6_inputs,
)

SENSITIVITY_ABLATION_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "ablation_group",
    "ablation_variant",
    "reference_variant",
    "scientific_status",
    "target_receptor",
    "protocol",
    "protocol_variant",
    "model_id",
    "model_family",
    "feasible",
    "infeasibility_or_note",
    "n_eval_samples",
    "n_pos",
    "n_neg",
    "n_folds",
    "max_train_test_identity",
    "mean_train_nn_identity",
    "frac_test_exact_dup_in_train",
    "pr_auc",
    "roc_auc",
    "mcc",
    "mcc_ci_low",
    "mcc_ci_high",
    "macro_f1",
    "balanced_accuracy",
    "brier_score",
    "brier_ci_low",
    "brier_ci_high",
    "ece",
    "ece_ci_low",
    "ece_ci_high",
    "nll",
    "specificity",
    "fpr",
    "sensitivity",
    "precision",
)


def _lookup_id(lookup: Mapping[tuple[str, str], float], ua: str, ub: str) -> float:
    if ua == ub:
        return 1.0
    key = (ua, ub) if ua < ub else (ub, ua)
    return float(lookup[key])


def _compute_folds_leakage_stats(
    folds: Sequence[FoldSpec],
    pairwise_lookup: Mapping[tuple[str, str], float],
) -> tuple[float, float, float]:
    """Return (max_train_test_identity, mean_train_nn_identity, frac_exact_dup_in_train)."""
    max_id = 0.0
    nn_ids: list[float] = []
    exact_hits = 0
    total_test = 0
    for f in folds:
        tr_set = set(f.train_uids)
        dists = compute_train_nn_homology_distance(f.train_uids, f.test_uids, pairwise_lookup)
        for uid, d in zip(f.test_uids, dists):
            sim = 1.0 - float(d)
            nn_ids.append(sim)
            if sim > max_id:
                max_id = sim
            if uid in tr_set or sim >= 1.0 - 1e-9:
                exact_hits += 1
            total_test += 1
    mean_nn = statistics.mean(nn_ids) if nn_ids else 0.0
    frac_dup = (exact_hits / float(total_test)) if total_test > 0 else 0.0
    return max_id, mean_nn, frac_dup


def _summarize_model_on_folds(
    *,
    dataset_version: str,
    ablation_group: str,
    ablation_variant: str,
    reference_variant: str,
    scientific_status: str,
    target_receptor: str,
    protocol: str,
    protocol_variant: str,
    spec: Mapping[str, Any],
    folds: Sequence[FoldSpec],
    pairwise_lookup: Mapping[tuple[str, str], float],
    model_factory_override: Callable[[int, Sequence[int]], Any] | None = None,
    feature_getter_override: Callable[[Sequence[str]], Any] | None = None,
    ece_bins: int = 5,
    nll_eps: float = 1e-7,
    n_bootstrap: int = 2000,
    bootstrap_seed: int = 20261226,
    note: str = "",
    leakage_stats: tuple[float, float, float] | None = None,
) -> dict[str, str]:
    """Run one model across a fold list and return one canonical pooled OOF summary row."""
    fg = feature_getter_override or spec["feature_getter"]
    mf = model_factory_override or spec["model_factory"]

    preds, _ = evaluate_model_across_folds(
        model_id=spec["model_id"],
        model_family=spec["model_family"],
        feature_set=spec["feature_set"],
        folds=folds,
        feature_getter=fg,
        model_factory=mf,
        model_seeds=spec["seeds"],
        decision_threshold=0.5,
    )

    # Pool OOF predictions per unique evaluation unit (unique_rbd_sequence_id)
    per_uid: dict[str, list[float]] = collections.defaultdict(list)
    lbl_by_uid: dict[str, int] = {}
    for r in preds:
        u = r["unique_rbd_sequence_id"]
        per_uid[u].append(float(r["y_prob"]))
        lbl_by_uid[u] = int(r["y_true"])

    uids_sorted = sorted(per_uid.keys())
    y_true = np.asarray([lbl_by_uid[u] for u in uids_sorted], dtype=np.int64)
    y_prob = np.asarray([statistics.mean(per_uid[u]) for u in uids_sorted], dtype=np.float64)
    y_pred = (y_prob >= 0.5).astype(np.int64)

    m = compute_binary_metrics(y_true, y_prob, threshold=0.5)
    ece = compute_ece(y_true, y_prob, n_bins=ece_bins)
    nll = compute_nll(y_true, y_prob, eps=nll_eps)
    ci = _vectorized_calibration_bootstrap_ci(
        y_true,
        y_prob,
        y_pred,
        ece_bins=ece_bins,
        nll_eps=nll_eps,
        n_resamples=n_bootstrap,
        seed=bootstrap_seed,
    )
    if leakage_stats is None:
        max_id, mean_nn, frac_dup = _compute_folds_leakage_stats(folds, pairwise_lookup)
    else:
        max_id, mean_nn, frac_dup = leakage_stats

    return {
        "dataset_version": dataset_version,
        "ablation_group": ablation_group,
        "ablation_variant": ablation_variant,
        "reference_variant": reference_variant,
        "scientific_status": scientific_status,
        "target_receptor": target_receptor,
        "protocol": protocol,
        "protocol_variant": protocol_variant,
        "model_id": spec["model_id"],
        "model_family": spec["model_family"],
        "feasible": "TRUE",
        "infeasibility_or_note": note,
        "n_eval_samples": str(m["n_samples"]),
        "n_pos": str(m["n_pos"]),
        "n_neg": str(m["n_neg"]),
        "n_folds": str(len(folds)),
        "max_train_test_identity": format_metric(max_id),
        "mean_train_nn_identity": format_metric(mean_nn),
        "frac_test_exact_dup_in_train": format_metric(frac_dup),
        "pr_auc": format_metric(m["pr_auc"]),
        "roc_auc": format_metric(m["roc_auc"]),
        "mcc": format_metric(m["mcc"]),
        "mcc_ci_low": format_metric(ci["mcc"][0]),
        "mcc_ci_high": format_metric(ci["mcc"][1]),
        "macro_f1": format_metric(m["macro_f1"]),
        "balanced_accuracy": format_metric(m["balanced_accuracy"]),
        "brier_score": format_metric(m["brier_score"]),
        "brier_ci_low": format_metric(ci["brier_score"][0]),
        "brier_ci_high": format_metric(ci["brier_score"][1]),
        "ece": format_metric(ece),
        "ece_ci_low": format_metric(ci["ece"][0]),
        "ece_ci_high": format_metric(ci["ece"][1]),
        "nll": format_metric(nll),
        "specificity": format_metric(m["specificity"]),
        "fpr": format_metric(m["fpr"]),
        "sensitivity": format_metric(m["sensitivity"]),
        "precision": format_metric(m["precision"]),
    }


def _make_infeasible_row(
    *,
    dataset_version: str,
    ablation_group: str,
    ablation_variant: str,
    reference_variant: str,
    scientific_status: str,
    target_receptor: str,
    protocol: str,
    protocol_variant: str,
    model_id: str,
    model_family: str,
    reason: str,
    n_eval: int = 0,
    n_pos: int = 0,
    n_neg: int = 0,
) -> dict[str, str]:
    row = {col: "" for col in SENSITIVITY_ABLATION_COLUMNS}
    row.update(
        {
            "dataset_version": dataset_version,
            "ablation_group": ablation_group,
            "ablation_variant": ablation_variant,
            "reference_variant": reference_variant,
            "scientific_status": scientific_status,
            "target_receptor": target_receptor,
            "protocol": protocol,
            "protocol_variant": protocol_variant,
            "model_id": model_id,
            "model_family": model_family,
            "feasible": "FALSE",
            "infeasibility_or_note": reason,
            "n_eval_samples": str(n_eval),
            "n_pos": str(n_pos),
            "n_neg": str(n_neg),
            "n_folds": "0",
        }
    )
    return row


def _build_complete_linkage_clusters(
    uids: Sequence[str],
    pairwise_lookup: Mapping[tuple[str, str], float],
    threshold: float,
) -> dict[str, str]:
    """Deterministic complete-linkage hierarchical clustering at identity >= threshold."""
    sorted_uids = sorted(uids)
    n = len(sorted_uids)
    dist_mat = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            d = max(0.0, 1.0 - _lookup_id(pairwise_lookup, sorted_uids[i], sorted_uids[j]))
            dist_mat[i, j] = d
            dist_mat[j, i] = d
    condensed = squareform(dist_mat, checks=False)
    Z = linkage(condensed, method="complete")
    # Cut at distance = 1 - threshold (pairs within same cluster have identity >= threshold)
    labels = fcluster(Z, t=max(0.0, 1.0 - float(threshold)) + 1e-12, criterion="distance")
    return {u: f"comp_{int(round(threshold * 100))}_{int(lbl):02d}" for u, lbl in zip(sorted_uids, labels)}


def _build_group_folds(
    uids: Sequence[str],
    labels: Sequence[int],
    groups: Sequence[str],
    *,
    dataset_version: str,
    protocol: str,
    variant: str,
    target_receptor: str,
    preferred_splits: int,
) -> tuple[list[FoldSpec], int]:
    """Build valid StratifiedGroupKFold splits (all folds non-degenerate in train)."""
    y_arr = np.asarray(labels, dtype=np.int64)
    g_arr = np.asarray(groups, dtype=object)
    pos_groups = {g for g, y in zip(groups, labels) if y == 1}
    neg_groups = {g for g, y in zip(groups, labels) if y == 0}
    max_k = min(int(preferred_splits), len(pos_groups), len(neg_groups))
    if max_k < 2:
        return [], 0

    for k in range(max_k, 1, -1):
        sgkf = StratifiedGroupKFold(n_splits=k)
        cand: list[FoldSpec] = []
        valid = True
        for f_idx, (tr_i, te_i) in enumerate(sgkf.split(np.zeros(len(uids)), y_arr, g_arr)):
            tr_y = tuple(int(y_arr[i]) for i in tr_i)
            te_y = tuple(int(y_arr[i]) for i in te_i)
            if sum(tr_y) == 0 or sum(tr_y) == len(tr_y) or len(te_y) == 0:
                valid = False
                break
            te_pos = sum(te_y)
            te_neg = len(te_y) - te_pos
            if te_pos == 0:
                emode = "negative_only_specificity"
            elif te_pos == 1:
                emode = "high_variance_single_positive"
            elif te_neg == 1:
                emode = "high_variance_single_negative"
            else:
                emode = "standard_binary"
            cand.append(
                FoldSpec(
                    dataset_version=dataset_version,
                    protocol=protocol,
                    variant=variant,
                    target_receptor=target_receptor,
                    repeat_seed=0,
                    fold_id=f"fold_{f_idx}",
                    evaluation_mode=emode,
                    train_uids=tuple(uids[i] for i in tr_i),
                    train_y=tr_y,
                    test_uids=tuple(uids[i] for i in te_i),
                    test_y=te_y,
                )
            )
        if valid:
            return cand, k
    return [], 0


def _detect_clade_label_reversal(
    folds: Sequence[FoldSpec],
    bench_by_uid: Mapping[str, Mapping[str, str]],
) -> dict[str, Any]:
    """Detect whether any fold holds out >=80% of a clade's positives while leaving >=5 clade negatives in train."""
    reversals: list[dict[str, Any]] = []
    for f in folds:
        te_pos_by_clade: dict[str, int] = collections.Counter()
        tr_pos_by_clade: dict[str, int] = collections.Counter()
        tr_neg_by_clade: dict[str, int] = collections.Counter()
        for u, y in zip(f.test_uids, f.test_y):
            if y == 1:
                te_pos_by_clade[bench_by_uid[u]["reference_anchor_id"]] += 1
        for u, y in zip(f.train_uids, f.train_y):
            anc = bench_by_uid[u]["reference_anchor_id"]
            if y == 1:
                tr_pos_by_clade[anc] += 1
            else:
                tr_neg_by_clade[anc] += 1
        for anc, te_p in te_pos_by_clade.items():
            tot_p = te_p + tr_pos_by_clade[anc]
            if tot_p >= 5 and (te_p / float(tot_p)) >= 0.80 and tr_neg_by_clade[anc] >= 5:
                reversals.append(
                    {
                        "fold_id": f.fold_id,
                        "clade_anchor": anc,
                        "test_clade_pos": te_p,
                        "train_clade_pos": tr_pos_by_clade[anc],
                        "train_clade_neg": tr_neg_by_clade[anc],
                    }
                )
    return {"has_reversal": bool(reversals), "events": reversals}


def run_ablation_1_identity_and_linkage(
    *,
    dataset_version: str,
    bench_by_uid: Mapping[str, Mapping[str, str]],
    cluster_rows: Sequence[Mapping[str, str]],
    pairwise_lookup: Mapping[tuple[str, str], float],
    rep_specs: Sequence[Mapping[str, Any]],
    a1_cfg: Mapping[str, Any],
    eval_cfg: Mapping[str, Any],
    logger: Any,
) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Ablation 1: Single-linkage threshold sweep + Complete-linkage comparison."""
    clusters_by_uid = {r["unique_rbd_sequence_id"]: r for r in cluster_rows}
    rows: list[dict[str, str]] = []
    diagnostics: dict[str, Any] = {}

    ece_bins = int(eval_cfg["ece_n_bins"])
    nll_eps = float(eval_cfg["nll_eps"])
    n_boot = int(eval_cfg["bootstrap"]["n_resamples"])
    b_seed = int(eval_cfg["bootstrap"]["seed"])

    # Preferred splits matching Phase 3 exactly for 80/70/50
    preferred_map = {
        ("hACE2", "single_linkage", 0.90): 5,
        ("hACE2", "single_linkage", 0.80): 5,
        ("hACE2", "single_linkage", 0.70): 4,
        ("hACE2", "single_linkage", 0.60): 3,
        ("hACE2", "single_linkage", 0.50): 3,
        ("hDPP4", "single_linkage", 0.90): 4,
        ("hDPP4", "single_linkage", 0.80): 4,
        ("hDPP4", "single_linkage", 0.70): 2,
        ("hACE2", "complete_linkage", 0.80): 5,
        ("hACE2", "complete_linkage", 0.70): 4,
        ("hDPP4", "complete_linkage", 0.80): 4,
        ("hDPP4", "complete_linkage", 0.70): 2,
    }

    for target in ("hACE2", "hDPP4"):
        lcol = f"binds_{target}"
        valid_uids = sorted(
            uid for uid, r in bench_by_uid.items() if r[lcol] in ("0", "1")
        )
        valid_y = [int(bench_by_uid[u][lcol]) for u in valid_uids]
        n_pos = sum(valid_y)
        n_neg = len(valid_y) - n_pos

        sl_thresholds = (
            a1_cfg["hACE2_single_linkage_thresholds"]
            if target == "hACE2"
            else a1_cfg["hDPP4_single_linkage_thresholds"] + a1_cfg["hDPP4_infeasible_thresholds"]
        )
        cl_thresholds = a1_cfg["complete_linkage_thresholds"]

        configs_to_run: list[tuple[str, float]] = [
            ("single_linkage", float(t)) for t in sl_thresholds
        ] + [("complete_linkage", float(t)) for t in cl_thresholds]

        for link_method, thr in configs_to_run:
            pct = int(round(thr * 100))
            ab_var = f"{link_method}_{pct}"
            p_var = f"sim_{pct}_{link_method}"
            ref_var = "single_linkage_80"

            if link_method == "single_linkage":
                col = f"cluster_{pct}"
                groups = [clusters_by_uid[u][col] for u in valid_uids]
            else:
                cmap = _build_complete_linkage_clusters(valid_uids, pairwise_lookup, thr)
                groups = [cmap[u] for u in valid_uids]

            n_clusters = len(set(groups))
            n_pos_clusters = len({g for g, y in zip(groups, valid_y) if y == 1})
            largest_c = max(collections.Counter(groups).values())

            pref_k = preferred_map.get((target, link_method, thr), 4)
            folds, actual_k = _build_group_folds(
                valid_uids,
                valid_y,
                groups,
                dataset_version=dataset_version,
                protocol="sequence_similarity_ablation",
                variant=p_var,
                target_receptor=target,
                preferred_splits=pref_k,
            )

            diag_key = f"{target}_{ab_var}"
            if not folds:
                reason = (
                    f"Infeasible: only {n_pos_clusters} positive-bearing cluster(s) "
                    f"across {n_clusters} total clusters (largest={largest_c}) at {pct}% {link_method}."
                )
                diagnostics[diag_key] = {
                    "feasible": False,
                    "n_clusters": n_clusters,
                    "n_pos_clusters": n_pos_clusters,
                    "largest_cluster_size": largest_c,
                    "reason": reason,
                }
                for spec in rep_specs:
                    rows.append(
                        _make_infeasible_row(
                            dataset_version=dataset_version,
                            ablation_group="A1_identity_and_linkage",
                            ablation_variant=ab_var,
                            reference_variant=ref_var,
                            scientific_status="sensitivity_infeasible_logged",
                            target_receptor=target,
                            protocol="sequence_similarity",
                            protocol_variant=p_var,
                            model_id=spec["model_id"],
                            model_family=spec["model_family"],
                            reason=reason,
                            n_eval=len(valid_uids),
                            n_pos=n_pos,
                            n_neg=n_neg,
                        )
                    )
                logger.info("A1 %-30s | INFEASIBLE (%s)", diag_key, reason)
                continue

            lstats = _compute_folds_leakage_stats(folds, pairwise_lookup)
            # Count test samples violating identity >= thr
            n_viol = 0
            n_tot = 0
            for f in folds:
                dists = compute_train_nn_homology_distance(f.train_uids, f.test_uids, pairwise_lookup)
                for d in dists:
                    if (1.0 - float(d)) >= thr - 1e-9:
                        n_viol += 1
                    n_tot += 1
            frac_viol = n_viol / float(max(n_tot, 1))
            rev_info = _detect_clade_label_reversal(folds, bench_by_uid)

            diagnostics[diag_key] = {
                "feasible": True,
                "n_splits": actual_k,
                "n_clusters": n_clusters,
                "n_pos_clusters": n_pos_clusters,
                "largest_cluster_size": largest_c,
                "max_train_test_identity": round(lstats[0], 6),
                "mean_train_nn_identity": round(lstats[1], 6),
                "frac_test_nn_ge_threshold": round(frac_viol, 6),
                "clade_label_reversal": rev_info,
            }
            note = (
                f"k={actual_k}; clusters={n_clusters} (pos={n_pos_clusters}, max={largest_c}); "
                f"viol_ge_T={frac_viol:.3f}; clade_reversal={rev_info['has_reversal']}"
            )
            for spec in rep_specs:
                rows.append(
                    _summarize_model_on_folds(
                        dataset_version=dataset_version,
                        ablation_group="A1_identity_and_linkage",
                        ablation_variant=ab_var,
                        reference_variant=ref_var,
                        scientific_status="sensitivity_analysis",
                        target_receptor=target,
                        protocol="sequence_similarity",
                        protocol_variant=p_var,
                        spec=spec,
                        folds=folds,
                        pairwise_lookup=pairwise_lookup,
                        ece_bins=ece_bins,
                        nll_eps=nll_eps,
                        n_bootstrap=n_boot,
                        bootstrap_seed=b_seed,
                        note=note,
                        leakage_stats=lstats,
                    )
                )
            logger.info(
                "A1 %-30s | k=%d | max_id=%.4f | viol>=T=%.3f | reversal=%s",
                diag_key,
                actual_k,
                lstats[0],
                frac_viol,
                rev_info["has_reversal"],
            )

    return rows, diagnostics


def _build_regime_folds_for_a2(
    *,
    dataset_version: str,
    target: str,
    uids: Sequence[str],
    labels: Sequence[int],
    bench_by_uid: Mapping[str, Mapping[str, str]],
    clusters_by_uid: Mapping[str, Mapping[str, str]],
    extra_train_na_uids: Sequence[str] = (),
) -> dict[str, list[FoldSpec]]:
    """Build random_5fold, sim_80, and clade_held_out folds for an A2 label/QC regime.

    If `extra_train_na_uids` is non-empty (hDPP4 NA->0 violation audit), those UIDs are
    injected strictly into `train_uids` with label 0 while `test_uids` stays restricted
    exclusively to verified wet-lab ground-truth records (strict DEC-02 compliance).
    """
    y_arr = np.asarray(labels, dtype=np.int64)
    out: dict[str, list[FoldSpec]] = {}

    def _inject_na(tr_u: tuple[str, ...], tr_y: tuple[int, ...]) -> tuple[tuple[str, ...], tuple[int, ...]]:
        if not extra_train_na_uids:
            return tr_u, tr_y
        return tr_u + tuple(extra_train_na_uids), tr_y + tuple(0 for _ in extra_train_na_uids)

    # 1. Random 5-fold (5 seeds [42..46])
    rand_folds: list[FoldSpec] = []
    for rseed in (42, 43, 44, 45, 46):
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=rseed)
        for f_idx, (tr_i, te_i) in enumerate(skf.split(np.zeros(len(uids)), y_arr)):
            tr_u, tr_y = _inject_na(
                tuple(uids[i] for i in tr_i),
                tuple(int(y_arr[i]) for i in tr_i),
            )
            te_u = tuple(uids[i] for i in te_i)
            te_y = tuple(int(y_arr[i]) for i in te_i)
            rand_folds.append(
                FoldSpec(
                    dataset_version=dataset_version,
                    protocol="random_stratified",
                    variant="random_5fold",
                    target_receptor=target,
                    repeat_seed=rseed,
                    fold_id=f"seed{rseed}_fold{f_idx}",
                    evaluation_mode="standard_binary",
                    train_uids=tr_u,
                    train_y=tr_y,
                    test_uids=te_u,
                    test_y=te_y,
                )
            )
    out["random_5fold"] = rand_folds

    # 2. Sequence-similarity 80%
    groups80 = [clusters_by_uid[u]["cluster_80"] for u in uids]
    pref_k = 5 if target == "hACE2" else 4
    sim_folds_raw, _ = _build_group_folds(
        uids,
        labels,
        groups80,
        dataset_version=dataset_version,
        protocol="sequence_similarity",
        variant="sim_80",
        target_receptor=target,
        preferred_splits=pref_k,
    )
    sim_folds: list[FoldSpec] = []
    for f in sim_folds_raw:
        tr_u, tr_y = _inject_na(f.train_uids, f.train_y)
        sim_folds.append(
            FoldSpec(
                dataset_version=f.dataset_version,
                protocol=f.protocol,
                variant=f.variant,
                target_receptor=f.target_receptor,
                repeat_seed=f.repeat_seed,
                fold_id=f.fold_id,
                evaluation_mode=f.evaluation_mode,
                train_uids=tr_u,
                train_y=tr_y,
                test_uids=f.test_uids,
                test_y=f.test_y,
            )
        )
    out["sim_80"] = sim_folds

    # 3. Clade held-out (anchor LOCO for hACE2; Merbeco subclade for hDPP4)
    clade_folds: list[FoldSpec] = []
    if target == "hACE2":
        anchors = sorted({bench_by_uid[u]["reference_anchor_id"] for u in uids})
        for anc in anchors:
            te_idx = [i for i, u in enumerate(uids) if bench_by_uid[u]["reference_anchor_id"] == anc]
            tr_idx = [i for i, u in enumerate(uids) if bench_by_uid[u]["reference_anchor_id"] != anc]
            tr_y_raw = tuple(int(y_arr[i]) for i in tr_idx)
            if sum(tr_y_raw) == 0 or sum(tr_y_raw) == len(tr_y_raw) or not te_idx:
                continue
            tr_u, tr_y = _inject_na(tuple(uids[i] for i in tr_idx), tr_y_raw)
            clade_folds.append(
                FoldSpec(
                    dataset_version=dataset_version,
                    protocol="clade_held_out",
                    variant="clade_anchor_loco",
                    target_receptor=target,
                    repeat_seed=0,
                    fold_id=f"clade_{anc}",
                    evaluation_mode="standard_binary",
                    train_uids=tr_u,
                    train_y=tr_y,
                    test_uids=tuple(uids[i] for i in te_idx),
                    test_y=tuple(int(y_arr[i]) for i in te_idx),
                )
            )
    else:
        mers_subclades = {
            "Merbecovirus",
            "Merbecovirus (Clade 2)",
            "Merbecovirus (HKU5)",
            "Merbecovirus (HKU5 lineage 1)",
            "Merbecovirus (HKU5 lineage 2)",
            "Merbecovirus (HKU25 clade)",
            "Merbecovirus (NeoCoV)",
        }
        hku4_subclades = {
            "Merbecovirus (Clade 1)",
            "Merbecovirus (HKU4)",
            "Merbecovirus (Clade 4)",
            "Merbecovirus (ErinCoV/HKU31)",
            "Merbecovirus (MOW15-22 clade)",
        }
        for fid, sub_set in (
            ("hdpp4_merbeco_MERS_lineage", mers_subclades),
            ("hdpp4_merbeco_HKU4_lineage", hku4_subclades),
        ):
            te_idx = [i for i, u in enumerate(uids) if bench_by_uid[u]["subgenus_or_clade"] in sub_set]
            tr_idx = [i for i, u in enumerate(uids) if bench_by_uid[u]["subgenus_or_clade"] not in sub_set]
            tr_y_raw = tuple(int(y_arr[i]) for i in tr_idx)
            if sum(tr_y_raw) == 0 or sum(tr_y_raw) == len(tr_y_raw) or not te_idx:
                continue
            tr_u, tr_y = _inject_na(tuple(uids[i] for i in tr_idx), tr_y_raw)
            clade_folds.append(
                FoldSpec(
                    dataset_version=dataset_version,
                    protocol="clade_held_out",
                    variant="hdpp4_merbeco_subclade",
                    target_receptor=target,
                    repeat_seed=0,
                    fold_id=fid,
                    evaluation_mode="standard_binary",
                    train_uids=tr_u,
                    train_y=tr_y,
                    test_uids=tuple(uids[i] for i in te_idx),
                    test_y=tuple(int(y_arr[i]) for i in te_idx),
                )
            )
    out["clade_held_out"] = clade_folds
    return out


def run_ablation_2_qc_and_label_policy(
    *,
    dataset_version: str,
    bench_by_uid: Mapping[str, Mapping[str, str]],
    reconciled_by_uid: Mapping[str, Mapping[str, str]],
    clusters_by_uid: Mapping[str, Mapping[str, str]],
    pairwise_lookup: Mapping[tuple[str, str], float],
    rep_specs: Sequence[Mapping[str, Any]],
    eval_cfg: Mapping[str, Any],
    logger: Any,
) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Ablation 2: DEC-07 QC / label support, trypsin-conflict sensitivity & NA->0 violation audit."""
    rows: list[dict[str, str]] = []
    diagnostics: dict[str, Any] = {}
    ece_bins = int(eval_cfg["ece_n_bins"])
    nll_eps = float(eval_cfg["nll_eps"])
    n_boot = int(eval_cfg["bootstrap"]["n_resamples"])
    b_seed = int(eval_cfg["bootstrap"]["seed"])

    for target in ("hACE2", "hDPP4"):
        lcol = f"binds_{target}"
        ncol = f"binds_{target}_n_measurements"
        ucol = f"binds_{target}_untreated_diagnostic"

        # Regime 1: consensus_strict reference
        strict_uids = sorted(u for u, r in bench_by_uid.items() if r[lcol] in ("0", "1"))
        strict_y = [int(bench_by_uid[u][lcol]) for u in strict_uids]

        # Regime 2: multi_measurement_n_ge2 (QC label support)
        multi_uids = sorted(
            u for u in strict_uids if int(bench_by_uid[u][ncol] or "0") >= 2
        )
        multi_y = [int(bench_by_uid[u][lcol]) for u in multi_uids]

        # Regime 3: untreated_diagnostic (resolves trypsin_dependent_discrepancy per DEC-07 sensitivity)
        untreated_uids = sorted(
            u for u in bench_by_uid if reconciled_by_uid[u][ucol] in ("0", "1")
        )
        untreated_y = [int(reconciled_by_uid[u][ucol]) for u in untreated_uids]

        regimes: list[tuple[str, str, list[str], list[int], list[str], str]] = [
            (
                "consensus_strict_reference",
                "dec07_primary_reference",
                strict_uids,
                strict_y,
                [],
                f"n={len(strict_uids)} ({sum(strict_y)} pos / {len(strict_y)-sum(strict_y)} neg)",
            ),
            (
                "multi_measurement_n_ge2",
                "qc_label_support_sensitivity",
                multi_uids,
                multi_y,
                [],
                f"n={len(multi_uids)} ({sum(multi_y)} pos / {len(multi_y)-sum(multi_y)} neg); excludes single-measurement records",
            ),
            (
                "untreated_diagnostic_trypsin_resolved",
                "dec07_trypsin_conflict_sensitivity_diagnostic",
                untreated_uids,
                untreated_y,
                [],
                f"n={len(untreated_uids)} ({sum(untreated_y)} pos / {len(untreated_y)-sum(untreated_y)} neg); diagnostic trypsin resolution",
            ),
        ]

        # Regime 4 (hDPP4 only): NA -> 0 negative-imputation violation audit (train-only injection;
        # evaluated strictly on the 76 verified wet-lab hDPP4 test samples to respect DEC-02!)
        if target == "hDPP4":
            na_uids = sorted(u for u, r in bench_by_uid.items() if r[lcol] in ("", "NA", "UNKNOWN"))
            if len(na_uids) == 0:
                raise ValueError("Expected unmeasured hDPP4 NA records for DEC-07 violation audit; found 0.")
            regimes.append(
                (
                    "hdpp4_na_imputed_zero_violation_audit",
                    "dec07_violation_audit_train_only_eval_verified_76",
                    strict_uids,
                    strict_y,
                    na_uids,
                    f"Injects {len(na_uids)} unmeasured NA records as y=0 into train folds ONLY; evaluated strictly on verified 76 wet-lab test records (DEC-02).",
                )
            )

        for reg_name, sci_status, r_uids, r_y, extra_na, reg_note in regimes:
            fold_map = _build_regime_folds_for_a2(
                dataset_version=dataset_version,
                target=target,
                uids=r_uids,
                labels=r_y,
                bench_by_uid=bench_by_uid,
                clusters_by_uid=clusters_by_uid,
                extra_train_na_uids=extra_na,
            )
            diagnostics[f"{target}_{reg_name}"] = {
                "n_eval": len(r_uids),
                "n_pos": sum(r_y),
                "n_neg": len(r_y) - sum(r_y),
                "n_extra_train_na_injected": len(extra_na),
                "fold_counts": {k: len(v) for k, v in fold_map.items()},
                "note": reg_note,
            }
            for p_name, folds in fold_map.items():
                if not folds:
                    continue
                lstats = _compute_folds_leakage_stats(folds, pairwise_lookup)
                p_var = folds[0].variant
                proto = folds[0].protocol
                for spec in rep_specs:
                    rows.append(
                        _summarize_model_on_folds(
                            dataset_version=dataset_version,
                            ablation_group="A2_qc_and_label_policy",
                            ablation_variant=reg_name,
                            reference_variant="consensus_strict_reference",
                            scientific_status=sci_status,
                            target_receptor=target,
                            protocol=proto,
                            protocol_variant=p_var,
                            spec=spec,
                            folds=folds,
                            pairwise_lookup=pairwise_lookup,
                            ece_bins=ece_bins,
                            nll_eps=nll_eps,
                            n_bootstrap=n_boot,
                            bootstrap_seed=b_seed,
                            note=reg_note,
                            leakage_stats=lstats,
                        )
                    )
            logger.info("A2 %-45s | %s", f"{target}_{reg_name}", reg_note)

    return rows, diagnostics


def run_ablation_3_duplicate_handling(
    *,
    dataset_version: str,
    bench_by_uid: Mapping[str, Mapping[str, str]],
    dup_rows: Sequence[Mapping[str, str]],
    pairwise_lookup: Mapping[tuple[str, str], float],
    rep_specs: Sequence[Mapping[str, Any]],
    a3_cfg: Mapping[str, Any],
    eval_cfg: Mapping[str, Any],
    logger: Any,
) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Ablation 3: DEC-09 deduplicated random 5-fold vs naive non-deduplicated raw-record split."""
    rows: list[dict[str, str]] = []
    diagnostics: dict[str, Any] = {}
    seeds = [int(s) for s in a3_cfg["random_seeds"]]
    n_splits = int(a3_cfg["n_splits"])
    ece_bins = int(eval_cfg["ece_n_bins"])
    nll_eps = float(eval_cfg["nll_eps"])
    n_boot = int(eval_cfg["bootstrap"]["n_resamples"])
    b_seed = int(eval_cfg["bootstrap"]["seed"])

    acc_uids = set(bench_by_uid.keys())
    acc_dup_rows = [r for r in dup_rows if r["unique_rbd_sequence_id"] in acc_uids]

    for target in ("hACE2", "hDPP4"):
        lcol = f"binds_{target}"
        valid_uids = sorted(u for u, r in bench_by_uid.items() if r[lcol] in ("0", "1"))
        valid_set = set(valid_uids)
        valid_y = [int(bench_by_uid[u][lcol]) for u in valid_uids]

        # 1. DEC-09 deduplicated random 5-fold (exact Phase 3 protocol)
        dedup_folds: list[FoldSpec] = []
        y_arr = np.asarray(valid_y, dtype=np.int64)
        for rseed in seeds:
            skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=rseed)
            for f_idx, (tr_i, te_i) in enumerate(skf.split(np.zeros(len(valid_uids)), y_arr)):
                dedup_folds.append(
                    FoldSpec(
                        dataset_version=dataset_version,
                        protocol="random_stratified",
                        variant="random_5fold",
                        target_receptor=target,
                        repeat_seed=rseed,
                        fold_id=f"seed{rseed}_fold{f_idx}",
                        evaluation_mode="standard_binary",
                        train_uids=tuple(valid_uids[i] for i in tr_i),
                        train_y=tuple(int(y_arr[i]) for i in tr_i),
                        test_uids=tuple(valid_uids[i] for i in te_i),
                        test_y=tuple(int(y_arr[i]) for i in te_i),
                    )
                )
        dedup_lstats = _compute_folds_leakage_stats(dedup_folds, pairwise_lookup)

        # 2. Naive non-deduplicated split on raw record_ids (each record_id maps to its UID's features)
        raw_records = sorted(
            (r for r in acc_dup_rows if r["unique_rbd_sequence_id"] in valid_set),
            key=lambda r: r["record_id"],
        )
        rec_ids = [r["record_id"] for r in raw_records]
        rec_to_uid = {r["record_id"]: r["unique_rbd_sequence_id"] for r in raw_records}
        rec_y = np.asarray([int(bench_by_uid[rec_to_uid[rid]][lcol]) for rid in rec_ids], dtype=np.int64)

        naive_folds: list[FoldSpec] = []
        exact_leak_hits = 0
        total_raw_test = 0
        nn_ids_naive: list[float] = []
        max_id_naive = 0.0
        for rseed in seeds:
            skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=rseed)
            for f_idx, (tr_i, te_i) in enumerate(skf.split(np.zeros(len(rec_ids)), rec_y)):
                tr_rids = tuple(rec_ids[i] for i in tr_i)
                te_rids = tuple(rec_ids[i] for i in te_i)
                tr_uid_set = {rec_to_uid[rid] for rid in tr_rids}
                for rid in te_rids:
                    u = rec_to_uid[rid]
                    if u in tr_uid_set:
                        exact_leak_hits += 1
                        nn_ids_naive.append(1.0)
                        max_id_naive = 1.0
                    else:
                        best = max(_lookup_id(pairwise_lookup, u, tu) for tu in tr_uid_set)
                        nn_ids_naive.append(best)
                        if best > max_id_naive:
                            max_id_naive = best
                    total_raw_test += 1
                naive_folds.append(
                    FoldSpec(
                        dataset_version=dataset_version,
                        protocol="random_stratified",
                        variant="naive_non_deduplicated_random_5fold",
                        target_receptor=target,
                        repeat_seed=rseed,
                        fold_id=f"seed{rseed}_fold{f_idx}",
                        evaluation_mode="standard_binary",
                        train_uids=tr_rids,
                        train_y=tuple(int(rec_y[i]) for i in tr_i),
                        test_uids=te_rids,
                        test_y=tuple(int(rec_y[i]) for i in te_i),
                    )
                )
        naive_lstats = (
            max_id_naive,
            statistics.mean(nn_ids_naive) if nn_ids_naive else 0.0,
            exact_leak_hits / float(max(total_raw_test, 1)),
        )

        n_multi_uids = sum(
            1
            for _, cnt in collections.Counter(rec_to_uid.values()).items()
            if cnt > 1
        )
        diagnostics[target] = {
            "n_unique_rbds": len(valid_uids),
            "n_raw_records": len(rec_ids),
            "n_unique_rbds_with_duplicates": n_multi_uids,
            "dedup_exact_dup_leak_rate": round(dedup_lstats[2], 6),
            "naive_exact_dup_leak_rate": round(naive_lstats[2], 6),
            "dedup_mean_train_nn_id": round(dedup_lstats[1], 6),
            "naive_mean_train_nn_id": round(naive_lstats[1], 6),
        }

        for spec in rep_specs:
            rows.append(
                _summarize_model_on_folds(
                    dataset_version=dataset_version,
                    ablation_group="A3_duplicate_handling",
                    ablation_variant="dec09_deduplicated_unique_rbd",
                    reference_variant="dec09_deduplicated_unique_rbd",
                    scientific_status="dec09_primary_reference",
                    target_receptor=target,
                    protocol="random_stratified",
                    protocol_variant="random_5fold",
                    spec=spec,
                    folds=dedup_folds,
                    pairwise_lookup=pairwise_lookup,
                    ece_bins=ece_bins,
                    nll_eps=nll_eps,
                    n_bootstrap=n_boot,
                    bootstrap_seed=b_seed,
                    note=f"0% exact duplicate leakage across {len(valid_uids)} unique RBDs",
                    leakage_stats=dedup_lstats,
                )
            )

            # Map raw record_ids back to underlying unique_rbd_sequence_id for feature extraction
            base_fg = spec["feature_getter"]
            raw_fg = lambda rids, fg=base_fg, m=rec_to_uid: fg([m[rid] for rid in rids])
            rows.append(
                _summarize_model_on_folds(
                    dataset_version=dataset_version,
                    ablation_group="A3_duplicate_handling",
                    ablation_variant="naive_non_deduplicated_raw_records",
                    reference_variant="dec09_deduplicated_unique_rbd",
                    scientific_status="dec09_leakage_ablation_simulation",
                    target_receptor=target,
                    protocol="random_stratified",
                    protocol_variant="naive_non_deduplicated_random_5fold",
                    spec=spec,
                    folds=naive_folds,
                    pairwise_lookup=pairwise_lookup,
                    feature_getter_override=raw_fg,
                    ece_bins=ece_bins,
                    nll_eps=nll_eps,
                    n_bootstrap=n_boot,
                    bootstrap_seed=b_seed,
                    note=(
                        f"Simulates ignoring DEC-09 ({len(rec_ids)} raw records from {len(valid_uids)} RBDs); "
                        f"{100.0 * naive_lstats[2]:.1f}% of test records have an identical sequence in train."
                    ),
                    leakage_stats=naive_lstats,
                )
            )
        logger.info(
            "A3 %-8s | unique=%d -> raw=%d | naive exact-dup leak=%.1f%%",
            target,
            len(valid_uids),
            len(rec_ids),
            100.0 * naive_lstats[2],
        )

    return rows, diagnostics


class _InFoldOversamplingEstimator:
    """Wrapper performing deterministic minority-class oversampling strictly inside fit()."""

    def __init__(self, inner_factory: Callable[[int, Sequence[int]], Any], seed: int) -> None:
        self.inner_factory = inner_factory
        self.seed = int(seed)

    def fit(self, X: Any, y: Sequence[int]) -> "_InFoldOversamplingEstimator":
        yt = np.asarray(y, dtype=np.int64)
        pos_idx = np.flatnonzero(yt == 1)
        neg_idx = np.flatnonzero(yt == 0)
        rng = np.random.default_rng(self.seed)
        if len(pos_idx) < len(neg_idx):
            extra = rng.choice(pos_idx, size=len(neg_idx) - len(pos_idx), replace=True)
            all_idx = np.concatenate((np.arange(len(yt)), extra))
        elif len(neg_idx) < len(pos_idx):
            extra = rng.choice(neg_idx, size=len(pos_idx) - len(neg_idx), replace=True)
            all_idx = np.concatenate((np.arange(len(yt)), extra))
        else:
            all_idx = np.arange(len(yt))

        X_os = [X[int(i)] for i in all_idx] if isinstance(X, list) else X[all_idx]
        y_os = yt[all_idx]
        self.estimator_ = self.inner_factory(self.seed, y_os.tolist())
        self.estimator_.fit(X_os, y_os)
        self.classes_ = getattr(self.estimator_, "classes_", np.array([0, 1], dtype=np.int64))
        return self

    def predict_proba(self, X: Any) -> np.ndarray:
        return self.estimator_.predict_proba(X)


class _SafeInFoldPCAWrapper:
    """StandardScaler -> Safe in-fold PCA (capped to min(n_train-1, d)) -> classifier."""

    def __init__(self, n_components: int | float, clf: Any) -> None:
        self.n_components = n_components
        self.clf = clf

    def fit(self, X: np.ndarray, y: np.ndarray) -> "_SafeInFoldPCAWrapper":
        X_arr = np.asarray(X, dtype=np.float64)
        self.scaler_ = StandardScaler()
        Z = self.scaler_.fit_transform(X_arr)
        max_comp = max(1, min(Z.shape[0] - 1, Z.shape[1]))
        if isinstance(self.n_components, float):
            pca = PCA(n_components=self.n_components, svd_solver="full", random_state=42)
        else:
            pca = PCA(n_components=min(int(self.n_components), max_comp), svd_solver="full", random_state=42)
        self.pca_ = pca
        Z_red = self.pca_.fit_transform(Z)
        self.clf.fit(Z_red, y)
        self.classes_ = getattr(self.clf, "classes_", np.array([0, 1], dtype=np.int64))
        return self

    def predict_proba(self, X: np.ndarray) -> np.ndarray:
        Z = self.scaler_.transform(np.asarray(X, dtype=np.float64))
        return self.clf.predict_proba(self.pca_.transform(Z))


def _make_imbalance_factory(
    spec: Mapping[str, Any], strategy: str
) -> Callable[[int, Sequence[int]], Any]:
    mid = spec["model_id"]
    ptype = spec["probe_type"]
    params = dict(spec["params"])

    if mid == "seq_kmer3_tfidf_logreg":
        ng = tuple(int(x) for x in params.get("ngram_range", [3, 3]))
        min_df = int(params.get("min_df", 2))
        c_val = float(params.get("C", 1.0))
        if strategy == "balanced_default":
            return lambda seed, yt: build_kmer_tfidf_logreg_pipeline(
                ngram_range=ng, min_df=min_df, C=c_val, class_weight="balanced", random_state=seed
            )
        if strategy == "unweighted":
            return lambda seed, yt: build_kmer_tfidf_logreg_pipeline(
                ngram_range=ng, min_df=min_df, C=c_val, class_weight=None, random_state=seed
            )
        return lambda seed, yt: _InFoldOversamplingEstimator(
            lambda s, y_: build_kmer_tfidf_logreg_pipeline(
                ngram_range=ng, min_df=min_df, C=c_val, class_weight=None, random_state=s
            ),
            seed=seed,
        )

    if ptype == "xgb":
        def _xgb_factory(seed: int, yt: Sequence[int], weighted: bool) -> Pipeline:
            ya = np.asarray(yt, dtype=np.int64)
            n_pos = int(np.sum(ya == 1))
            n_neg = int(np.sum(ya == 0))
            spw = (float(n_neg) / float(n_pos)) if weighted else 1.0
            clf = xgb.XGBClassifier(
                n_estimators=int(params.get("n_estimators", 200)),
                max_depth=int(params.get("max_depth", 3)),
                learning_rate=float(params.get("learning_rate", 0.05)),
                subsample=float(params.get("subsample", 0.8)),
                colsample_bytree=float(params.get("colsample_bytree", 0.5)),
                reg_lambda=float(params.get("reg_lambda", 2.0)),
                scale_pos_weight=spw,
                eval_metric="logloss",
                random_state=seed,
                n_jobs=1,
                verbosity=0,
            )
            return Pipeline([("scaler", StandardScaler()), ("clf", clf)])

        if strategy == "balanced_default":
            return lambda seed, yt: _xgb_factory(seed, yt, weighted=True)
        if strategy == "unweighted":
            return lambda seed, yt: _xgb_factory(seed, yt, weighted=False)
        return lambda seed, yt: _InFoldOversamplingEstimator(
            lambda s, y_: _xgb_factory(s, y_, weighted=False), seed=seed
        )

    if ptype == "logreg":
        if strategy == "balanced_default":
            return lambda seed, yt: make_tabular_pipeline("logreg", {**params, "class_weight": "balanced"}, y_train=yt, seed=seed)
        if strategy == "unweighted":
            return lambda seed, yt: make_tabular_pipeline("logreg", {**params, "class_weight": None}, y_train=yt, seed=seed)
        return lambda seed, yt: _InFoldOversamplingEstimator(
            lambda s, y_: make_tabular_pipeline("logreg", {**params, "class_weight": None}, y_train=y_, seed=s),
            seed=seed,
        )

    if ptype == "rbfsvm":
        if strategy == "balanced_default":
            return lambda seed, yt: make_tabular_pipeline("rbfsvm", {**params, "class_weight": "balanced"}, y_train=yt, seed=seed)
        if strategy == "unweighted":
            return lambda seed, yt: Pipeline([("scaler", StandardScaler()), ("clf", SafeRBFSVMClassifier(C=float(params.get("C", 1.0)), kernel="rbf", class_weight=None, random_state=seed))])
        return lambda seed, yt: _InFoldOversamplingEstimator(
            lambda s, y_: Pipeline([("scaler", StandardScaler()), ("clf", SafeRBFSVMClassifier(C=float(params.get("C", 1.0)), kernel="rbf", class_weight=None, random_state=s))]),
            seed=seed,
        )

    raise ValueError(f"Unsupported model for imbalance ablation: {mid}")


def run_ablation_4_imbalance_and_regularization(
    *,
    dataset_version: str,
    locked_folds: Sequence[FoldSpec],
    pairwise_lookup: Mapping[tuple[str, str], float],
    spec_by_id: Mapping[str, Mapping[str, Any]],
    a4_cfg: Mapping[str, Any],
    eval_cfg: Mapping[str, Any],
    logger: Any,
) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Ablation 4: Class imbalance strategies & in-fold PCA / L2 regularization on 1280-D pLMs."""
    rows: list[dict[str, str]] = []
    diagnostics: dict[str, Any] = {}
    ece_bins = int(eval_cfg["ece_n_bins"])
    nll_eps = float(eval_cfg["nll_eps"])
    n_boot = int(eval_cfg["bootstrap"]["n_resamples"])
    b_seed = int(eval_cfg["bootstrap"]["seed"])

    target_variants = set(a4_cfg["protocols_evaluated"])
    folds_by_vt: dict[tuple[str, str], list[FoldSpec]] = collections.defaultdict(list)
    for f in locked_folds:
        if f.variant in target_variants:
            folds_by_vt[(f.variant, f.target_receptor)].append(f)

    lstats_cache = {
        k: _compute_folds_leakage_stats(v, pairwise_lookup) for k, v in folds_by_vt.items()
    }

    # --- 4A: Class-imbalance strategies ---
    imb_models = [
        "seq_physchem_logreg",
        "seq_physchem_xgb",
        "seq_kmer3_tfidf_logreg",
        "plm_esm1b_650m_logreg",
        "plm_esm2_150m_logreg",
        "plm_esm2_650m_logreg",
        "plm_esm2_650m_rbfsvm",
    ]
    for strategy in a4_cfg["imbalance_strategies"]:
        for mid in imb_models:
            spec = spec_by_id[mid]
            mf = _make_imbalance_factory(spec, strategy)
            for (var, tgt), flist in sorted(folds_by_vt.items()):
                rows.append(
                    _summarize_model_on_folds(
                        dataset_version=dataset_version,
                        ablation_group="A4a_class_imbalance",
                        ablation_variant=strategy,
                        reference_variant="balanced_default",
                        scientific_status="methodological_ablation",
                        target_receptor=tgt,
                        protocol=flist[0].protocol,
                        protocol_variant=var,
                        spec=spec,
                        folds=flist,
                        pairwise_lookup=pairwise_lookup,
                        model_factory_override=mf,
                        ece_bins=ece_bins,
                        nll_eps=nll_eps,
                        n_bootstrap=n_boot,
                        bootstrap_seed=b_seed,
                        note=f"imbalance_strategy={strategy}",
                        leakage_stats=lstats_cache[(var, tgt)],
                    )
                )
        logger.info("A4a imbalance strategy %-25s complete (%d models).", strategy, len(imb_models))

    # --- 4B: In-fold PCA + L2 regularization on 1280-D pLM models ---
    pca_spec_map: dict[str, int | float | None] = {
        "no_pca_full_1280d": None,
        "pca_16": 16,
        "pca_32": 32,
        "pca_var95": 0.95,
    }
    for mid in a4_cfg["high_dim_models"]:
        spec = spec_by_id[mid]
        ptype = spec["probe_type"]
        params = dict(spec["params"])

        for pvar_name in a4_cfg["pca_variants"]:
            n_comp = pca_spec_map[pvar_name]
            if n_comp is None:
                mf = spec["model_factory"]
            elif ptype == "logreg":
                mf = lambda seed, yt, nc=n_comp, prm=params: _SafeInFoldPCAWrapper(
                    nc,
                    LogisticRegression(
                        C=float(prm.get("C", 0.5)),
                        max_iter=int(prm.get("max_iter", 2000)),
                        class_weight=prm.get("class_weight", "balanced"),
                        solver="lbfgs",
                        random_state=seed,
                    ),
                )
            elif ptype == "mlp":
                hidden = tuple(int(h) for h in params.get("hidden_layer_sizes", [64]))
                mf = lambda seed, yt, nc=n_comp, prm=params, hd=hidden: _SafeInFoldPCAWrapper(
                    nc,
                    MLPClassifier(
                        hidden_layer_sizes=hd,
                        alpha=float(prm.get("alpha", 0.1)),
                        max_iter=int(prm.get("max_iter", 1500)),
                        early_stopping=False,
                        random_state=seed,
                    ),
                )
            else:
                raise ValueError(f"Unexpected high-dim probe type: {ptype}")

            for (var, tgt), flist in sorted(folds_by_vt.items()):
                rows.append(
                    _summarize_model_on_folds(
                        dataset_version=dataset_version,
                        ablation_group="A4b_high_dim_pca",
                        ablation_variant=pvar_name,
                        reference_variant="no_pca_full_1280d",
                        scientific_status="methodological_ablation",
                        target_receptor=tgt,
                        protocol=flist[0].protocol,
                        protocol_variant=var,
                        spec=spec,
                        folds=flist,
                        pairwise_lookup=pairwise_lookup,
                        model_factory_override=mf,
                        ece_bins=ece_bins,
                        nll_eps=nll_eps,
                        n_bootstrap=n_boot,
                        bootstrap_seed=b_seed,
                        note=f"infold_pca={pvar_name}",
                        leakage_stats=lstats_cache[(var, tgt)],
                    )
                )

        # L2 C sweep for 1280-D logistic regression models
        if ptype == "logreg":
            for c_val in a4_cfg["logreg_c_sweep"]:
                cf = float(c_val)
                ab_name = f"logreg_C_{str(cf).replace('.', 'p')}"
                mf = lambda seed, yt, c_=cf: make_tabular_pipeline(
                    "logreg",
                    {"C": c_, "max_iter": 2000, "class_weight": "balanced"},
                    y_train=yt,
                    seed=seed,
                )
                for (var, tgt), flist in sorted(folds_by_vt.items()):
                    rows.append(
                        _summarize_model_on_folds(
                            dataset_version=dataset_version,
                            ablation_group="A4c_logreg_l2_sweep",
                            ablation_variant=ab_name,
                            reference_variant="logreg_C_0p5",
                            scientific_status="methodological_ablation",
                            target_receptor=tgt,
                            protocol=flist[0].protocol,
                            protocol_variant=var,
                            spec=spec,
                            folds=flist,
                            pairwise_lookup=pairwise_lookup,
                            model_factory_override=mf,
                            ece_bins=ece_bins,
                            nll_eps=nll_eps,
                            n_bootstrap=n_boot,
                            bootstrap_seed=b_seed,
                            note=f"logreg_C={cf}",
                            leakage_stats=lstats_cache[(var, tgt)],
                        )
                    )
        logger.info("A4b/c regularization sweep complete for %s.", mid)

    diagnostics["protocols_evaluated"] = [f"{v}/{t}" for v, t in sorted(folds_by_vt.keys())]
    diagnostics["n_rows_a4"] = len(rows)
    return rows, diagnostics


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run Checkpoint 6.3 sensitivity analyses and ablations (A1-A4)."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path(f"src/ablation/config_phase6_{PROJECT_DATASET_VERSION}.yaml"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/ablation"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint6_3_sensitivity_ablations.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = configure_ablation_logger("ablation.sensitivity", args.log_file)

    try:
        t0 = time.perf_counter()
        p6_cfg = load_phase6_config(args.config)
        v = str(p6_cfg["inputs"]["dataset_version"])
        out_csv = args.out_dir / f"sensitivity_ablations_{v}.csv"
        diag_json = args.out_dir / f"ablation_structural_diagnostics_{v}.json"
        if not args.allow_overwrite:
            existing = [p for p in (out_csv, diag_json) if p.exists()]
            if existing:
                raise FileExistsError(
                    "Refusing to overwrite Checkpoint 6.3 output(s) without --allow-overwrite: "
                    + ", ".join(str(p) for p in existing)
                )

        verify_phase6_inputs(p6_cfg)
        b_cfg = load_benchmark_config(Path(p6_cfg["inputs"]["benchmark_config_yaml"]))
        bench_by_uid, locked_folds = load_locked_benchmark_and_folds(b_cfg, verify_sha256=False)
        pairwise_lookup = load_pairwise_identity_lookup(
            Path(p6_cfg["inputs"]["pairwise_identity_csv"])
        )
        emb_manifest = json.loads(
            Path(p6_cfg["inputs"]["embeddings_manifest_json"]).read_text(encoding="utf-8")
        )
        registry = build_all_22_model_registry(
            b_cfg, bench_by_uid, pairwise_lookup, Path(p6_cfg["inputs"]["embeddings_dir"]), emb_manifest
        )
        spec_by_id = {item["model_id"]: item for item in registry}

        c63 = p6_cfg["checkpoint6_3_ablations"]
        rep_specs = [spec_by_id[mid] for mid in c63["representative_models"]]

        with Path(p6_cfg["inputs"]["similarity_clusters_csv"]).open("r", encoding="utf-8", newline="") as f:
            cluster_rows = list(csv.DictReader(f))
        clusters_by_uid = {r["unique_rbd_sequence_id"]: r for r in cluster_rows}

        with Path(p6_cfg["inputs"]["reconciled_labels_csv"]).open("r", encoding="utf-8", newline="") as f:
            reconciled_by_uid = {r["unique_rbd_sequence_id"]: r for r in csv.DictReader(f)}

        with Path(p6_cfg["inputs"]["duplicate_mapping_csv"]).open("r", encoding="utf-8", newline="") as f:
            dup_rows = list(csv.DictReader(f))

        all_rows: list[dict[str, str]] = []
        all_diag: dict[str, Any] = {"dataset_version": v}

        r1, d1 = run_ablation_1_identity_and_linkage(
            dataset_version=v,
            bench_by_uid=bench_by_uid,
            cluster_rows=cluster_rows,
            pairwise_lookup=pairwise_lookup,
            rep_specs=rep_specs,
            a1_cfg=c63["ablation_1_identity_and_linkage"],
            eval_cfg=p6_cfg["evaluation"],
            logger=logger,
        )
        all_rows.extend(r1)
        all_diag["A1_identity_and_linkage"] = d1

        r2, d2 = run_ablation_2_qc_and_label_policy(
            dataset_version=v,
            bench_by_uid=bench_by_uid,
            reconciled_by_uid=reconciled_by_uid,
            clusters_by_uid=clusters_by_uid,
            pairwise_lookup=pairwise_lookup,
            rep_specs=rep_specs,
            eval_cfg=p6_cfg["evaluation"],
            logger=logger,
        )
        all_rows.extend(r2)
        all_diag["A2_qc_and_label_policy"] = d2

        r3, d3 = run_ablation_3_duplicate_handling(
            dataset_version=v,
            bench_by_uid=bench_by_uid,
            dup_rows=dup_rows,
            pairwise_lookup=pairwise_lookup,
            rep_specs=rep_specs,
            a3_cfg=c63["ablation_3_duplicate_handling"],
            eval_cfg=p6_cfg["evaluation"],
            logger=logger,
        )
        all_rows.extend(r3)
        all_diag["A3_duplicate_handling"] = d3

        r4, d4 = run_ablation_4_imbalance_and_regularization(
            dataset_version=v,
            locked_folds=locked_folds,
            pairwise_lookup=pairwise_lookup,
            spec_by_id=spec_by_id,
            a4_cfg=c63["ablation_4_imbalance_and_regularization"],
            eval_cfg=p6_cfg["evaluation"],
            logger=logger,
        )
        all_rows.extend(r4)
        all_diag["A4_imbalance_and_regularization"] = d4

        write_csv_atomic(all_rows, SENSITIVITY_ABLATION_COLUMNS, out_csv, args.allow_overwrite)
        diag_json.parent.mkdir(parents=True, exist_ok=True)
        diag_json.write_text(json.dumps(all_diag, indent=2, ensure_ascii=False), encoding="utf-8")
        logger.info(
            "Checkpoint 6.3 complete: wrote %d ablation rows to %s in %.2fs.",
            len(all_rows),
            out_csv,
            time.perf_counter() - t0,
        )
        return 0
    finally:
        close_logger_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
