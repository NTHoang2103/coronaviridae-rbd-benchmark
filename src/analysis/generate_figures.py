"""Generate Checkpoint 5.2 descriptive embedding projections and 4 publication figures.

Strictly complies with Phase 5 & DEC-02 / DEC-12 guardrails:
  - Uses deterministic PCA + t-SNE (scikit-learn, seed=42) for descriptive embedding
    visualization ONLY, explicitly annotated as NOT direct evidence of biological mechanism.
  - Explicitly labels all reference-database similarity / exposure-proxy figures as
    observational associations (non-causal; no claim of confirmed pretraining leakage).
  - Purely retrospective summary on published wet-lab benchmark records (v1.1); zero
    residue-hotspot or mutation recommendations.

Outputs:
  - results/analysis/embedding_projections_v1.1.csv   (261 rows: 87 RBDs x 3 flagship pLMs)
  - results/figures/fig1_protocol_shift_heatmap_v1.1.{png,pdf}
  - results/figures/fig2_homology_and_exposure_reliability_v1.1.{png,pdf}
  - results/figures/fig3_embedding_tsne_pca_descriptive_v1.1.{png,pdf}
  - results/figures/fig4_error_stratification_and_calibration_v1.1.{png,pdf}
  - results/figures/figures_manifest_v1.1.json
  - logs/checkpoint5_2_figures.log
"""

from __future__ import annotations

import argparse
import collections
import csv
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
import statistics
import sys
from typing import Any, Mapping, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE
from sklearn.preprocessing import StandardScaler

from src.benchmark.evaluator import load_benchmark_config, write_csv_atomic
from src.benchmark.extract_plm_embeddings import load_verified_embeddings_npz
from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION
from .error_and_reliability import compute_ece

PROJECTION_COLUMNS: tuple[str, ...] = (
    "dataset_version",
    "backbone_id",
    "unique_rbd_sequence_id",
    "virus_name",
    "reference_anchor_id",
    "binds_hACE2",
    "binds_hDPP4",
    "pc1",
    "pc2",
    "pc1_var_ratio",
    "pc2_var_ratio",
    "tsne1",
    "tsne2",
)

FLAGSHIP_PROJECTION_BACKBONES: tuple[tuple[str, str, int], ...] = (
    ("esm1b_650m", "ESM-1b 650M (cutoff 2018-03)", 1280),
    ("prott5_xl_u50", "ProtT5-XL-U50 (cutoff 2019-07)", 1024),
    ("esm2_650m", "ESM-2 650M (cutoff 2021-04)", 1280),
)

# Colorblind-safe Okabe-Ito palette for clades and model families
CLADE_COLORS: dict[str, str] = {
    "SARBECO_CLADE1A_SARS1": "#0072B2",
    "SARBECO_CLADE1B_SARS2": "#D55E00",
    "MERBECO_MERS": "#009E73",
    "ALPHA_NL63": "#CC79A7",
}
CLADE_LABELS: dict[str, str] = {
    "SARBECO_CLADE1A_SARS1": "Sarbeco Clade 1a/2/3",
    "SARBECO_CLADE1B_SARS2": "Sarbeco Clade 1b (SARS-2)",
    "MERBECO_MERS": "Merbecovirus",
    "ALPHA_NL63": "Alphacoronavirus",
}

FAMILY_ORDER: tuple[str, ...] = (
    "alignment_homology",
    "classical_tabular",
    "sequence_ngram",
    "plm_esm1b",
    "plm_prott5",
    "plm_esm2",
)
FAMILY_COLORS: dict[str, str] = {
    "alignment_homology": "#56B4E9",
    "classical_tabular": "#E69F00",
    "sequence_ngram": "#F0E442",
    "plm_esm1b": "#CC79A7",
    "plm_prott5": "#999999",
    "plm_esm2": "#0072B2",
}
FAMILY_LABELS: dict[str, str] = {
    "alignment_homology": "BLOSUM62 Homology (2)",
    "classical_tabular": "Classical PhysChem (4)",
    "sequence_ngram": "3-mer TF-IDF (1)",
    "plm_esm1b": "ESM-1b 650M [2018] (3)",
    "plm_prott5": "ProtT5-XL [2019] (3)",
    "plm_esm2": "ESM-2 8M-650M [2021] (9)",
}


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("analysis.generate_figures")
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


def compute_deterministic_projections(
    embeddings_by_backbone: Mapping[str, Mapping[str, np.ndarray]],
    bench_by_uid: Mapping[str, Mapping[str, str]],
    *,
    dataset_version: str,
    seed: int = 42,
    perplexity: float = 15.0,
) -> tuple[list[dict[str, str]], dict[str, dict[str, float]]]:
    """Compute deterministic 2D PCA + t-SNE coordinates for descriptive visualization only."""
    sorted_uids = sorted(bench_by_uid.keys())
    rows: list[dict[str, str]] = []
    pca_var_summary: dict[str, dict[str, float]] = {}

    for bid in sorted(embeddings_by_backbone.keys()):
        emap = embeddings_by_backbone[bid]
        X = np.vstack([emap[u] for u in sorted_uids]).astype(np.float64)
        X_scaled = StandardScaler().fit_transform(X)

        pca = PCA(n_components=2, random_state=seed)
        pcs = pca.fit_transform(X_scaled)
        vr1, vr2 = float(pca.explained_variance_ratio_[0]), float(pca.explained_variance_ratio_[1])
        pca_var_summary[bid] = {
            "pc1_var_ratio": round(vr1, 6),
            "pc2_var_ratio": round(vr2, 6),
            "pc1_pc2_cumulative": round(vr1 + vr2, 6),
        }

        eff_perp = min(float(perplexity), max(2.0, (len(sorted_uids) - 1) / 3.0))
        tsne = TSNE(
            n_components=2,
            perplexity=eff_perp,
            init="pca",
            learning_rate="auto",
            random_state=seed,
            max_iter=1000,
        )
        ts = tsne.fit_transform(X_scaled)

        for idx, uid in enumerate(sorted_uids):
            b = bench_by_uid[uid]
            rows.append(
                {
                    "dataset_version": dataset_version,
                    "backbone_id": bid,
                    "unique_rbd_sequence_id": uid,
                    "virus_name": b["virus_name"],
                    "reference_anchor_id": b["reference_anchor_id"],
                    "binds_hACE2": b["binds_hACE2"],
                    "binds_hDPP4": b["binds_hDPP4"],
                    "pc1": f"{pcs[idx, 0]:.6f}",
                    "pc2": f"{pcs[idx, 1]:.6f}",
                    "pc1_var_ratio": f"{vr1:.6f}",
                    "pc2_var_ratio": f"{vr2:.6f}",
                    "tsne1": f"{ts[idx, 0]:.6f}",
                    "tsne2": f"{ts[idx, 1]:.6f}",
                }
            )
    return rows, pca_var_summary


def _save_fig_pair(fig: plt.Figure, base_path: Path, dpi: int = 300) -> dict[str, Any]:
    png_path = Path(f"{base_path}.png")
    pdf_path = Path(f"{base_path}.pdf")
    base_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path, dpi=dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return {
        "png_path": png_path.as_posix(),
        "png_sha256": compute_sha256(png_path),
        "png_bytes": png_path.stat().st_size,
        "pdf_path": pdf_path.as_posix(),
        "pdf_sha256": compute_sha256(pdf_path),
        "pdf_bytes": pdf_path.stat().st_size,
    }


def _short_model_label(mid: str) -> str:
    mapping = {
        "homology_blosum62_knn3": "BLOSUM62 kNN-3",
        "homology_blosum62_simkernel": "BLOSUM62 SimKernel",
        "seq_physchem_logreg": "PhysChem430 LogReg",
        "seq_physchem_rf": "PhysChem430 RF",
        "seq_physchem_xgb": "PhysChem430 XGB",
        "seq_physchem_rbfsvm": "PhysChem430 RBF-SVM",
        "seq_kmer3_tfidf_logreg": "3-mer TF-IDF LogReg",
        "plm_esm1b_650m_logreg": "ESM-1b 650M LogReg",
        "plm_esm1b_650m_rbfsvm": "ESM-1b 650M RBF-SVM",
        "plm_esm1b_650m_mlp": "ESM-1b 650M MLP",
        "plm_prott5_xl_u50_logreg": "ProtT5-XL LogReg",
        "plm_prott5_xl_u50_rbfsvm": "ProtT5-XL RBF-SVM",
        "plm_prott5_xl_u50_mlp": "ProtT5-XL MLP",
        "plm_esm2_8m_logreg": "ESM-2 8M LogReg",
        "plm_esm2_8m_rbfsvm": "ESM-2 8M RBF-SVM",
        "plm_esm2_8m_mlp": "ESM-2 8M MLP",
        "plm_esm2_150m_logreg": "ESM-2 150M LogReg",
        "plm_esm2_150m_rbfsvm": "ESM-2 150M RBF-SVM",
        "plm_esm2_150m_mlp": "ESM-2 150M MLP",
        "plm_esm2_650m_logreg": "ESM-2 650M LogReg",
        "plm_esm2_650m_rbfsvm": "ESM-2 650M RBF-SVM",
        "plm_esm2_650m_mlp": "ESM-2 650M MLP",
    }
    return mapping.get(mid, mid)


def plot_fig1_protocol_shift_heatmap(
    oof_rows: Sequence[Mapping[str, str]],
    out_base: Path,
) -> dict[str, Any]:
    """Fig 1: 22-model x protocol PR-AUC & Specificity heatmap (hACE2 + hDPP4)."""
    by_key = {(r["model_id"], r["variant"], r["target_receptor"]): r for r in oof_rows}
    ordered_models = [
        "homology_blosum62_knn3",
        "homology_blosum62_simkernel",
        "seq_physchem_logreg",
        "seq_physchem_rf",
        "seq_physchem_xgb",
        "seq_physchem_rbfsvm",
        "seq_kmer3_tfidf_logreg",
        "plm_esm1b_650m_logreg",
        "plm_esm1b_650m_rbfsvm",
        "plm_esm1b_650m_mlp",
        "plm_prott5_xl_u50_logreg",
        "plm_prott5_xl_u50_rbfsvm",
        "plm_prott5_xl_u50_mlp",
        "plm_esm2_8m_logreg",
        "plm_esm2_8m_rbfsvm",
        "plm_esm2_8m_mlp",
        "plm_esm2_150m_logreg",
        "plm_esm2_150m_rbfsvm",
        "plm_esm2_150m_mlp",
        "plm_esm2_650m_logreg",
        "plm_esm2_650m_rbfsvm",
        "plm_esm2_650m_mlp",
    ]
    dividers = [1.5, 5.5, 6.5, 9.5, 12.5]

    cols_a = [
        ("random_5fold", "Random\n5-fold"),
        ("temporal_cutoff_2020", "Temporal\n<=2020"),
        ("sim_80", "Sim-80\n(<80% ID)"),
        ("sim_70", "Sim-70\n(<70% ID)"),
        ("sim_50", "Sim-50\n(<50% ID)"),
        ("clade_anchor_loco", "Clade\nLOCO"),
    ]
    cols_d = [
        ("random_5fold", "Random\n5-fold"),
        ("temporal_cutoff_2020", "Temporal\n<=2020"),
        ("sim_80", "Sim-80\n(<80% ID)"),
        ("sim_70", "Sim-70\n(<70% ID)"),
        ("hdpp4_merbeco_subclade", "Merbeco\nSubclade"),
        ("hdpp4_non_merbeco_specificity", "Non-Merb.\nSpec. (33)"),
    ]

    mat_a = np.zeros((len(ordered_models), len(cols_a)), dtype=np.float64)
    mat_d = np.zeros((len(ordered_models), len(cols_d)), dtype=np.float64)
    for i, m in enumerate(ordered_models):
        for j, (var, _) in enumerate(cols_a):
            mat_a[i, j] = float(by_key[(m, var, "hACE2")]["pr_auc"])
        for j, (var, _) in enumerate(cols_d):
            col_name = "specificity" if var == "hdpp4_non_merbeco_specificity" else "pr_auc"
            mat_d[i, j] = float(by_key[(m, var, "hDPP4")][col_name])

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(16.0, 10.2), sharey=True, gridspec_kw={"wspace": 0.14}
    )
    cmap = plt.get_cmap("viridis")

    for ax, mat, cols, title in (
        (ax1, mat_a, cols_a, "A. hACE2 (n=47: 15 pos / 32 neg)\nPooled OOF PR-AUC"),
        (ax2, mat_d, cols_d, "B. hDPP4 (n=76: 9 pos / 67 neg)\nPR-AUC & Non-Merbeco Specificity"),
    ):
        im = ax.imshow(mat, aspect="auto", cmap=cmap, vmin=0.0, vmax=1.0)
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels([lbl for _, lbl in cols], fontsize=9.5, fontweight="bold")
        ax.set_title(title, fontsize=11, fontweight="bold", pad=12)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                val = mat[i, j]
                txt_color = "black" if val >= 0.62 else "white"
                ax.text(
                    j, i, f"{val:.2f}", ha="center", va="center", fontsize=8.2, color=txt_color
                )
        for d in dividers:
            ax.axhline(d, color="white", linewidth=1.8)
        # Visual separator before negative-only specificity column on Panel B
        if ax is ax2:
            ax.axvline(4.5, color="white", linewidth=2.2, linestyle="--")

    ax1.set_yticks(range(len(ordered_models)))
    ax1.set_yticklabels([_short_model_label(m) for m in ordered_models], fontsize=9.2)

    cbar = fig.colorbar(im, ax=[ax1, ax2], shrink=0.72, pad=0.02)
    cbar.set_label("Pooled OOF PR-AUC (or Specificity on Non-Merbeco column)", fontsize=10)
    fig.suptitle(
        "Retrospective Benchmark Sensitivity Across Split Protocols (22 Models, Dataset v1.1)",
        fontsize=13,
        fontweight="bold",
        y=0.98,
    )
    fig.text(
        0.5,
        0.01,
        "Strict consensus wet-lab labels (DEC-07); preprocessing fit strictly on train folds; "
        "non-Merbeco hDPP4 column reports negative-only Specificity (ROC-AUC/PR-AUC undefined).",
        ha="center",
        fontsize=8.5,
        style="italic",
        color="#333333",
    )
    return _save_fig_pair(fig, out_base)


def plot_fig2_homology_and_exposure_reliability(
    oof_rows: Sequence[Mapping[str, str]],
    exposure_rows: Sequence[Mapping[str, str]],
    strat_rows: Sequence[Mapping[str, str]],
    leakage_audit: Mapping[str, Any],
    out_base: Path,
) -> dict[str, Any]:
    """Fig 2: Protocol homology exposure + family OOD drop + DEC-12 exposure-proxy audit."""
    fig, axes = plt.subplots(1, 3, figsize=(17.5, 5.6), gridspec_kw={"wspace": 0.28})

    # Panel A: Train-test homology overlap across protocols (from Gate 3 leakage audit)
    ax = axes[0]
    proto_keys = [
        ("random_stratified/random_5fold", "Random\n5-fold"),
        ("temporal/temporal_cutoff_2020", "Temporal\n<=2020"),
        ("sequence_similarity/sim_80", "Sim-80"),
        ("sequence_similarity/sim_70", "Sim-70"),
        ("sequence_similarity/sim_50", "Sim-50"),
        ("clade_held_out/clade_anchor_loco", "Clade\nLOCO"),
    ]
    hom = leakage_audit["protocol_homology_exposure_summary"]
    x = np.arange(len(proto_keys))
    ace2_ge80 = [hom[f"{k}/hACE2"]["mean_frac_test_ge_80pct"] * 100.0 for k, _ in proto_keys]
    ace2_nn = [hom[f"{k}/hACE2"]["mean_of_fold_mean_nn_identity"] * 100.0 for k, _ in proto_keys]

    ax.bar(x - 0.18, ace2_nn, width=0.35, color="#0072B2", label="Mean NN train ID (%)")
    ax.bar(x + 0.18, ace2_ge80, width=0.35, color="#D55E00", label="% Test with NN >=80%")
    for idx, (v1, v2) in enumerate(zip(ace2_nn, ace2_ge80)):
        ax.text(idx - 0.18, v1 + 1.5, f"{v1:.0f}", ha="center", va="bottom", fontsize=7.8)
        ax.text(idx + 0.18, v2 + 1.5, f"{v2:.0f}", ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in proto_keys], fontsize=8.5)
    ax.set_ylim(0, 108)
    ax.set_ylabel("Percentage (%)", fontsize=9.5)
    ax.set_title("A. Train-Test Sequence Overlap (hACE2)", fontsize=10.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=8.2, loc="upper right")
    ax.grid(axis="y", linestyle=":", alpha=0.5)

    # Panel B: Mean PR-AUC across protocols by model family (hACE2)
    ax = axes[1]
    by_key = {(r["model_id"], r["variant"], r["target_receptor"]): r for r in oof_rows}
    fam_models: dict[str, list[str]] = collections.defaultdict(list)
    for r in oof_rows:
        if r["variant"] == "random_5fold" and r["target_receptor"] == "hACE2":
            fam_models[r["model_family"]].append(r["model_id"])
    var_seq = [
        ("random_5fold", "Random"),
        ("temporal_cutoff_2020", "Temp<=20"),
        ("sim_80", "Sim-80"),
        ("clade_anchor_loco", "Clade\nLOCO"),
        ("sim_50", "Sim-50"),
        ("sim_70", "Sim-70"),
    ]
    xs = np.arange(len(var_seq))
    for fam in FAMILY_ORDER:
        mids = sorted(set(fam_models[fam]))
        ys = [
            statistics.mean(float(by_key[(m, v, "hACE2")]["pr_auc"]) for m in mids)
            for v, _ in var_seq
        ]
        ax.plot(
            xs,
            ys,
            marker="o",
            linewidth=2.0,
            color=FAMILY_COLORS[fam],
            label=FAMILY_LABELS[fam],
        )
    ax.set_xticks(xs)
    ax.set_xticklabels([lbl for _, lbl in var_seq], fontsize=8.5)
    ax.set_ylim(0.15, 1.02)
    ax.set_ylabel("Mean Pooled OOF PR-AUC", fontsize=9.5)
    ax.set_title("B. Generalization Drop by Model Family (hACE2)", fontsize=10.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.5, loc="lower left")
    ax.grid(True, linestyle=":", alpha=0.5)

    # Panel C: DEC-12 Reference-DB Exposure Proxy tiers across 3 pLM cutoffs (n=87)
    ax = axes[2]
    cutoffs = [
        ("esm1b", "ESM-1b\n(2018-03)"),
        ("prott5", "ProtT5-XL\n(2019-07)"),
        ("esm2", "ESM-2\n(2021-04)"),
    ]
    tiers = [
        ("exact_pre_cutoff_public", "Exact seq public <= cutoff", "#D55E00"),
        ("post_cutoff_high_ref_similarity_ge80", "Post-cutoff, ref ID >=80%", "#E69F00"),
        ("post_cutoff_moderate_ref_similarity_50_80", "Post-cutoff, ref ID 50-80%", "#56B4E9"),
        ("post_cutoff_low_ref_similarity_lt50", "Post-cutoff, ref ID <50%", "#009E73"),
    ]
    cx = np.arange(len(cutoffs))
    bottoms = np.zeros(len(cutoffs))
    for tkey, tlbl, col in tiers:
        counts = np.array(
            [
                sum(1 for r in exposure_rows if r[f"exposure_proxy_tier_{mk}"] == tkey)
                for mk, _ in cutoffs
            ],
            dtype=np.float64,
        )
        ax.bar(cx, counts, bottom=bottoms, width=0.52, color=col, label=tlbl)
        for i, c in enumerate(counts):
            if c >= 4:
                ax.text(
                    i,
                    bottoms[i] + c / 2.0,
                    f"{int(c)}",
                    ha="center",
                    va="center",
                    fontsize=8.5,
                    color="white" if col in ("#D55E00", "#009E73") else "black",
                    fontweight="bold",
                )
            elif c > 0:
                ax.text(
                    i,
                    bottoms[i] + c + 1.2,
                    f"{int(c)}",
                    ha="center",
                    va="bottom",
                    fontsize=8.0,
                    color="#007A55",
                    fontweight="bold",
                )
        bottoms += counts
    ax.set_xticks(cx)
    ax.set_xticklabels([lbl for _, lbl in cutoffs], fontsize=8.8)
    ax.set_ylim(0, 114)
    ax.set_ylabel("Number of Unique RBDs (n=87)", fontsize=9.5)
    ax.set_title("C. Potential Exposure Proxy (DEC-12)", fontsize=10.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.6, loc="upper left")
    ax.grid(axis="y", linestyle=":", alpha=0.5)

    fig.suptitle(
        "Homology Overlap, Family Generalization Shifts & Reference-Database Exposure Proxy (v1.1)",
        fontsize=12.5,
        fontweight="bold",
        y=1.01,
    )
    fig.text(
        0.5,
        -0.03,
        "DEC-12 Compliance Note: Panel C reports public reference-database similarity / potential exposure proxy "
        "relative to published pLM cutoffs (observational only; not proof of confirmed pretraining leakage). "
        "37/87 RBDs have wet-lab publication >=2021 yet public sequence release <=2021-04-30.",
        ha="center",
        fontsize=8.2,
        style="italic",
        color="#333333",
    )
    return _save_fig_pair(fig, out_base)


def plot_fig3_embedding_tsne_pca_descriptive(
    projection_rows: Sequence[Mapping[str, str]],
    out_base: Path,
) -> dict[str, Any]:
    """Fig 3: Descriptive 2x3 PCA + t-SNE projections of frozen ESM-1b, ProtT5-XL, ESM-2 650M."""
    by_bb: dict[str, list[Mapping[str, str]]] = collections.defaultdict(list)
    for r in projection_rows:
        by_bb[r["backbone_id"]].append(r)

    fig, axes = plt.subplots(2, 3, figsize=(16.8, 10.6), gridspec_kw={"wspace": 0.22, "hspace": 0.28})
    fig.subplots_adjust(top=0.83, bottom=0.09)

    def _marker_style(r: Mapping[str, str]) -> tuple[str, float, str]:
        if r["binds_hACE2"] == "1":
            return "^", 62.0, "black"
        if r["binds_hDPP4"] == "1":
            return "s", 58.0, "black"
        if r["binds_hACE2"] == "0" and r["binds_hDPP4"] == "0":
            return "o", 38.0, "none"
        return "o", 34.0, "#555555"

    for col_idx, (bid, title, _) in enumerate(FLAGSHIP_PROJECTION_BACKBONES):
        rows = by_bb[bid]
        vr1 = float(rows[0]["pc1_var_ratio"]) * 100.0
        vr2 = float(rows[0]["pc2_var_ratio"]) * 100.0

        # Row 0: PCA; Row 1: t-SNE
        for row_idx, (xcol, ycol, xlabel, ylabel) in enumerate(
            [
                ("pc1", "pc2", f"PC1 ({vr1:.1f}% var)", f"PC2 ({vr2:.1f}% var)"),
                ("tsne1", "tsne2", "t-SNE 1 (perp=15, seed=42)", "t-SNE 2"),
            ]
        ):
            ax = axes[row_idx, col_idx]
            for r in rows:
                color = CLADE_COLORS[r["reference_anchor_id"]]
                mk, sz, ec = _marker_style(r)
                ax.scatter(
                    float(r[xcol]),
                    float(r[ycol]),
                    c=color,
                    marker=mk,
                    s=sz,
                    edgecolors=ec,
                    linewidths=0.9 if ec != "none" else 0.0,
                    alpha=0.88,
                )
            if row_idx == 0:
                ax.set_title(title, fontsize=11, fontweight="bold", pad=8)
            ax.set_xlabel(xlabel, fontsize=9)
            ax.set_ylabel(ylabel, fontsize=9)
            ax.grid(True, linestyle=":", alpha=0.4)

    clade_handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=CLADE_COLORS[k], markersize=8, label=CLADE_LABELS[k])
        for k in CLADE_COLORS
    ]
    label_handles = [
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#666666", markeredgecolor="black", markersize=8, label="hACE2 Positive (15)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="#666666", markeredgecolor="black", markersize=8, label="hDPP4 Positive (9)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#666666", markersize=7, label="Negative / CONFLICT"),
    ]
    fig.legend(
        handles=clade_handles + label_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.935),
        ncol=4,
        frameon=False,
        fontsize=9.4,
    )
    fig.suptitle(
        "Descriptive PCA & t-SNE Projections of Frozen pLM RBD Embeddings (87 Unique Natural RBDs)",
        fontsize=13,
        fontweight="bold",
        y=0.985,
    )
    fig.text(
        0.5,
        0.015,
        "IMPORTANT DISCLAIMER (Phase 5 Guidelines): Descriptive visualization only — low-dimensional PCA/t-SNE clustering "
        "reflects sequence/clade structure and is NOT direct evidence of biological receptor-binding mechanism.",
        ha="center",
        fontsize=8.8,
        style="italic",
        fontweight="bold",
        color="#222222",
    )
    return _save_fig_pair(fig, out_base)


def plot_fig4_error_stratification_and_calibration(
    strat_rows: Sequence[Mapping[str, str]],
    pred_rows: Sequence[Mapping[str, str]],
    hard_rows: Sequence[Mapping[str, str]],
    out_base: Path,
) -> dict[str, Any]:
    """Fig 4: Clade/Assay error stratification, calibration curves (ECE), and top hard cases."""
    fig, axes = plt.subplots(
        1, 3, figsize=(20.0, 6.2), gridspec_kw={"wspace": 0.56, "width_ratios": [1.0, 1.05, 1.05]}
    )

    # Panel A: Error rate by Clade Anchor (hACE2 Clade LOCO) across 3 model groups
    ax = axes[0]
    clades = [
        ("SARBECO_CLADE1A_SARS1", "Sarbeco 1a\n(n=23)"),
        ("SARBECO_CLADE1B_SARS2", "Sarbeco 1b\n(n=6)"),
        ("MERBECO_MERS", "Merbeco\n(n=16)"),
        ("ALPHA_NL63", "Alpha\n(n=2)"),
    ]
    mgroups = [
        ("classical_and_homology_7", "Classical/BLOSUM (7)", "#E69F00"),
        ("plm_esm1b", "ESM-1b [2018] (3)", "#CC79A7"),
        ("plm_esm2", "ESM-2 [2021] (9)", "#0072B2"),
    ]
    s_lookup = {
        (r["stratification_axis"], r["stratum_value"], r["model_group"], r["variant"], r["target_receptor"]): r
        for r in strat_rows
    }
    x = np.arange(len(clades))
    w = 0.25
    for idx, (mg, mlbl, col) in enumerate(mgroups):
        errs = [
            float(s_lookup[("clade_anchor", ckey, mg, "clade_anchor_loco", "hACE2")]["mean_error_rate"])
            for ckey, _ in clades
        ]
        ax.bar(x + (idx - 1) * w, errs, width=w, color=col, label=mlbl)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in clades], fontsize=8.5)
    ax.set_ylim(0, 0.95)
    ax.set_ylabel("Mean Error Rate (1 - Accuracy)", fontsize=9.5)
    ax.set_title("A. Clade-Stratified Error (hACE2 Clade LOCO)", fontsize=10.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=8.0, loc="upper right")
    ax.grid(axis="y", linestyle=":", alpha=0.5)

    # Panel B: Reliability (Calibration) Diagram on hACE2 Sim-80 & hDPP4 Temporal<=2020
    ax = axes[1]
    ax.plot([0, 1], [0, 1], linestyle="--", color="#444444", linewidth=1.2, label="Perfect calibration")
    cal_specs = [
        ("plm_esm2_150m_logreg", "sim_80", "hACE2", "ESM-2 150M LogReg (hACE2 Sim-80)", "#0072B2"),
        ("seq_physchem_logreg", "sim_80", "hACE2", "PhysChem LogReg (hACE2 Sim-80)", "#E69F00"),
        ("homology_blosum62_simkernel", "temporal_cutoff_2020", "hDPP4", "BLOSUM62 Kernel (hDPP4 Temp<=20)", "#009E73"),
        ("plm_esm2_650m_mlp", "temporal_cutoff_2020", "hDPP4", "ESM-2 650M MLP (hDPP4 Temp<=20)", "#D55E00"),
    ]
    # Average OOF prob per UID for each calibration spec
    for mid, var, tgt, lbl, col in cal_specs:
        by_u: dict[str, list[float]] = collections.defaultdict(list)
        y_map: dict[str, int] = {}
        for r in pred_rows:
            if r["model_id"] == mid and r["variant"] == var and r["target_receptor"] == tgt:
                by_u[r["unique_rbd_sequence_id"]].append(float(r["y_prob"]))
                y_map[r["unique_rbd_sequence_id"]] = int(r["y_true"])
        uids = sorted(by_u.keys())
        yt = np.asarray([y_map[u] for u in uids], dtype=np.float64)
        yp = np.asarray([statistics.mean(by_u[u]) for u in uids], dtype=np.float64)
        ece = compute_ece(yt, yp, n_bins=5)
        edges = np.linspace(0.0, 1.0, 6)
        bx, by = [], []
        for b in range(5):
            mask = (yp >= edges[b]) & (yp <= edges[b + 1] if b == 4 else yp < edges[b + 1])
            if np.sum(mask) > 0:
                bx.append(float(np.mean(yp[mask])))
                by.append(float(np.mean(yt[mask])))
        ax.plot(bx, by, marker="o", linewidth=1.8, color=col, label=f"{lbl} (ECE={ece:.2f})")
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.03, 1.03)
    ax.set_xlabel("Mean Predicted Probability", fontsize=9.5)
    ax.set_ylabel("Observed Positive Fraction", fontsize=9.5)
    ax.set_title("B. OOD Reliability Curves (Calibration Gap)", fontsize=10.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.3, loc="upper left")
    ax.grid(True, linestyle=":", alpha=0.5)

    # Panel C: Top Hardest Retrospective Cases (hACE2 Sim-80 top 5 + hDPP4 Subclade top 3)
    ax = axes[2]
    top_ace2 = [r for r in hard_rows if r["target_receptor"] == "hACE2" and r["variant"] == "sim_80"][:5]
    top_dpp4 = [
        r for r in hard_rows if r["target_receptor"] == "hDPP4" and r["variant"] == "hdpp4_merbeco_subclade"
    ][:3]
    cases = top_ace2 + top_dpp4
    def _compact_case_label(r: Mapping[str, str]) -> str:
        name = r["virus_name"].replace(" (PDB 4QZV)", "").replace("_KY352407", "").replace("Rwanda (PRD-0038)", "Rwanda PRD-0038").replace("Bat CoV ", "")
        rec = "ACE2" if r["target_receptor"] == "hACE2" else "DPP4"
        sign = "+" if r["y_true"] == "1" else "-"
        return f"{name} ({rec}, {sign})"

    labels = [_compact_case_label(r) for r in cases]
    cl_err = [float(r["frac_classical_misclassified"]) * 100.0 for r in cases]
    plm_err = [float(r["frac_plm_misclassified"]) * 100.0 for r in cases]
    y = np.arange(len(cases))
    ax.barh(y - 0.18, cl_err, height=0.34, color="#E69F00", label="Classical/BLOSUM (7)")
    ax.barh(y + 0.18, plm_err, height=0.34, color="#0072B2", label="Frozen pLMs (15)")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.invert_yaxis()
    ax.set_xlim(0, 114)
    ax.set_ylim(len(cases) - 0.3, -1.1)
    ax.set_xlabel("Models Misclassifying Case (%)", fontsize=9.5)
    ax.set_title("C. Hardest Retrospective OOD Cases", fontsize=10.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=8.2, loc="upper right", ncol=2)
    ax.grid(axis="x", linestyle=":", alpha=0.5)

    fig.suptitle(
        "Error Stratification, Calibration Gaps & Retrospective Hard Cases (Dataset v1.1)",
        fontsize=12.5,
        fontweight="bold",
        y=1.01,
    )
    fig.text(
        0.5,
        -0.03,
        "DEC-02 Compliance Note: Retrospective aggregate error audit strictly on published wet-lab benchmark records; "
        "no residue-hotspot or mutation inference. Reliability gaps motivate Phase 6 calibration & abstention.",
        ha="center",
        fontsize=8.2,
        style="italic",
        color="#333333",
    )
    return _save_fig_pair(fig, out_base)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Generate Checkpoint 5.2 descriptive embedding projections and 4 publication figures."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path(f"src/benchmark/config_{PROJECT_DATASET_VERSION}.yaml"),
    )
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument("--analysis-dir", type=Path, default=Path("results/analysis"))
    parser.add_argument("--figures-dir", type=Path, default=Path("results/figures"))
    parser.add_argument("--embeddings-dir", type=Path, default=Path("data/embeddings"))
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint5_2_figures.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    try:
        config = load_benchmark_config(args.config)
        v = str(config["inputs"]["dataset_version"])

        proj_csv = args.analysis_dir / f"embedding_projections_{v}.csv"
        manifest_path = args.figures_dir / f"figures_manifest_{v}.json"
        fig_bases = {
            "fig1_protocol_shift_heatmap": args.figures_dir / f"fig1_protocol_shift_heatmap_{v}",
            "fig2_homology_and_exposure_reliability": args.figures_dir / f"fig2_homology_and_exposure_reliability_{v}",
            "fig3_embedding_tsne_pca_descriptive": args.figures_dir / f"fig3_embedding_tsne_pca_descriptive_{v}",
            "fig4_error_stratification_and_calibration": args.figures_dir / f"fig4_error_stratification_and_calibration_{v}",
        }
        check_files = [proj_csv, manifest_path] + [
            Path(f"{p}{ext}") for p in fig_bases.values() for ext in (".png", ".pdf")
        ]
        if not args.allow_overwrite:
            existing = [p for p in check_files if p.exists()]
            if existing:
                raise FileExistsError(
                    "Refusing to overwrite existing Checkpoint 5.2 file(s) without --allow-overwrite: "
                    + ", ".join(str(p) for p in existing[:4])
                )

        # Load locked inputs
        with Path(config["inputs"]["benchmark_csv"]).open("r", encoding="utf-8", newline="") as f:
            bench_by_uid = {r["unique_rbd_sequence_id"]: r for r in csv.DictReader(f)}
        with Path(config["inputs"]["exposure_proxy_csv"]).open("r", encoding="utf-8", newline="") as f:
            exposure_rows = list(csv.DictReader(f))
        leakage_audit = json.loads(
            Path(f"data/splits/split_leakage_audit_{v}.json").read_text(encoding="utf-8")
        )
        with (args.results_dir / f"benchmark_oof_summary_{v}.csv").open(
            "r", encoding="utf-8", newline=""
        ) as f:
            oof_rows = list(csv.DictReader(f))
        with (args.results_dir / f"benchmark_predictions_{v}.csv").open(
            "r", encoding="utf-8", newline=""
        ) as f:
            pred_rows = list(csv.DictReader(f))
        with (args.analysis_dir / f"error_stratification_{v}.csv").open(
            "r", encoding="utf-8", newline=""
        ) as f:
            strat_rows = list(csv.DictReader(f))
        with (args.analysis_dir / f"hard_cases_retrospective_{v}.csv").open(
            "r", encoding="utf-8", newline=""
        ) as f:
            hard_rows = list(csv.DictReader(f))

        # Load verified frozen embeddings for the 3 flagship pLM lineages
        uid_to_seq = {uid: row["rbd_sequence"] for uid, row in bench_by_uid.items()}
        embs: dict[str, dict[str, np.ndarray]] = {}
        for bid, _, dim in FLAGSHIP_PROJECTION_BACKBONES:
            npz_path = args.embeddings_dir / f"{bid}_rbd_{v}.npz"
            embs[bid] = load_verified_embeddings_npz(npz_path, uid_to_seq, expected_dim=dim)

        logger.info("Computing deterministic PCA + t-SNE projections for 3 flagship pLMs...")
        proj_rows, pca_var = compute_deterministic_projections(
            embs, bench_by_uid, dataset_version=v, seed=42, perplexity=15.0
        )
        write_csv_atomic(proj_rows, PROJECTION_COLUMNS, proj_csv, args.allow_overwrite)

        logger.info("Rendering 4 publication-grade figures (300 DPI PNG + vector PDF)...")
        fig_meta: dict[str, Any] = {}
        fig_meta["fig1_protocol_shift_heatmap"] = plot_fig1_protocol_shift_heatmap(
            oof_rows, fig_bases["fig1_protocol_shift_heatmap"]
        )
        fig_meta["fig2_homology_and_exposure_reliability"] = plot_fig2_homology_and_exposure_reliability(
            oof_rows, exposure_rows, strat_rows, leakage_audit, fig_bases["fig2_homology_and_exposure_reliability"]
        )
        fig_meta["fig3_embedding_tsne_pca_descriptive"] = plot_fig3_embedding_tsne_pca_descriptive(
            proj_rows, fig_bases["fig3_embedding_tsne_pca_descriptive"]
        )
        fig_meta["fig4_error_stratification_and_calibration"] = plot_fig4_error_stratification_and_calibration(
            strat_rows, pred_rows, hard_rows, fig_bases["fig4_error_stratification_and_calibration"]
        )

        manifest = {
            "dataset_version": v,
            "checkpoint": "5.2_descriptive_embeddings_and_figures",
            "executed_utc": datetime.now(timezone.utc).isoformat(),
            "projection_params": {
                "seed": 42,
                "tsne_perplexity": 15.0,
                "tsne_init": "pca",
                "tsne_max_iter": 1000,
                "backbones": [b for b, _, _ in FLAGSHIP_PROJECTION_BACKBONES],
            },
            "pca_explained_variance": pca_var,
            "embedding_projections_csv": {
                "path": proj_csv.as_posix(),
                "rows": len(proj_rows),
                "sha256": compute_sha256(proj_csv),
            },
            "compliance_disclaimers": {
                "fig2_dec12": "Observational reference-database similarity / potential exposure proxy only; not causal proof of pretraining leakage.",
                "fig3_descriptive_embedding": "Descriptive PCA/t-SNE visualization only; not direct evidence of biological mechanism.",
                "fig4_dec02": "Retrospective aggregate error audit on published wet-lab records; no residue-hotspot or mutation inference.",
            },
            "figures": fig_meta,
        }
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        logger.info(
            "Checkpoint 5.2 complete: %d projection rows + 4 PNG/PDF figures written to %s.",
            len(proj_rows),
            args.figures_dir,
        )
        return 0
    finally:
        _close_file_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
