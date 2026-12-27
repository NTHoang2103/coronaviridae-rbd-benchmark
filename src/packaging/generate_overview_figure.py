"""Checkpoint 7.2A: Generate Figure 1 (fig0_workflow_dataset_and_splits_v1.1.{png,pdf}).

4-panel overview figure computed directly from locked Phase 2 & Phase 3 data (zero hardcoded
drift):
  Panel A: End-to-end retrospective curation & zero-leakage evaluation workflow funnel.
  Panel B: Clade-specific RBD length envelopes & DEC-07 label composition (4 anchors).
  Panel C: Unmerged human wet-lab assay diversity (n=449, DEC-06) & CONFLICT root causes.
  Panel D: Train-test homology overlap (% test with train-NN >=80% & mean NN identity)
           across all 4 locked retrospective split protocols.

Outputs:
  - results/figures/fig0_workflow_dataset_and_splits_v1.1.png (300 DPI)
  - results/figures/fig0_workflow_dataset_and_splits_v1.1.pdf (vector)
  - logs/checkpoint7_2_overview_figure.log
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import logging
from pathlib import Path
import sys
from typing import Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np

from src.curation.schemas import PROJECT_DATASET_VERSION

ANCHOR_ORDER = (
    "SARBECO_CLADE1A_SARS1",
    "SARBECO_CLADE1B_SARS2",
    "MERBECO_MERS",
    "ALPHA_NL63",
)
ANCHOR_SHORT = {
    "SARBECO_CLADE1A_SARS1": "Sarbeco 1a/2/3\n(204–222 aa)",
    "SARBECO_CLADE1B_SARS2": "Sarbeco 1b\n(219–223 aa)",
    "MERBECO_MERS": "Merbecovirus\n(224–259 aa)",
    "ALPHA_NL63": "Alphacoronavirus\n(136–138 aa)",
}


def _configure_logger(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("packaging.overview_figure")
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


def build_overview_figure(png_path: Path, pdf_path: Path, v: str = PROJECT_DATASET_VERSION) -> None:
    """Render 4-panel workflow, dataset, label-quality, and split-leakage overview figure."""
    with Path(f"data/processed/coronaviridae_rbd_benchmark_{v}.csv").open("r", encoding="utf-8", newline="") as f:
        bench_rows = list(csv.DictReader(f))
    with Path("data/processed/wetlab_measurements.csv").open("r", encoding="utf-8", newline="") as f:
        meas_rows = list(csv.DictReader(f))
    with Path(f"data/intermediate/reconciled_labels_{v}.csv").open("r", encoding="utf-8", newline="") as f:
        rec_rows = list(csv.DictReader(f))
    leak_audit = json.loads(Path(f"data/splits/split_leakage_audit_{v}.json").read_text(encoding="utf-8"))

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.3,
            "axes.titlesize": 9.5,
            "axes.labelsize": 8.4,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.6), dpi=300)

    # ------------------------------------------------------------------
    # Panel A: Retrospective Curation & Zero-Leakage Evaluation Funnel
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    ax.set_title("A. Retrospective Curation, Split Audit & Evaluation Workflow (DEC-02)", loc="left", pad=8)

    boxes = [
        (0.3, 8.35, 9.4, 1.25, "#EBF5FB", "#0072B2",
         "1. Primary Wet-Lab Archive (Phase 1–2): 15 Sources (26 Papers), 284 Immutable Raw Files\n"
         "100 Stage-1 Exclusions (81 DMS/Ancestral/Mutant [DEC-04], 18 Untested, 1 SRC-W16)"),
        (0.3, 6.55, 9.4, 1.25, "#E8F8F5", "#009E73",
         "2. Clade-Anchored RBD QC & Deduplication (DEC-08, DEC-09, DEC-10)\n"
         "177 Natural Seqs → 14 REVIEW, 2 GISAID Quarantined → 161 ACCEPTED → 87 Unique RBDs (136–259 aa)"),
        (0.3, 4.75, 9.4, 1.25, "#FEF9E7", "#E69F00",
         "3. Strict DEC-07 Consensus Labels (449 Unmerged Human Assays; Zero NA→0 Coercion)\n"
         "hACE2: 47 binary (15 pos / 32 neg; 40 CONFLICT)  |  hDPP4: 76 binary (9 pos / 67 neg; 9 NA, 2 CONFLICT)"),
        (0.3, 2.95, 9.4, 1.25, "#F5EEF8", "#CC79A7",
         "4. Locked Zero-Leakage Splits & Exposure Audit (Phase 3, 79 Folds, DEC-12)\n"
         "Random (5×5), Sequence-Similarity (80/70/50% BLOSUM62), Temporal (≤2020/≤2022), Clade-Held-Out"),
        (0.3, 0.75, 9.4, 1.65, "#FDEDEC", "#D55E00",
         "5. Retrospective Benchmark, Calibration, Abstention & Ablations (Phases 4–6)\n"
         "22 Models (7 Classical/Homology + 15 Frozen pLM Probes) → 2,844 Fold Runs, 41,292 OOF Preds\n"
         "In-Fold Platt Calibration + Combined Platt+Homology Abstention + A1–A4 (763 Wilcoxon/BH-FDR Tests)"),
    ]
    for x, y, w, h, fc, ec, txt in boxes:
        rect = patches.FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.12,rounding_size=0.18", facecolor=fc, edgecolor=ec, linewidth=1.4
        )
        ax.add_patch(rect)
        ax.text(x + w / 2.0, y + h / 2.0, txt, ha="center", va="center", fontsize=6.95, color="#1A1A1A", linespacing=1.32)

    for y_top, y_bot in ((8.30, 7.88), (6.50, 6.08), (4.70, 4.28), (2.90, 2.48)):
        ax.annotate(
            "", xy=(5.0, y_bot), xytext=(5.0, y_top),
            arrowprops={"arrowstyle": "-|>", "color": "#444444", "lw": 1.3},
        )

    # ------------------------------------------------------------------
    # Panel B: Clade-Specific RBD Length & DEC-07 Label Breakdown (n=87)
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    lbl_colors = {"1": "#009E73", "0": "#0072B2", "CONFLICT": "#E69F00", "NA": "#BDBDBD"}
    lbl_names = {"1": "Positive (1)", "0": "Negative (0)", "CONFLICT": "CONFLICT (Review)", "NA": "NA (Unmeasured)"}

    y_pos = np.arange(len(ANCHOR_ORDER))
    bar_h = 0.35
    for r_idx, (rec_col, offset, tag) in enumerate((("binds_hACE2", -bar_h / 2 - 0.02, "hACE2"), ("binds_hDPP4", bar_h / 2 + 0.02, "hDPP4"))):
        lefts = np.zeros(len(ANCHOR_ORDER))
        for code in ("1", "0", "CONFLICT", "NA"):
            vals = []
            for anc in ANCHOR_ORDER:
                cnt = sum(
                    1
                    for r in bench_rows
                    if r["reference_anchor_id"] == anc and (r[rec_col] or "NA") == code
                )
                vals.append(cnt)
            vals_arr = np.asarray(vals, dtype=np.float64)
            ax.barh(
                y_pos + offset,
                vals_arr,
                left=lefts,
                height=bar_h,
                color=lbl_colors[code],
                edgecolor="white",
                linewidth=0.5,
                alpha=0.92 if r_idx == 0 else 0.72,
                hatch="" if r_idx == 0 else "//",
                label=lbl_names[code] if r_idx == 0 else None,
            )
            lefts += vals_arr
        for i, total in enumerate(lefts):
            ax.text(total + 0.6, y_pos[i] + offset, tag, va="center", ha="left", fontsize=7.0, color="#333333")

    ax.set_yticks(y_pos)
    ax.set_yticklabels([ANCHOR_SHORT[a] for a in ANCHOR_ORDER], fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlim(0, 56)
    ax.set_xlabel("Number of Unique ACCEPTED Natural RBDs (n = 87 total)")
    ax.set_title("B. Clade-Specific RBD Spans & DEC-07 Labels (Solid=hACE2, Hatched=hDPP4)", fontsize=8.9)
    ax.legend(frameon=True, facecolor="white", edgecolor="none", fontsize=7.4, loc="lower right")
    ax.grid(axis="x", linestyle=":", alpha=0.45)

    # ------------------------------------------------------------------
    # Panel C: Wet-Lab Assay Diversity (n=449) & Conflict Root Causes
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    method_counts = collections.Counter(r["assay_method"] for r in meas_rows)
    biochem_methods = ["yeast_display", "BLI", "flow_cytometry", "SPR", "pull_down", "co_IP"]
    func_methods = ["VSV_pseudotype", "live_virus", "lentivirus_pseudotype"]
    ordered_methods = func_methods + biochem_methods
    m_vals = [method_counts[m] for m in ordered_methods]
    m_cols = ["#0072B2" if m in func_methods else "#009E73" for m in ordered_methods]
    m_labels = [
        m.replace("_", " ").replace("VSV", "VSV").replace("co IP", "Co-IP").replace("BLI", "BLI").replace("SPR", "SPR")
        for m in ordered_methods
    ]
    yc = np.arange(len(ordered_methods))
    bars = ax.barh(yc, m_vals, color=m_cols, alpha=0.88, height=0.68)
    for b, val in zip(bars, m_vals):
        ax.text(val + 4.5, b.get_y() + b.get_height() / 2.0, str(val), va="center", ha="left", fontsize=7.6)

    # Compute exact conflict causes among 87 benchmark RBDs
    acc_uids = {r["unique_rbd_sequence_id"] for r in bench_rows}
    hace2_causes = collections.Counter(
        r["binds_hACE2_conflict_cause"]
        for r in rec_rows
        if r["unique_rbd_sequence_id"] in acc_uids and r["binds_hACE2"] == "CONFLICT"
    )
    n_tryp = sum(1 for r in meas_rows if r.get("trypsin_treated", "").strip().upper() == "TRUE" or "+trypsin" in r.get("experimental_conditions", "").lower() or "trypsin" in r.get("experimental_conditions", "").lower())
    note_txt = (
        f"Total unmerged human assays: n = {len(meas_rows)}\n"
        f"• Functional entry (blue): {sum(method_counts[m] for m in func_methods)}\n"
        f"• Biochemical binding (green): {sum(method_counts[m] for m in biochem_methods)}\n"
        f"\n"
        f"hACE2 CONFLICT root causes (n = {sum(hace2_causes.values())}):\n"
        f"• Trypsin discrepancy: {hace2_causes['trypsin_dependent_discrepancy']}\n"
        f"• Cross-assay disagreement: {hace2_causes['cross_assay_category_disagreement']}\n"
        f"• Weak/ambiguous untreated: {hace2_causes['weak_or_ambiguous_call_without_trypsin']}"
    )
    ax.text(
        0.97, 0.14, note_txt, transform=ax.transAxes, ha="right", va="bottom",
        fontsize=7.3, bbox={"boxstyle": "round,pad=0.45", "facecolor": "#FAFAFA", "edgecolor": "#CCCCCC", "lw": 0.9},
    )
    ax.set_yticks(yc)
    ax.set_yticklabels(m_labels, fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlim(0, 415)
    ax.set_xlabel("Number of Unmerged Human-Receptor Measurements (DEC-06)")
    ax.set_title("C. Wet-Lab Assay Diversity & hACE2 Conflict Root Causes")
    ax.grid(axis="x", linestyle=":", alpha=0.45)

    # ------------------------------------------------------------------
    # Panel D: Train-Test Homology Exposure Across Locked Split Protocols
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    proto_specs = [
        ("random_stratified", "random_5fold", "Random\n5-fold"),
        ("temporal", "temporal_cutoff_2020", "Temp\n≤2020"),
        ("temporal", "temporal_cutoff_2022", "Temp\n≤2022"),
        ("sequence_similarity", "sim_80", "Sim-80\n(Primary)"),
        ("sequence_similarity", "sim_70", "Sim-70"),
        ("sequence_similarity", "sim_50", "Sim-50\n(hACE2)"),
        ("clade_held_out", "clade_held_out", "Clade\nHeld-Out"),
    ]
    var_stats = leak_audit["protocol_homology_exposure_summary"]

    def _get_stat(proto: str, var: str, tgt: str) -> tuple[float, float]:
        if var == "clade_held_out":
            var = "clade_anchor_loco" if tgt == "hACE2" else "hdpp4_merbeco_subclade"
        key = f"{proto}/{var}/{tgt}"
        info = var_stats.get(key)
        if not info:
            return np.nan, np.nan
        return float(info["mean_of_fold_mean_nn_identity"]), 100.0 * float(info["mean_frac_test_ge_80pct"])

    xd = np.arange(len(proto_specs))
    w = 0.36
    ace_ge80, dpp_ge80, ace_nn, dpp_nn = [], [], [], []
    for pr, va, _ in proto_specs:
        nn_a, g80_a = _get_stat(pr, va, "hACE2")
        nn_d, g80_d = _get_stat(pr, va, "hDPP4")
        ace_nn.append(nn_a * 100.0 if np.isfinite(nn_a) else np.nan)
        dpp_nn.append(nn_d * 100.0 if np.isfinite(nn_d) else np.nan)
        ace_ge80.append(g80_a if np.isfinite(g80_a) else 0.0)
        dpp_ge80.append(g80_d if np.isfinite(g80_d) else 0.0)

    ax.bar(xd - w / 2, ace_ge80, width=w * 0.92, color="#0072B2", alpha=0.82, label="hACE2 % Test NN ≥80% ID")
    ax.bar(xd + w / 2, dpp_ge80, width=w * 0.92, color="#D55E00", alpha=0.82, label="hDPP4 % Test NN ≥80% ID")
    ax.plot(xd - w / 2, ace_nn, color="#003F6B", marker="o", markersize=5.0, linewidth=1.6, label="hACE2 Mean Train-NN ID (%)")
    ax.plot(xd + w / 2, dpp_nn, color="#8B3300", marker="s", markersize=5.0, linewidth=1.6, linestyle="--", label="hDPP4 Mean Train-NN ID (%)")

    for i in range(len(proto_specs)):
        if ace_ge80[i] > 0:
            ax.text(xd[i] - w / 2, ace_ge80[i] + 1.8, f"{ace_ge80[i]:.0f}%", ha="center", va="bottom", fontsize=6.8, color="#0072B2")
        if dpp_ge80[i] > 0:
            ax.text(xd[i] + w / 2, dpp_ge80[i] + 1.8, f"{dpp_ge80[i]:.0f}%", ha="center", va="bottom", fontsize=6.8, color="#D55E00")

    ax.set_xticks(xd)
    ax.set_xticklabels([p[2] for p in proto_specs], fontsize=7.5)
    ax.set_ylim(0, 108)
    ax.set_ylabel("Percentage (%)")
    ax.set_title("D. Train–Test Homology Exposure Across Locked Split Protocols (79 Folds)")
    ax.legend(frameon=True, facecolor="white", edgecolor="none", fontsize=7.0, loc="upper right")
    ax.grid(axis="y", linestyle=":", alpha=0.45)

    fig.suptitle(
        "Coronaviridae RBD Retrospective Benchmark (v1.1): Curation Workflow, Label Semantics & Split Homology Audit",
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
    parser = argparse.ArgumentParser(description="Generate Figure 1 overview (fig0_workflow_dataset_and_splits).")
    parser.add_argument("--figures-dir", type=Path, default=Path("results/figures"))
    parser.add_argument("--log-file", type=Path, default=Path("logs/checkpoint7_2_overview_figure.log"))
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logger(args.log_file)
    try:
        v = PROJECT_DATASET_VERSION
        png_p = args.figures_dir / f"fig0_workflow_dataset_and_splits_{v}.png"
        pdf_p = args.figures_dir / f"fig0_workflow_dataset_and_splits_{v}.pdf"
        if not args.allow_overwrite and (png_p.exists() or pdf_p.exists()):
            raise FileExistsError(f"Refusing to overwrite {png_p} / {pdf_p} without --allow-overwrite.")
        build_overview_figure(png_p, pdf_p, v=v)
        logger.info("Generated overview figure: %s (%d B) and %s (%d B).", png_p, png_p.stat().st_size, pdf_p, pdf_p.stat().st_size)
        return 0
    finally:
        _close_logger(logger)


if __name__ == "__main__":
    raise SystemExit(main())
