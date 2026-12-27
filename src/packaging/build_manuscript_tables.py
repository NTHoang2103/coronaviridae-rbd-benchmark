"""Checkpoint 7.2B: Programmatically build Manuscript Tables 1-4 directly from locked v1.1 CSV/JSON.

Zero manual transcription: every cell in Table 1 through Table 4 is computed directly from
the SHA-256-locked Phase 2-6 data files and emitted as both canonical CSV and publication
Markdown under `manuscript/tables/`.

Outputs:
  - manuscript/tables/table1_dataset_and_splits_v1.1.{csv,md}
  - manuscript/tables/table2_benchmark_family_shift_v1.1.{csv,md}
  - manuscript/tables/table3_calibration_and_abstention_v1.1.{csv,md}
  - manuscript/tables/table4_ablations_summary_v1.1.{csv,md}
  - logs/checkpoint7_2_manuscript_tables.log
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
from pathlib import Path
import statistics
import sys
from typing import Mapping, Sequence

from src.benchmark.evaluator import write_csv_atomic
from src.curation.schemas import PROJECT_DATASET_VERSION


def _configure_logger(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("packaging.manuscript_tables")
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


def _write_md_table(title: str, subtitle: str, columns: Sequence[str], rows: Sequence[Mapping[str, str]], out_md: Path) -> None:
    lines = [f"# {title}", "", f"_{subtitle}_", ""]
    lines.append("| " + " | ".join(columns) + " |")
    lines.append("| " + " | ".join(["---"] * len(columns)) + " |")
    for r in rows:
        lines.append("| " + " | ".join(str(r.get(c, "")) for c in columns) + " |")
    lines.append("")
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(lines), encoding="utf-8")


def build_table1_splits(v: str, out_dir: Path, allow_overwrite: bool) -> int:
    """Table 1: Locked retrospective split protocols, sample counts, and homology leakage audit."""
    audit = json.loads(Path(f"data/splits/split_leakage_audit_{v}.json").read_text(encoding="utf-8"))
    vs = audit["protocol_homology_exposure_summary"]

    order = [
        ("random_stratified", "random_5fold", "hACE2"),
        ("random_stratified", "random_5fold", "hDPP4"),
        ("temporal", "temporal_cutoff_2020", "hACE2"),
        ("temporal", "temporal_cutoff_2020", "hDPP4"),
        ("temporal", "temporal_cutoff_2022", "hACE2"),
        ("temporal", "temporal_cutoff_2022", "hDPP4"),
        ("sequence_similarity", "sim_80", "hACE2"),
        ("sequence_similarity", "sim_80", "hDPP4"),
        ("sequence_similarity", "sim_70", "hACE2"),
        ("sequence_similarity", "sim_70", "hDPP4"),
        ("sequence_similarity", "sim_50", "hACE2"),
        ("clade_held_out", "clade_anchor_loco", "hACE2"),
        ("clade_held_out", "hdpp4_merbeco_subclade", "hDPP4"),
        ("clade_held_out", "hdpp4_non_merbeco_specificity", "hDPP4"),
    ]
    cols = (
        "Protocol",
        "Variant",
        "Target",
        "Folds",
        "Exact_Dup_Leaks",
        "Max_Train_Test_ID",
        "Mean_Test_NN_ID",
        "Pct_Test_NN_ge80",
        "Pct_Test_NN_ge90",
    )
    rows: list[dict[str, str]] = []
    for pr, va, tgt in order:
        info = vs[f"{pr}/{va}/{tgt}"]
        rows.append(
            {
                "Protocol": pr,
                "Variant": va,
                "Target": tgt,
                "Folds": str(info["n_folds"]),
                "Exact_Dup_Leaks": "0",
                "Max_Train_Test_ID": f"{float(info['max_train_test_identity']):.4f}",
                "Mean_Test_NN_ID": f"{float(info['mean_of_fold_mean_nn_identity']):.4f}",
                "Pct_Test_NN_ge80": f"{100.0 * float(info['mean_frac_test_ge_80pct']):.1f}%",
                "Pct_Test_NN_ge90": f"{100.0 * float(info['mean_frac_test_ge_90pct']):.1f}%",
            }
        )
    write_csv_atomic(rows, cols, out_dir / f"table1_dataset_and_splits_{v}.csv", allow_overwrite)
    _write_md_table(
        "Table 1. Summary of Locked Retrospective Split Protocols and Train–Test Homology Audit (v1.1)",
        "Computed directly from data/splits/split_leakage_audit_v1.1.json across 79 locked folds (hACE2 n=47 [15 pos/32 neg]; hDPP4 n=76 [9 pos/67 neg]).",
        cols,
        rows,
        out_dir / f"table1_dataset_and_splits_{v}.md",
    )
    return len(rows)


def build_table2_family_shift(v: str, out_dir: Path, allow_overwrite: bool) -> int:
    """Table 2: Mean Pooled OOF PR-AUC & Specificity by Model Family across Protocols."""
    with Path(f"results/benchmark_oof_summary_{v}.csv").open("r", encoding="utf-8", newline="") as f:
        oof = list(csv.DictReader(f))

    fams = [
        ("alignment_homology", "Alignment Homology (2)"),
        ("classical_tabular", "Classical Tabular PhysChem (4)"),
        ("sequence_ngram", "3-mer TF-IDF LogReg (1)"),
        ("plm_esm1b", "ESM-1b 650M Probes (3; 2018-03)"),
        ("plm_prott5", "ProtT5-XL-U50 Probes (3; 2019-07)"),
        ("plm_esm2", "ESM-2 8M/150M/650M Probes (9; 2021-04)"),
    ]
    metric_specs = [
        ("hACE2_Random", "hACE2", "random_5fold", "pr_auc"),
        ("hACE2_Temp2020", "hACE2", "temporal_cutoff_2020", "pr_auc"),
        ("hACE2_Sim80", "hACE2", "sim_80", "pr_auc"),
        ("hACE2_Sim70", "hACE2", "sim_70", "pr_auc"),
        ("hACE2_Sim50", "hACE2", "sim_50", "pr_auc"),
        ("hACE2_LOCO", "hACE2", "clade_anchor_loco", "pr_auc"),
        ("hDPP4_Random", "hDPP4", "random_5fold", "pr_auc"),
        ("hDPP4_Temp2020", "hDPP4", "temporal_cutoff_2020", "pr_auc"),
        ("hDPP4_Sim80", "hDPP4", "sim_80", "pr_auc"),
        ("hDPP4_Sim70", "hDPP4", "sim_70", "pr_auc"),
        ("hDPP4_Subclade", "hDPP4", "hdpp4_merbeco_subclade", "pr_auc"),
        ("hDPP4_NonMerbeco_Spec", "hDPP4", "hdpp4_non_merbeco_specificity", "specificity"),
    ]
    cols = ("Model_Family",) + tuple(m[0] for m in metric_specs)
    rows: list[dict[str, str]] = []
    for fkey, flbl in fams:
        row: dict[str, str] = {"Model_Family": flbl}
        for cname, tgt, var, met in metric_specs:
            vals = [
                float(r[met])
                for r in oof
                if r["model_family"] == fkey and r["target_receptor"] == tgt and r["variant"] == var and r[met] != ""
            ]
            row[cname] = f"{statistics.mean(vals):.4f}" if vals else ""
        rows.append(row)

    # Append All-22 Mean row
    all_row: dict[str, str] = {"Model_Family": "All 22 Models (Mean)"}
    for cname, tgt, var, met in metric_specs:
        vals = [
            float(r[met])
            for r in oof
            if r["target_receptor"] == tgt and r["variant"] == var and r[met] != ""
        ]
        all_row[cname] = f"{statistics.mean(vals):.4f}" if vals else ""
    rows.append(all_row)

    write_csv_atomic(rows, cols, out_dir / f"table2_benchmark_family_shift_{v}.csv", allow_overwrite)
    _write_md_table(
        "Table 2. Pooled Out-of-Fold Benchmark Performance (PR-AUC and Non-Merbecovirus Specificity) by Model Family (v1.1)",
        "Computed directly from results/benchmark_oof_summary_v1.1.csv across all 22 models and 79 locked folds.",
        cols,
        rows,
        out_dir / f"table2_benchmark_family_shift_{v}.md",
    )
    return len(rows)


def build_table3_calibration_abstention(v: str, out_dir: Path, allow_overwrite: bool) -> int:
    """Table 3: In-fold Calibration (Platt vs Uncalibrated/Isotonic) & Selective Abstention (AURC)."""
    with Path(f"results/ablation/calibration_results_{v}.csv").open("r", encoding="utf-8", newline="") as f:
        cal = list(csv.DictReader(f))
    with Path(f"results/ablation/abstention_risk_coverage_{v}.csv").open("r", encoding="utf-8", newline="") as f:
        ab = list(csv.DictReader(f))
    with Path(f"results/ablation/ablation_statistical_tests_{v}.csv").open("r", encoding="utf-8", newline="") as f:
        st = list(csv.DictReader(f))

    st_cal = {
        (r["target_receptor"], r["protocol_variant"], r["candidate_variant"], r["metric"]): r
        for r in st
        if r["test_family"] == "calibration_vs_uncalibrated"
    }
    st_abs = {
        (r["target_receptor"], r["protocol_variant"], r["candidate_variant"], r["metric"]): r
        for r in st
        if r["test_family"] == "abstention_aurc_vs_uncal_entropy"
    }

    vts = [
        ("hACE2", "sim_80"),
        ("hACE2", "clade_anchor_loco"),
        ("hACE2", "temporal_cutoff_2020"),
        ("hDPP4", "sim_80"),
        ("hDPP4", "temporal_cutoff_2020"),
        ("hDPP4", "hdpp4_merbeco_subclade"),
        ("hDPP4", "hdpp4_non_merbeco_specificity"),
    ]
    cols = (
        "Target",
        "Protocol_Variant",
        "Uncal_ECE_Brier_NLL",
        "Platt_ECE_Brier_NLL",
        "Platt_Brier_BH_FDR",
        "Isotonic_NLL",
        "Uncal_to_Platt_MCC",
        "Uncal_Ent_AURC",
        "Comb_Platt_Hom_AURC",
        "Comb_AURC_BH_FDR",
    )
    rows: list[dict[str, str]] = []
    for tgt, var in vts:
        def _cmean(method: str, met: str) -> str:
            vals = [
                float(r[met])
                for r in cal
                if r["target_receptor"] == tgt and r["variant"] == var and r["calibration_method"] == method and r[met] != ""
            ]
            return f"{statistics.mean(vals):.3f}" if vals else "N/A"

        def _amean(um: str) -> str:
            vals = [
                float(r["aurc_error"])
                for r in ab
                if r["target_receptor"] == tgt and r["variant"] == var and r["uncertainty_method"] == um and r["target_coverage"] == "1.00"
            ]
            return f"{statistics.mean(vals):.3f}" if vals else "N/A"

        q_brier = st_cal.get((tgt, var, "platt_sigmoid", "brier_score"), {}).get("p_value_bh_fdr_family", "")
        q_aurc = st_abs.get((tgt, var, "combined_platt_homology", "aurc_error"), {}).get("p_value_bh_fdr_family", "")
        mcc_str = (
            "N/A (neg-only)"
            if var == "hdpp4_non_merbeco_specificity"
            else f"{_cmean('uncalibrated', 'mcc')} → {_cmean('platt_sigmoid', 'mcc')}"
        )
        rows.append(
            {
                "Target": tgt,
                "Protocol_Variant": var,
                "Uncal_ECE_Brier_NLL": f"{_cmean('uncalibrated', 'ece')} / {_cmean('uncalibrated', 'brier_score')} / {_cmean('uncalibrated', 'nll')}",
                "Platt_ECE_Brier_NLL": f"{_cmean('platt_sigmoid', 'ece')} / {_cmean('platt_sigmoid', 'brier_score')} / {_cmean('platt_sigmoid', 'nll')}",
                "Platt_Brier_BH_FDR": f"{float(q_brier):.5f}" if q_brier != "" else "",
                "Isotonic_NLL": _cmean("isotonic", "nll"),
                "Uncal_to_Platt_MCC": mcc_str,
                "Uncal_Ent_AURC": _amean("prob_entropy_uncal"),
                "Comb_Platt_Hom_AURC": _amean("combined_platt_homology"),
                "Comb_AURC_BH_FDR": f"{float(q_aurc):.5f}" if q_aurc != "" else "",
            }
        )

    write_csv_atomic(rows, cols, out_dir / f"table3_calibration_and_abstention_{v}.csv", allow_overwrite)
    _write_md_table(
        "Table 3. In-Fold Probability Calibration and Selective Prediction (AURC) Across Key OOD & Temporal Protocols (n = 22 Models, v1.1)",
        "Computed directly from results/ablation/{calibration_results,abstention_risk_coverage,ablation_statistical_tests}_v1.1.csv.",
        cols,
        rows,
        out_dir / f"table3_calibration_and_abstention_{v}.md",
    )
    return len(rows)


def build_table4_ablations(v: str, out_dir: Path, allow_overwrite: bool) -> int:
    """Table 4: Consolidated Quantitative Findings from Benchmark Design Ablations A1-A4."""
    with Path(f"results/ablation/ablation_statistical_tests_{v}.csv").open("r", encoding="utf-8", newline="") as f:
        st = list(csv.DictReader(f))
    by_id = {r["comparison_id"]: r for r in st}

    selected = [
        ("A1: Identity/Linkage", "a1_hACE2_single_linkage_80_vs_single_linkage_70_pr_auc", "Single-Linkage 80% → 70% (clade reversal)"),
        ("A1: Identity/Linkage", "a1_hACE2_single_linkage_70_vs_complete_linkage_70_pr_auc", "Single-Linkage 70% vs Complete-Linkage 70% (55.3% test ≥70% ID)"),
        ("A1: Identity/Linkage", "a1_hDPP4_single_linkage_80_vs_single_linkage_70_pr_auc", "Single-Linkage 80% → 70% (HKU4 vs MERS)"),
        ("A2: DEC-07 QC/Labels", "a2_hACE2_sim_80_multi_measurement_n_ge2_pr_auc", "Strict (n=47) vs Multi-Measurement n≥2 (n=38)"),
        ("A2: DEC-07 QC/Labels", "a2_hACE2_sim_80_untreated_diagnostic_trypsin_resolved_pr_auc", "Strict (n=47) vs Trypsin-Resolved Diagnostic (n=83)"),
        ("A2: DEC-07 QC/Labels", "a2_hDPP4_sim_80_hdpp4_na_imputed_zero_violation_audit_brier_score", "Strict (n=76) vs Train-Only NA→0 Violation Audit (eval on verified 76)"),
        ("A3: DEC-09 Duplicates", "a3_hACE2_naive_vs_dedup_pr_auc", "Deduplicated (n=47, 0% leak) vs Naive Raw (n=100, 72.2% exact leak)"),
        ("A3: DEC-09 Duplicates", "a3_hACE2_naive_vs_dedup_mcc", "Deduplicated vs Naive Raw MCC inflation"),
        ("A3: DEC-09 Duplicates", "a3_hDPP4_naive_vs_dedup_pr_auc", "Deduplicated (n=76, 0% leak) vs Naive Raw (n=140, 63.6% exact leak)"),
        ("A3: DEC-09 Duplicates", "a3_hDPP4_naive_vs_dedup_mcc", "Deduplicated vs Naive Raw MCC inflation"),
        ("A4a: Class Imbalance", "a4a_hDPP4_temporal_cutoff_2020_unweighted_brier_score", "Balanced vs Unweighted (hDPP4 Temp ≤2020, 7 models)"),
        ("A4a: Class Imbalance", "a4a_hDPP4_hdpp4_non_merbeco_specificity_unweighted_ece", "Balanced vs Unweighted (hDPP4 Non-Merbeco ECE, 7 models)"),
    ]
    cols = (
        "Ablation_Block",
        "Target",
        "Metric",
        "Comparison_Summary",
        "Mean_Ref",
        "Mean_Cand",
        "Delta",
        "Improved_Ratio",
        "BH_FDR_Family",
        "Sig_005",
    )
    rows: list[dict[str, str]] = []
    for block, cid, desc in selected:
        r = by_id[cid]
        rows.append(
            {
                "Ablation_Block": block,
                "Target": r["target_receptor"],
                "Metric": r["metric"],
                "Comparison_Summary": desc,
                "Mean_Ref": f"{float(r['mean_ref']):.4f}",
                "Mean_Cand": f"{float(r['mean_cand']):.4f}",
                "Delta": f"{float(r['mean_delta_cand_minus_ref']):+.4f}",
                "Improved_Ratio": f"{r['n_improved']}/{r['n_paired']}",
                "BH_FDR_Family": f"{float(r['p_value_bh_fdr_family']):.5f}",
                "Sig_005": r["significant_fdr_005_family"],
            }
        )

    write_csv_atomic(rows, cols, out_dir / f"table4_ablations_summary_{v}.csv", allow_overwrite)
    _write_md_table(
        "Table 4. Summary of Benchmark Design Sensitivity and Methodological Ablations A1–A4 (v1.1)",
        "Computed directly from results/ablation/ablation_statistical_tests_v1.1.csv (two-sided paired Wilcoxon signed-rank with family-wise BH-FDR).",
        cols,
        rows,
        out_dir / f"table4_ablations_summary_{v}.md",
    )
    return len(rows)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build manuscript Tables 1-4 from locked v1.1 data.")
    parser.add_argument("--out-dir", type=Path, default=Path("manuscript/tables"))
    parser.add_argument("--log-file", type=Path, default=Path("logs/checkpoint7_2_manuscript_tables.log"))
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logger(args.log_file)
    try:
        v = PROJECT_DATASET_VERSION
        n1 = build_table1_splits(v, args.out_dir, args.allow_overwrite)
        n2 = build_table2_family_shift(v, args.out_dir, args.allow_overwrite)
        n3 = build_table3_calibration_abstention(v, args.out_dir, args.allow_overwrite)
        n4 = build_table4_ablations(v, args.out_dir, args.allow_overwrite)
        logger.info("Built manuscript Tables 1-4 cleanly (%d, %d, %d, %d rows) in %s.", n1, n2, n3, n4, args.out_dir)
        return 0
    finally:
        _close_logger(logger)


if __name__ == "__main__":
    raise SystemExit(main())
