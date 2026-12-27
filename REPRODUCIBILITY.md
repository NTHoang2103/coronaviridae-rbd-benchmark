# Reproducibility Guide — Coronaviridae RBD Retrospective Benchmark (`v1.1`)

This document provides exact, deterministic commands to reproduce every dataset split, benchmark table, statistical test, ablation study, manuscript table (`Table 1`–`Table 4`), and publication figure (`Fig 0`–`Fig 6`) in this study.

---

## 1. Computational Environment

- **Pinned Reference Environment:** Python `3.11.4`, `numpy==2.2.6`, `pandas==2.3.3`, `scipy==1.16.3`, `scikit-learn==1.7.2`, `xgboost==3.1.2`, `biopython==1.88`, `matplotlib==3.10.7`, `PyYAML==6.0.3`, `openpyxl==3.1.5`, `requests==2.32.5`.
- **Installation (CPU — sufficient for Phases 3–7 using locked `data/embeddings/*_v1.1.npz`):**
  ```bash
  pip install -r environment/requirements-core.txt
  ```
- **Optional Full Installation (only needed to re-extract pLM embeddings from HuggingFace Hub):**
  ```bash
  pip install -r environment/requirements-plm.txt
  ```
- **Deterministic BLAS Thread Pinning (recommended before running multi-worker Python scripts):**
  - **Windows PowerShell:**
    ```powershell
    $env:OMP_NUM_THREADS="1"; $env:OPENBLAS_NUM_THREADS="1"; $env:MKL_NUM_THREADS="1"; $env:NUMEXPR_NUM_THREADS="1"; $env:PYTHONIOENCODING="utf-8"
    ```
  - **Linux / macOS (bash):**
    ```bash
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONIOENCODING=utf-8
    ```

---

## 2. Two Reproduction Entry Points (`DEC-10`)

Because `160/284` raw literature archive files under `data/raw/` carry non-redistributable publisher or `CC BY-NC-ND 4.0` licenses (`DEC-10`), public repository releases provide two transparent reproduction tracks:

### Track A — Full Downstream Reproduction from Shareable Curated Benchmark `v1.1` (Recommended; No Restricted Files, CPU Only)

Reproduces **Phases 3, 4, 5, 6, and 7** (all 79 splits, all 22 models, all statistical tests, all calibration/abstention/ablation tables, all manuscript tables, and all 7 publication figures) directly from `data/processed/coronaviridae_rbd_benchmark_v1.1.csv`, `data/processed/duplicate_mapping.csv`, `data/intermediate/reconciled_labels_v1.1.csv`, and `data/embeddings/*_v1.1.npz`:

```bash
# Phase 3: Global BLOSUM62 identity matrix, clusters, 79 locked splits & zero-leakage audit
python -m src.splits.sequence_similarity --allow-overwrite
python -m src.splits.build_splits --allow-overwrite
python -m src.splits.audit_splits --allow-overwrite
# Optional live REST query for reference-database publication dates (requires internet):
# python -m src.splits.audit_exposure_proxy --allow-overwrite

# Phase 4: 7 classical/homology baselines + 15 frozen pLM probes + consolidated OOF & DEC-07 strata
python -m src.benchmark.run_baselines --allow-overwrite
# Optional re-extraction of safetensors pLM embeddings (requires requirements-plm.txt + HF Hub):
# python -m src.benchmark.extract_plm_embeddings --skip-existing
python -m src.benchmark.run_plm_benchmark --allow-overwrite
python -m src.benchmark.consolidate_results --allow-overwrite

# Phase 5: Protocol-shift Wilcoxon/BH-FDR tests, DEC-12 exposure correlations & Figs 1-4
python -m src.analysis.error_and_reliability --allow-overwrite
python -m src.analysis.generate_figures --allow-overwrite

# Phase 6: In-fold calibration, selective abstention, ablations A1-A4, ablation_results.csv & Figs 5-6
python -m src.ablation.calibration --workers 3 --allow-overwrite
python -m src.ablation.uncertainty_abstention --allow-overwrite
python -m src.ablation.sensitivity_and_ablations --allow-overwrite
python -m src.ablation.consolidate_and_plot --allow-overwrite

# Phase 7: Overview figure (Fig 0), auto-generated manuscript tables (Table 1-4) & release audit
python -m src.packaging.generate_overview_figure --allow-overwrite
python -m src.packaging.build_manuscript_tables --allow-overwrite
python -m src.packaging.verify_release_package --allow-overwrite
```

### Track B — Full End-to-End Curation from Primary Sources (Phase 2)

To rebuild `data/processed/coronaviridae_rbd_benchmark_v1.1.{csv,fasta}` from scratch, first retrieve the primary open-access and publisher files listed by DOI/PMID/URL and SHA-256 in `data/processed/source_manifest.csv` into `data/raw/` (`src/curation/fetch_raw_sources.py` automates public NCBI/UniProt/PDB/GitHub downloads; publisher supplements with `redistribution_allowed=FALSE` must be obtained directly from their publishers), then run:

```bash
python -m src.curation.extract_sources --dataset-version v1.1 --allow-overwrite
python -m src.curation.validate_coordinates --dataset-version v1.1 --allow-overwrite
python -m src.curation.validate_records --dataset-version v1.1 --allow-overwrite
python -m src.curation.reconcile_measurements --dataset-version v1.1 --allow-overwrite
python -m src.curation.build_curated_dataset --dataset-version v1.1 --allow-overwrite
```

---

## 3. Mapping Every Manuscript Figure & Table to Its Exact Generating Script

| Manuscript Item | Artifact Path | Generating Command | Verified SHA-256 Manifest |
|---|---|---|---|
| **Figure 1** (Overview: Workflow, Dataset, Labels & Splits) | `results/figures/fig0_workflow_dataset_and_splits_v1.1.{png,pdf}` | `python -m src.packaging.generate_overview_figure --allow-overwrite` | `results/release_package_manifest_v1.1.json` |
| **Figure 2** (Protocol-Shift Heatmap, 22 Models) | `results/figures/fig1_protocol_shift_heatmap_v1.1.{png,pdf}` | `python -m src.analysis.generate_figures --allow-overwrite` | `results/figures/figures_manifest_v1.1.json` |
| **Figure 3** (Homology & `DEC-12` Exposure Proxy) | `results/figures/fig2_homology_and_exposure_reliability_v1.1.{png,pdf}` | `python -m src.analysis.generate_figures --allow-overwrite` | `results/figures/figures_manifest_v1.1.json` |
| **Figure 4** (Descriptive PCA & t-SNE Embeddings) | `results/figures/fig3_embedding_tsne_pca_descriptive_v1.1.{png,pdf}` | `python -m src.analysis.generate_figures --allow-overwrite` | `results/figures/figures_manifest_v1.1.json` |
| **Figure 5** (Error Stratification, ECE Gap & Hard Cases) | `results/figures/fig4_error_stratification_and_calibration_v1.1.{png,pdf}` | `python -m src.analysis.generate_figures --allow-overwrite` | `results/figures/figures_manifest_v1.1.json` |
| **Figure 6** (In-Fold Calibration & Selective Abstention) | `results/figures/fig5_calibration_and_abstention_v1.1.{png,pdf}` | `python -m src.ablation.consolidate_and_plot --allow-overwrite` | `results/ablation/phase6_ablation_manifest_v1.1.json` |
| **Figure 7** (Benchmark Sensitivity & Ablations A1–A4) | `results/figures/fig6_sensitivity_and_ablations_v1.1.{png,pdf}` | `python -m src.ablation.consolidate_and_plot --allow-overwrite` | `results/ablation/phase6_ablation_manifest_v1.1.json` |
| **Tables 1–4** (Dataset/Splits, Family Shift, Calibration/Abstention, A1–A4) | `manuscript/tables/table{1..4}_*.{csv,md}` | `python -m src.packaging.build_manuscript_tables --allow-overwrite` | `results/release_package_manifest_v1.1.json` |

---

## 4. Automated Verification Suite

- **Full verification (local workspace with `data/raw/` present):**
  ```bash
  python -m unittest discover -s tests -t . -v
  ```
- **Public release verification (without `data/raw/`):**
  ```bash
  python -m src.packaging.verify_release_package
  python -m unittest discover -s tests/packaging -v
  ```
