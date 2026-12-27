# Supplementary Information — Retrospective Audit of *Coronaviridae* Spike RBD–Human Receptor Benchmarks (`v1.1`)

- **Linked Manuscript:** [manuscript_final_v1.md](manuscript_final_v1.md) (`v1.1`, Phase 8 submission-ready revision; supersedes Phase 7 draft [manuscript_v1.md](manuscript_v1.md), locked to dataset & pipeline `v1.1`)
- **Linked Bibliography:** [references.bib](references.bib) (`49` CrossRef/proceedings-verified references, 100% cited 1-to-1)
- **Governing Decisions:** `DEC-01`–`DEC-12` (`docs/decisions_log.md` `v1.9`+, Gate 1–4 Approved)

---

## S1. Catalogue of Supplementary Tables and Data Artifacts

All supplementary tables are cryptographically checksummed in `results/release_package_manifest_v1.1.json` and can be regenerated deterministically following `REPRODUCIBILITY.md`:

| Supplementary Item | Repository Path | Rows / Scope | Description | Public Sharing (`DEC-10`) |
|---|---|---:|---|---|
| **Table S1** | `data/processed/coronaviridae_rbd_benchmark_v1.1.csv` & `.fasta` | `87` | Deduplicated `ACCEPTED` natural *Coronaviridae* RBD benchmark (`47` `hACE2`, `76` `hDPP4` strict binary labels; `0` GISAID) | **CC BY 4.0** (Public) |
| **Table S2** | `data/processed/wetlab_measurements.csv` | `449` | Unmerged human-receptor wet-lab measurements (`DEC-06`: assay, construct, trypsin condition, value, unit, DOI) | **CC BY 4.0** (Factual metadata + DOIs) |
| **Table S3** | `data/processed/duplicate_mapping.csv`, `review_records.csv`, `excluded_records.csv` | `177` / `58` / `102` | Exact duplicate cluster mapping (`DEC-09`), sequence/label `REVIEW` queue (`14` seq + `44` conflict), and full exclusion ledger (`81` `DEC-04`, `1` `DEC-05`, `18` `DEC-07`, `2` `DEC-10`) | **CC BY 4.0** (Public) |
| **Table S4** | `data/splits/splits_*_v1.1.csv` & `exposure_proxy_v1.1.csv` | `79` folds / `87` RBDs | Locked Random, Sequence-Similarity (80/70/50%), Temporal ($\le$2020/$\le$2022), and Clade-Held-Out split assignments plus `DEC-12` reference-database release dates | **CC BY 4.0** (Public) |
| **Table S5** | `results/benchmark_raw_metrics.csv`, `benchmark_oof_summary_v1.1.csv`, `benchmark_assay_stratified_v1.1.csv` | `2,844` / `308` / `682` | Full per-fold metrics, pooled OOF metrics with 2,000-rep stratified bootstrap 95% CIs across all 22 models, and `DEC-07` assay-modality stratification | **CC BY 4.0** (Public) |
| **Table S6** | `results/analysis/{protocol_shift_tests,exposure_similarity_correlations,error_stratification,hard_cases_retrospective}_v1.1.csv` | `192` / `333` / `1,278` / `484` | Phase 5 protocol-shift Wilcoxon/BH-FDR tests, non-causal `DEC-12` Spearman/Mann–Whitney correlations, 6-axis error stratification, and aggregate retrospective hard-case audit | **CC BY 4.0** (Public) |
| **Table S7** | `results/ablation_results.csv` & `results/ablation/ablation_statistical_tests_v1.1.csv` | `9,581` / `763` | Consolidated Phase 6 in-fold calibration, selective abstention (Risk–Coverage, AURC/E-AURC), ablations `A1`–`A4`, and 763 paired Wilcoxon + BH-FDR tests | **CC BY 4.0** (Public) |
| **Table S8** | `data/processed/source_manifest.csv` | `284` | Immutable provenance ledger (DOI, PMID, URL, retrieval date, license, `redistribution_allowed`, SHA-256) for local `data/raw/` archive | **Manifest public; raw files excluded (`DEC-10`)** |

---

## S2. DOME Machine Learning Validation Checklist (Walsh et al., 2021)

Structured reporting across all four DOME pillars [@Walsh2021]:

### 1. Data Pillar
- **Provenance:** 100% of labels trace to 15 peer-reviewed source groups (26 primary papers in `docs/literature_matrix.md`) and public sequence repositories (`77` GenBank, `8` RefSeq, `1` GenBase, `1` NGDC GWH; `0` GISAID).
- **Dataset Size & Class Balance:** 87 unique natural RBDs (`hACE2`: 15 pos / 32 neg [31.9% positive], 40 `CONFLICT`; `hDPP4`: 9 pos / 67 neg [11.8% positive], 9 `NA`, 2 `CONFLICT`).
- **Redundancy & Leakage Control:** Exact RBD deduplication (`unique_rbd_sequence_id`, eliminating 63.6%–72.2% exact duplicate overlap) plus single-linkage global BLOSUM62 clustering (`80%`, `70%`, `50%`) verifying `0.0%` train–test pairs above threshold.
- **Availability:** Curated tables, splits, frozen embeddings, and results publicly shareable under CC BY 4.0 (`DATA_LICENSE.md`); raw restricted publisher supplements (`160/284` files) excluded per `DEC-10`.

### 2. Optimization Pillar
- **Algorithm Suite:** 22 pre-registered models (2 BLOSUM62 homology baselines, 4 classical tabular models on 430 per-sequence descriptors, 1 train-fit char 3-mer TF-IDF logistic regression, and 15 frozen pLM probes across 5 `safetensors` backbones × `{LogReg, SafeRBFSVM, MLP}`).
- **Hyperparameters & Pre-Registration:** All model hyperparameters, random seeds (`[42]` deterministic, `[42, 43, 44]` stochastic), inner-CV calibration bounds, and ablation grids were locked in YAML (`src/benchmark/config_v1.1.yaml`, `src/ablation/config_phase6_v1.1.yaml`) prior to execution. Zero hyperparameter tuning on outer test folds.
- **Zero-Leakage Preprocessing:** `StandardScaler`, `TfidfVectorizer`, class weights, PCA, minority oversampling, inner-CV probability calibrators, and Woodbury OOD scorers are instantiated fresh and fitted exclusively inside `train_fold`, verified by adversarial $+10^6$ test-row perturbation tests.

### 3. Model Pillar
- **Interpretability & Domain Constraints:** Models are evaluated strictly as black-box retrospective classifiers on frozen sequence descriptors/embeddings. Descriptive PCA/t-SNE visualizations (`Figure 4`) are explicitly annotated as non-mechanistic; no residue-hotspot or mutation optimization claims are made (`DEC-02`).
- **Version Pinning:** Python `3.11.4`, `scikit-learn==1.7.2`, `xgboost==3.1.2`, `biopython==1.88`, `transformers==5.3.0`, `torch==2.5.1+cu121`, and exact HuggingFace commit revisions (`hf_commit_hash`) are locked in `environment/` and `data/embeddings/embeddings_manifest_v1.1.json`.

### 4. Evaluation Pillar
- **Metrics & Uncertainty:** Pooled OOF PR-AUC, ROC-AUC, MCC, Macro-F1, Balanced Accuracy, Brier score, 5-bin ECE, NLL, Specificity/FPR, and tie-safe AURC/E-AURC with 2,000-replicate stratified nonparametric bootstrap 95% CIs and paired two-sided Wilcoxon signed-rank tests with Benjamini–Hochberg FDR correction.
- **Transparent Failure Reporting:** Zero omitted runs (`failed_or_omitted_runs_count = 0`); structurally infeasible splits (`hDPP4 sim_50`, `hDPP4 sim_60`, `hDPP4` full anchor LOCO), single-positive high-variance folds, single-minority calibration fallbacks, and negative ablation outcomes (isotonic NLL overfitting, inner-OOF threshold failure, linear L2/PCA failure on non-Merbecovirus specificity) are reported transparently.

---

## S3. Data Licensing and Redistribution Summary (`DEC-10`)

Audit of `data/processed/source_manifest.csv` (`284` local raw files):
- **`redistribution_allowed = TRUE` (`124` files):** `85` CC BY 4.0, `13` NCBI Public Domain, `14` CC0 (including RCSB PDB), `7` UniProt CC BY 4.0, `4` Public Domain, `1` NGDC GWH Open Access.
- **`redistribution_allowed = FALSE` (`160` files — excluded via `.gitignore`):** `70` CC BY-NC-ND 4.0 (e.g., `SRC-W11`), `35` Springer Nature PMC OA/TDM, `17` Elsevier OA User License 1.0, `14` ASM Non-Commercial TDM, `8` `VERIFY_LICENSE_AT_COMMIT`, `7` PNAS, `6` CC BY-NC 4.0, `2` `VERIFY_LICENSE_AT_RETRIEVAL`, `1` AAAS.
- **GISAID Quarantine (`DB-06`):** `0` GISAID sequences exist in `data/processed/`, `data/splits/`, `data/embeddings/`, or `results/`.

---

## S4. Extended Figure Captions & Mandatory Compliance Disclaimers

- **Figure 1 (`fig0_workflow_dataset_and_splits_v1.1`):** End-to-end retrospective curation funnel (`DEC-02`, `DEC-04`, `DEC-07`–`DEC-10`), clade-anchored RBD length distributions and label semantics across four reference anchors, unmerged human wet-lab assay composition (*n* = 449) with `hACE2` conflict root causes, and residual train–test homology overlap across 79 locked folds.
- **Figure 2 (`fig1_protocol_shift_heatmap_v1.1`):** Pooled OOF PR-AUC across 22 models and 13 evaluation regimes (including `hDPP4` non-Merbecovirus specificity) illustrating systematic generalization drops under homology-disjoint and clade-held-out protocols.
- **Figure 3 (`fig2_homology_and_exposure_reliability_v1.1`):** Observational non-causal associations (`DEC-12`) between individual Brier error, train-neighbor BLOSUM62 identity, and reference-database exposure proxy tiers across ESM-1b, ProtT5-XL, and ESM-2 cutoff eras. Does **not** constitute causal proof of pretraining leakage.
- **Figure 4 (`fig3_embedding_tsne_pca_descriptive_v1.1`):** Deterministic PCA and t-SNE projections (`seed=42`, `perplexity=15`) of frozen 650M/XL RBD embeddings colored by clade anchor and receptor label. Provided solely for descriptive visualization of sequence-space geometry; **not** direct evidence of biological mechanism.
- **Figure 5 (`fig4_error_stratification_and_calibration_v1.1`):** Multi-axis error stratification across clade anchors, assay strata (`DEC-07`), and measurement support, uncalibrated OOD ECE gaps across 22 models, and aggregate retrospective hard-case error profiles (`DEC-02`; zero residue-hotspot or mutation inference).
- **Figure 6 (`fig5_calibration_and_abstention_v1.1`):** In-fold probability calibration comparisons (`Uncalibrated`, `Temperature`, `Platt Sigmoid`, `Isotonic`) with Wilcoxon/BH-FDR significance markers, per-model Brier/FPR shifts under Platt scaling, selective Risk–Coverage curves on `hACE2 Sim-80`, and mean tie-safe AURC across five OOD/temporal protocols.
- **Figure 7 (`fig6_sensitivity_and_ablations_v1.1`):** Benchmark design ablations `A1`–`A4` across 10 cross-family models: single- versus complete-linkage identity sweeps (`A1`), `DEC-07` label/QC/trypsin/`NA→0` sensitivity (`A2`), exact duplicate-leakage inflation under naive raw-record splitting (`A3`), and class-imbalance plus in-fold PCA/L2 regularization trade-offs (`A4`).
