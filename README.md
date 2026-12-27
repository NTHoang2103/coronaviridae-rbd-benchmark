# Retrospective Evaluation of Generalization, Data Leakage, Calibration, and Selective Abstention on *Coronaviridae* Spike RBD–Human Receptor Benchmarks (`v1.1`)

[![Dataset Version](https://img.shields.io/badge/dataset-v1.1-blue.svg)](data/processed/dataset_card.md)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25675957.svg)](https://doi.org/10.5281/zenodo.25675957)
[![Code License: MIT](https://img.shields.io/badge/Code%20License-MIT-green.svg)](LICENSE)
[![Data License: CC BY 4.0](https://img.shields.io/badge/Curated%20Metadata-CC%20BY%204.0-lightgrey.svg)](DATA_LICENSE.md)
[![DOME Compliant](https://img.shields.io/badge/Reporting-DOME%20Compliant-teal.svg)](manuscript/supplementary_information_v1.md)

> **Retrospective Scope & Biosafety Notice (`DEC-02`):** This repository implements a strictly **retrospective** bioinformatics benchmark built exclusively from published wet-lab experimental records (`hACE2` and `hDPP4`). It is **not** a pathogen risk-assessment or surveillance screening tool. Do not use this pipeline to screen or rank uncharacterized viral sequences, design or optimize viral sequences, infer residue hotspots for receptor enhancement, or extrapolate benchmark scores to epidemiological spillover risk.

---

## 1. Scientific Overview

Machine learning and protein language models (pLMs) are frequently evaluated on *Coronaviridae* receptor-binding domain (RBD) datasets dominated by intra-species SARS-CoV-2 deep mutational scanning (DMS) libraries or random splits that leak close sequence homologs. This repository provides a cryptographically versioned, leakage-audited retrospective benchmark (`v1.1`) across the *Coronaviridae* family and systematically evaluates:

1. **Rigorous Literature Curation (`v1.1`):** `87` deduplicated natural *Coronaviridae* RBD sequences (`ACCEPTED`, `0` DMS/ancestral/engineered constructs per `DEC-04`, `0` GISAID sequences per `DEC-10`) anchored to `4` clade-specific structural reference coordinates (`DEC-08`), backed by `449` unmerged human wet-lab measurements (`DEC-06`) across `15` primary literature sources (`26` peer-reviewed studies) with strict `1` / `0` / `CONFLICT` / `NA` semantics (`DEC-07`: `47` strict binary `hACE2` [`15` pos / `32` neg], `76` strict binary `hDPP4` [`9` pos / `67` neg]).
2. **Multi-Protocol Split & Exposure-Proxy Auditing:** `79` fixed, zero-leakage folds spanning **Random Stratified** (`5×5`), **Sequence-Similarity** (`80%`, `70%`, `50%` global BLOSUM62 single-linkage), **Temporal** (`≤2020`, `≤2022`), and **Clade-Held-Out** (`hACE2` 4-anchor LOCO; `hDPP4` Merbecovirus subclade + non-Merbecovirus specificity), paired with neutral **reference-database similarity / potential exposure proxy** auditing (`DEC-12`).
3. **Fair Zero-Leakage Benchmarking (`22` Models):** `7` alignment/classical/k-mer baselines + `15` frozen pLM probes (`ESM-1b 650M`, `ProtT5-XL-U50`, `ESM-2 8M/150M/650M` × `{LogReg, SafeRBFSVM, MLP}`), totaling `2,844` fold evaluations and `41,292` out-of-fold predictions with stratified bootstrap 95% CIs and `DEC-07` assay-modality stratification.
4. **Error Analysis, Calibration, Selective Abstention & Ablations:** `192` protocol-shift tests, `333` non-causal exposure-similarity correlation tests, in-fold probability calibration (`Temperature`, `Platt Sigmoid`, `Isotonic`, inner-OOF thresholding), Risk–Coverage / tie-safe `AURC`/`E-AURC` selective abstention, and four controlled ablations (`A1` identity/linkage, `A2` `DEC-07` QC/trypsin/`NA→0` audit, `A3` `DEC-09` duplicate leakage simulation, `A4` class imbalance + in-fold PCA/L2 regularization).

---

## 2. Repository Structure

```text
.
├── README.md                             # Project overview & quickstart
├── REPRODUCIBILITY.md                    # Exact end-to-end table & figure reproduction guide
├── CITATION.cff                          # Machine-readable citation metadata (GitHub & Zenodo)
├── LICENSE                               # MIT License (code & tests)
├── DATA_LICENSE.md                       # CC BY 4.0 curated metadata & DEC-10 redistribution rules
├── .gitignore                            # Blocks data/raw/ and local caches from public release
├── environment/                          # Pinned Python 3.11.4 requirements & Conda YAML
├── docs/                                 # Locked decisions log (DEC-01..12), literature matrix, key findings
├── data/
│   ├── processed/                        # Curated v1.1 CSV/FASTA, wetlab_measurements, dataset_card, QC report
│   ├── splits/                           # Locked BLOSUM62 identity matrix, 79 split folds, exposure proxy, audit
│   └── embeddings/                       # Verified frozen safetensors-derived RBD embeddings (.npz + SHA-256)
├── src/
│   ├── curation/                         # Phase 2 ingestion, coordinate mapping, QC & reconciliation
│   ├── splits/                           # Phase 3 similarity clustering, fold generation, leakage & exposure audit
│   ├── benchmark/                        # Phase 4 zero-leakage evaluator, baselines, pLM probes & consolidation
│   ├── analysis/                         # Phase 5 protocol-shift stats, exposure correlations & Figs 1-4
│   ├── ablation/                         # Phase 6 in-fold calibration, abstention, ablations A1-A4 & Figs 5-6
│   └── packaging/                        # Phase 7 overview figure (Fig 0), manuscript tables & release verifier
├── results/
│   ├── benchmark_raw_metrics.csv         # Phase 4 canonical fold metrics (2,844 rows)
│   ├── ablation_results.csv              # Phase 6 canonical ablation summary (9,581 rows)
│   ├── analysis/                         # Phase 5 statistical tables & descriptive PCA/t-SNE coordinates
│   ├── ablation/                         # Phase 6 calibration, Risk-Coverage, A1-A4, 763 Wilcoxon tests & manifest
│   └── figures/                          # Publication figures Fig 0-Fig 6 (300 DPI PNG + vector PDF)
├── manuscript/                           # Final IMRaD manuscript (v1.1), Supplement, BibTeX, 3-angle review & submission package
├── tests/                                # Automated unit, zero-leakage, SHA-256 & compliance test suite
└── logs/                                 # Reproducible execution logs across Checkpoints 2.1-7.4
```

---

## 3. Quickstart Reproduction (CPU Only — No GPU or Restricted Raw Files Required)

All Phases 3–7 benchmark tables, statistical tests, and publication figures (`Fig 0`–`Fig 6`) reproduce deterministically on a standard CPU directly from the shareable curated dataset (`data/processed/`), locked splits (`data/splits/`), and cached frozen embeddings (`data/embeddings/`).

```bash
# 1. Create pinned Python 3.11 environment
conda env create -f environment/environment.yml
conda activate coronaviridae-rbd-benchmark
# Or with pip on Python 3.11:
# pip install -r environment/requirements-core.txt

# 2. Verify all locked SHA-256 checksums, zero-leakage invariants, and release compliance
python -m src.packaging.verify_release_package
python -m unittest discover -s tests/packaging -v
```

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for the exact command sequence to regenerate every intermediate file, benchmark result (`results/benchmark_raw_metrics.csv`), ablation table (`results/ablation_results.csv`), manuscript table (`Table 1`–`Table 4`), and publication figure (`Fig 0`–`Fig 6`).

---

## 4. Data Governance & Licensing (`DEC-10`)

- **Code (`src/`, `tests/`, `environment/`):** [MIT License](LICENSE).
- **Shareable Curated Metadata, Splits, Embeddings & Figures:** [CC BY 4.0](DATA_LICENSE.md) with full attribution to the 15 primary peer-reviewed sources (`26` studies in `docs/literature_matrix.md`).
- **Excluded Raw Publisher Files (`data/raw/`):** Not distributed in public releases (`160/284` files carry non-redistributable publisher or `CC BY-NC-ND 4.0` terms; `0` GISAID sequences appear anywhere in the curated benchmark). See [DATA_LICENSE.md](DATA_LICENSE.md) for full details and primary DOI retrieval links.

---

## 5. Author, Contact & Citation

- **Author:** Thanh Hoang Nguyen — Thuyloi University, Ho Chi Minh City, Vietnam
- **ORCID:** https://orcid.org/0009-0004-2113-9607
- **Correspondence:** `2351267263@e.tlu.edu.vn`
- **Repository:** https://github.com/NTHoang2103/coronaviridae-rbd-benchmark
- **Archival DOI (Zenodo `v1.1.0`):** https://doi.org/10.5281/zenodo.25675957 *(Concept DOI: https://doi.org/10.5281/zenodo.25675956)*
- **Citation:** See [CITATION.cff](CITATION.cff) (or click GitHub's *Cite this repository* button).
