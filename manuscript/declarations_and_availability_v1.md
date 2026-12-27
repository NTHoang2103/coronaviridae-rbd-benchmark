# Submission Declarations, Data & Code Availability Statement, Highlights, and Author Summary (`v1.0`)

- **Linked Manuscript:** [manuscript_final_v1.md](manuscript_final_v1.md) (`v1.1`, locked to dataset & pipeline `v1.1`)
- **Date:** `2026-12-27` (Phase 8 — Checkpoint 8.3)
- **Usage:** Copy the applicable standalone statements directly into journal submission portal forms (Editorial Manager, ScholarOne, ACS Paragon Plus, PLOS EM, or bioRxiv metadata fields) after filling bracketed `[PLACEHOLDER]` fields.

---

## 1. Data and Code Availability Statement

To ensure full computational reproducibility while strictly complying with upstream copyright and licensing restrictions (`DEC-10`), project assets are partitioned into an openly licensed public release and excluded local raw archives, cryptographically verified via `src/packaging/verify_release_package.py` and `results/release_package_manifest_v1.1.json`:

- **Public Code Repository & Archival Snapshot:** https://github.com/NTHoang2103/coronaviridae-rbd-benchmark (permanent Zenodo release `v1.1.0`: https://doi.org/10.5281/zenodo.25675957; concept DOI: https://doi.org/10.5281/zenodo.25675956).
- **Source Code, Environments, and Automated Verification (`MIT License`):** All curation, homology-split auditing, baseline and frozen-pLM benchmarking, statistical analysis, in-fold calibration, selective abstention, sensitivity ablation, figure/table generation, and automated test scripts (`src/`, `tests/`, `environment/`) are publicly released under the MIT License (`LICENSE`).
- **Curated Benchmark, Locked Splits, Frozen Embeddings, and Results (`CC BY 4.0`):** The curated natural RBD dataset (`data/processed/coronaviridae_rbd_benchmark_v1.1.{csv,fasta}`: `87` unique natural RBDs sourced strictly from NCBI GenBank [`77`], NCBI RefSeq [`8`], CNCB GenBase [`1`], and NGDC GWH [`1`]; **zero GISAID sequences**), extracted unmerged human wet-lab measurements (`data/processed/wetlab_measurements.csv`, `449` records with primary DOIs), duplicate/review/exclusion ledgers (`duplicate_mapping.csv`, `review_records.csv`, `excluded_records.csv`), all 79 locked fold indices and reference-database release-date audits (`data/splits/*_v1.1.*`), frozen `safetensors` embeddings (`data/embeddings/*_v1.1.*`), benchmark and ablation result tables (`results/benchmark_raw_metrics.csv`, `results/ablation_results.csv`, and all analysis/ablation summaries), and publication figures (`results/figures/fig0..fig6_v1.1.{png,pdf}`) are released under the Creative Commons Attribution 4.0 International License (`DATA_LICENSE.md`). Every table and figure from Phases 3–7 reproduces deterministically on CPU directly from these public files following `REPRODUCIBILITY.md`.
- **Excluded Raw Publisher Archives (`data/raw/`):** The `284` local archived raw source files include `160` files marked `redistribution_allowed=FALSE` (including `70` `CC BY-NC-ND 4.0` files from Catanzaro et al., 2025 and publisher TDM-restricted supplements) and are strictly excluded from public redistribution via `.gitignore`. Full retrieval metadata (DOI, PMID, accession, retrieval date, license, and SHA-256 checksum) are preserved publicly in `data/processed/source_manifest.csv` (`Table S8`) so independent researchers can obtain primary source files directly from publishers and public sequence repositories.

---

## 2. Ethics, Responsible Use, and Biosafety Statement

This study is strictly a **retrospective computational methodology audit** of publicly published experimental records. No human subjects, animal experiments, or wet-lab biological materials were involved, and institutional ethics approval was not required. Under pre-registered biosafety governance (`DEC-02`), no uncharacterized viral genomes were screened, scored, or ranked; no sequence optimization, protein engineering, mutation design, or affinity-enhancing residue hotspot predictions were performed; and no model output is interpreted or extrapolated as evidence of receptor utilization, host-range expansion, transmissibility, or epidemiological spillover risk.

---

## 3. Author Contributions (CRediT Taxonomy)

- **Thanh Hoang Nguyen (T.H.N.):** Conceptualization, Data Curation, Formal Analysis, Investigation, Methodology, Project Administration, Resources, Software, Validation, Visualization, Writing – Original Draft, Writing – Review & Editing.

---

## 4. Funding Statement

This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.

---

## 5. Competing Interests Statement

The author declares no competing financial or non-financial interests.

---

## 6. Declaration of AI-Assisted Technologies (Verify Target-Journal Policy!)

> **Portal Verification Note:** Publisher policies differ materially (e.g., Elsevier restricts generative AI strictly to language/readability improvement and prohibits AI-authored scientific prose; ACS, OUP, Wiley, and PLOS require transparent disclosure of any AI assistance in coding, editing, or drafting, while prohibiting AI authorship). Review and tailor the exact statement below to reflect actual author workflow and target-journal rules prior to submission:

During software engineering, reproducible pipeline verification, and manuscript language polishing, the author used AI-assisted coding and editorial tools. After using these tools, the author independently audited, verified against locked raw data and statistical outputs, revised as needed, and takes full scientific and editorial responsibility for the entire content of the code, data, analyses, and publication.

---

## 7. Optional Journal-Specific Front Matter

### 7.1. Highlights (Formatted for *Journal of Molecular Biology* / Elsevier — 5 Bullets, Each ≤ 85 Characters)

- Audited 87 natural *Coronaviridae* RBDs (449 wet-lab assays) across 79 locked folds. *(82 chars)*
- Homology-disjoint splits drop PR-AUC by 0.273–0.696 versus random splits. *(73 chars)*
- ESM-2 excels on `hACE2` OOD, but all 15 frozen pLMs collapse on `hDPP4` Sim-70. *(75 chars)*
- In-fold Platt scaling improves OOD ECE, Brier, and MCC where isotonic overfits. *(79 chars)*
- Combining Platt entropy with BLOSUM62 distance lowers OOD selective-prediction risk. *(84 chars)*

### 7.2. Author Summary (Formatted for *PLOS Computational Biology* — 167 Words, Non-Specialist Plain Language)

Artificial intelligence models trained on millions of protein sequences are increasingly tested on how viral proteins bind human cell receptors. However, most coronavirus benchmarks rely on laboratory mutation scans of a single virus or random data splits that accidentally place nearly identical viral sequences in both training and test sets, making models appear far more generalizable than they truly are. Here, we built a strictly retrospective, openly audited benchmark of 87 natural coronavirus receptor-binding domains backed by 449 published human wet-lab measurements across two receptors (`hACE2` and `hDPP4`). Testing 22 classical and protein language models across progressively stricter evolutionary splits revealed dramatic performance drops once sequence similarity leakage is removed, sharp differences between receptors, and widespread overconfidence in out-of-distribution predictions. We further showed that simple in-fold probability calibration (Platt scaling) paired with sequence-distance-aware abstention substantially improves prediction reliability without overfitting small biological datasets. Our reproducible audit framework establishes practical evaluation standards for computational virology while remaining strictly confined to historical published measurements rather than screening uncharacterized viruses.
