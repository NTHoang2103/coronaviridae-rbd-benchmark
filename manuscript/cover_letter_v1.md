# Cover Letter (Submission-Ready Template `v1.0`)

**Date:** `[YYYY-MM-DD — insert exact submission date]`  
**To:** Editor-in-Chief, `[Target Journal Name — e.g., Journal of Chemical Information and Modeling / PLOS Computational Biology / Briefings in Bioinformatics / Journal of Molecular Biology]`  

**Subject:** Manuscript Submission — *"Retrospective Audit of Generalization, Homology Leakage, Probability Calibration, and Selective Abstention in AI Models for Coronaviridae Spike RBD–Human Receptor Benchmarks"*

Dear Editor-in-Chief,

We are pleased to submit our original research manuscript entitled **"Retrospective Audit of Generalization, Homology Leakage, Probability Calibration, and Selective Abstention in AI Models for *Coronaviridae* Spike RBD–Human Receptor Benchmarks"** for consideration as an original research article in `[Target Journal Name]`.

Computational models—particularly protein language models (pLMs)—are increasingly applied to viral receptor-binding tasks, yet existing *Coronaviridae* benchmarks rely predominantly on intra-species SARS-CoV-2 deep mutational scanning libraries (>99% sequence identity) or homology-leaking random splits. Consequently, cross-clade generalization, experimental assay heterogeneity, probability calibration, and out-of-distribution (OOD) abstention remain systematically under-evaluated.

In this strictly retrospective computational audit, we make four primary methodological contributions aligned with DOME best practices:

1. **Provenance-Locked Natural *Coronaviridae* Benchmark (`v1.1`):** We curated 87 deduplicated natural *Coronaviridae* Spike receptor-binding domains (136–259 amino acids extracted via four clade-specific structural anchors, excluding all DMS, ancestral, engineered, and GISAID-restricted sequences) backed by 449 unmerged human wet-lab measurements (`hACE2` and `hDPP4`) from 26 peer-reviewed studies. Preserving explicit `CONFLICT` and `NA` label semantics revealed that 90.0% (36/40) of `hACE2` conflicts stem from exogenous trypsin-dependent pseudovirus entry discrepancies.
2. **Quantification of Homology Leakage, Publication Lag, and Receptor Asymmetry:** Auditing 22 models (7 classical/alignment/k-mer baselines and 15 frozen ESM-1b, ProtT5-XL, and ESM-2 probes) across 79 locked zero-leakage folds showed that deduplicated random and wet-lab temporal splits retain 40.9%–85.7% close-homolog overlap ($\ge$80% identity), with 42.5% (37/87) of natural RBDs exhibiting a sequence-versus-wet-lab publication lag. Enforcing homology-disjoint and clade-held-out splits reduced mean PR-AUC by 0.273–0.696 (all 7/7 Random-to-homology/clade drops BH-FDR $\le 4.7 \times 10^{-4}$) and exposed stark receptor asymmetry: frozen ESM-2 led `hACE2` OOD generalization (PR-AUC up to 0.957), whereas all 15 frozen pLMs collapsed on `hDPP4` Sim-70 (0.070–0.186) while linear/MLP probes suffered 63.6%–72.7% false-positive rates on non-*Merbecovirus* negatives.
3. **In-Fold Probability Calibration and Distance-Aware Selective Abstention:** Regularized monotonic Platt scaling fitted strictly inside training folds significantly lowered Brier score, ECE, and NLL while raising OOD/temporal MCC (e.g., +0.090 on `hACE2` Clade LOCO and +0.149 on `hDPP4` Temporal $\le$2020, FDR $\le$ 0.018), whereas nonparametric isotonic regression overfit small folds and inner-OOF threshold tuning failed under shift. Combining Platt-calibrated predictive entropy with BLOSUM62 sequence distance significantly improved tie-safe AURC across OOD benchmarks, overcoming the complementary failure modes of pure entropy and pure sequence distance.
4. **Controlled Design Ablations (`A1`–`A4`, 763 Wilcoxon/BH-FDR Tests):** We quantified exact duplicate-leakage inflation (+0.063–0.077 PR-AUC from 63.6%–72.2% exact train–test overlap when deduplication is omitted), complete-linkage cutoff violations (up to 55.3%), trypsin/`NA→0` label distortion, and the geometric mechanism explaining why neither PCA nor stronger L2 shrinkage cures linear far-OOD false positives (where localized `RBF-SVM` achieves 100% specificity).

**Retrospective Scope and Biosafety Statement:** We emphasize that this study is strictly a **retrospective computational methodology audit** of previously published experimental measurements. No wet-lab experiments were conducted; no uncharacterized viral sequences were screened, scored, or ranked; no sequence optimization, protein design, mutation proposals, or affinity-enhancing residue hotspot inferences were generated; and all results are bounded methodological benchmark diagnostics rather than biological or epidemiological risk predictions.

**Reproducibility, Open Licensing, and Copyright Compliance:** All source code and automated tests (`195` unit/integration tests) are released under the MIT License, and all curated shareable tables, locked splits, frozen embeddings, and reproducible CPU pipelines are released under CC BY 4.0 at https://github.com/NTHoang2103/coronaviridae-rbd-benchmark (archival snapshot: `[Zenodo Archival DOI — to be minted via GitHub release v1.1.0]`). Respecting upstream licenses, zero GISAID sequences are included and restricted publisher raw supplements (`data/raw/`) are strictly excluded from redistribution while fully cited via DOIs and accessions.

**Declarations and Preprint Disclosure:**
- This manuscript is original, has not been published previously, and is not under consideration for publication elsewhere.
- `[Preprint option — keep applicable line:]` *A preprint version has been posted on bioRxiv under DOI `10.1101/[XXXXXX]` (CC BY 4.0), and any substantive updates since preprint posting are documented transparently.* **OR** *No preprint version has been posted prior to this submission.*
- The sole author has reviewed and approved the final manuscript and declares no competing financial or non-financial interests.
- `[Optional — Publishing Route Selection for Hybrid Journals:]` I wish to publish via the `[traditional subscription (no-APC) / institutional Read & Publish / Gold Open Access]` route.

**Suggested Independent Reviewers (Optional — to be verified by authors):**
1. `[Reviewer 1 Name, Institution, Email — Expertise: Protein Language Models / Data Leakage & Benchmarking]`
2. `[Reviewer 2 Name, Institution, Email — Expertise: Coronavirus Structural Virology / Receptor Utilization]`
3. `[Reviewer 3 Name, Institution, Email — Expertise: Machine Learning Calibration & Selective Prediction in Biology]`

Thank you for your time and consideration. We look forward to the opportunity to contribute this reproducible methodological audit to `[Target Journal Name]`.

Sincerely,

Thanh Hoang Nguyen  
Thuyloi University  
Ho Chi Minh City, Vietnam  
Email: `2351267263@e.tlu.edu.vn`  
ORCID: `0009-0004-2113-9607`  
Repository: https://github.com/NTHoang2103/coronaviridae-rbd-benchmark
