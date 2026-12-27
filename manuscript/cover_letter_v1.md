# Cover Letter — *Journal of Chemical Information and Modeling* (ACS) (`v1.1`)

**Date:** `2026-12-27` *(update to exact upload date)*  
**To:** Editor-in-Chief, *Journal of Chemical Information and Modeling* (American Chemical Society)  

**Subject:** Original Research Article Submission — *"Retrospective Audit of Generalization, Homology Leakage, Probability Calibration, and Selective Abstention in AI Models for Coronaviridae Spike RBD–Human Receptor Benchmarks"*

Dear Editor-in-Chief,

I am pleased to submit the original research manuscript entitled **"Retrospective Audit of Generalization, Homology Leakage, Probability Calibration, and Selective Abstention in AI Models for *Coronaviridae* Spike RBD–Human Receptor Benchmarks"** for consideration as an Article in the *Journal of Chemical Information and Modeling* (JCIM).

**Fit with JCIM Scope and Methodological Advancement:**  
Rather than presenting an out-of-the-box application of existing protein language models (pLMs), this work addresses a foundational methodological problem in computational protein modeling and machine learning benchmarking: how sequence homology leakage, assay-level label heterogeneity, probability miscalibration, and high-dimensional extrapolation distort cross-clade evaluation of viral protein–receptor classifiers. Existing *Coronaviridae* receptor-binding benchmarks rely overwhelmingly on intra-species SARS-CoV-2 deep mutational scanning (DMS) libraries (>99% sequence identity) or random train–test splits, leaving out-of-distribution (OOD) generalization, calibration reliability, and selective prediction systematically under-audited.

This study contributes four rigorous, FAIR-compliant methodological advances directly aligned with JCIM's standards for reproducible ML evaluation:

1. **Provenance-Locked Natural *Coronaviridae* RBD Benchmark (`v1.1`):** Curation of 87 deduplicated natural *Coronaviridae* Spike receptor-binding domains (136–259 amino acids extracted via four structurally resolved clade anchors, strictly excluding DMS, ancestral, engineered, and GISAID-restricted sequences) backed by 449 unmerged human wet-lab measurements (`hACE2` and `hDPP4`) from 26 primary studies. Explicit `1`/`0`/`CONFLICT`/`NA` label semantics reveal that 90.0% (36/40) of `hACE2` conflicts stem from exogenous trypsin-dependent pseudovirus entry discrepancies rather than baseline biochemical attachment.
2. **Leakage-Controlled Multi-Protocol Splitting, Publication-Lag Auditing, and Receptor Asymmetry:** Auditing 22 pre-registered models (7 alignment, physicochemical, and k-mer baselines; 15 frozen ESM-1b, ProtT5-XL, and ESM-2 probes across 320–1280 dimensions) over 79 locked zero-leakage folds demonstrates that even deduplicated random and temporal splits retain 40.9%–85.7% test samples $\ge$80% identity to training neighbors, while 42.5% (37/87) of natural RBDs exhibit a sequence-versus-wet-lab publication lag. Enforcing homology-disjoint and clade-held-out protocols reduces mean PR-AUC by 0.273–0.696 (all 7/7 Random-to-homology/clade drops Benjamini–Hochberg FDR $\le 4.7 \times 10^{-4}$, 2,000-replicate bootstrap 95% CIs) and uncovers stark receptor asymmetry: frozen ESM-2 leads `hACE2` OOD transfer (PR-AUC up to 0.957), whereas all 15 frozen pLMs collapse on `hDPP4` Sim-70 (0.070–0.186) while linear and MLP probes incur 63.6%–72.7% false-positive rates on non-*Merbecovirus* negatives.
3. **In-Fold Probability Calibration and Distance-Aware Selective Abstention:** Strictly train-fold-fitted monotonic regularized Platt scaling significantly reduces ECE, Brier score, and NLL while raising OOD/temporal MCC (e.g., +0.090 on `hACE2` Clade LOCO and +0.149 on `hDPP4` Temporal $\le$2020, FDR $\le$ 0.018), whereas nonparametric isotonic regression overfits small biological folds (degrading NLL) and inner-OOF threshold tuning fails under shift. Combining Platt-calibrated predictive entropy with BLOSUM62 sequence distance significantly lowers tie-safe selective-prediction AURC across OOD benchmarks, overcoming the complementary failure modes of pure entropy (overconfident far-OOD errors) and pure sequence distance (sequence-proximal false positives).
4. **Controlled Design Ablations (`A1`–`A4`, 763 Wilcoxon/BH-FDR Tests):** Quantitative ablation studies establish +0.063–0.077 PR-AUC inflation from unmitigated exact duplicates (63.6%–72.2% exact train–test overlap when deduplication is omitted), up to 55.3% homology cutoff violations under complete-linkage clustering, Brier distortion from train-only `NA→0` negative imputation, and the geometric mechanism explaining why neither in-fold PCA nor stronger L2 shrinkage cures unbounded linear far-OOD false positives (where localized `RBF-SVM` kernels achieve 100.0% specificity).

**Retrospective Scope and Biosafety Statement:** This study is strictly a **retrospective computational methodology audit** of previously published experimental measurements. No wet-lab experiments were conducted; no uncharacterized viral sequences were screened, scored, or ranked; no sequence optimization, protein design, mutation proposals, or affinity-enhancing residue hotspot inferences were generated; and all results are bounded methodological benchmark diagnostics rather than biological or epidemiological risk predictions.

**FAIR Data, Code Availability, and Copyright Compliance:** All source code and 195 automated unit/leakage/reproducibility tests are openly released under the MIT License, and all curated shareable tables, locked splits, frozen embeddings, and deterministic CPU reproduction pipelines are released under CC BY 4.0 at https://github.com/NTHoang2103/coronaviridae-rbd-benchmark and permanently archived on Zenodo (release `v1.1.0`, DOI: https://doi.org/10.5281/zenodo.25675957). Respecting upstream publisher terms, zero GISAID sequences are included and restricted raw supplements (`data/raw/`) are strictly excluded from redistribution while fully cited via DOIs and accessions.

**ACS Policies, Preprint Disclosure, and Publishing Route:**
- This manuscript is original, has not been published previously, and is not under consideration for publication elsewhere.
- **Preprint Disclosure (per ACS Policy):** `[Keep applicable sentence before uploading to ACS Paragon Plus:]` *A preprint version of this manuscript has been posted on bioRxiv under DOI `https://doi.org/10.1101/[XXXXXX]` (CC BY 4.0); no substantive methodological or quantitative changes were made relative to the preprint.* **OR** *No preprint version has been posted prior to this submission.*
- **Publishing Route:** I intend to publish via the **traditional subscription route (no APC)**.
- **Funding & Competing Interests:** This research received no external grant funding, and the sole author declares no competing financial or non-financial interests.

**Suggested Independent Reviewers (Optional — to be confirmed in ACS Paragon Plus):**
1. `[Reviewer 1 Name, Institution, Email — Expertise: Protein Language Models / Data Leakage & Benchmarking]`
2. `[Reviewer 2 Name, Institution, Email — Expertise: Coronavirus Receptor Usage & Structural Virology]`
3. `[Reviewer 3 Name, Institution, Email — Expertise: Probability Calibration & Uncertainty Quantification in Molecular ML]`

Thank you for your time and consideration. I look forward to the opportunity to contribute this reproducible benchmarking and evaluation audit to the *Journal of Chemical Information and Modeling*.

Sincerely,

Thanh Hoang Nguyen  
Thuyloi University  
Ho Chi Minh City, Vietnam  
Email: `2351267263@e.tlu.edu.vn`  
ORCID: `0009-0004-2113-9607`  
Repository: https://github.com/NTHoang2103/coronaviridae-rbd-benchmark  
Zenodo Archive (`v1.1.0`): https://doi.org/10.5281/zenodo.25675957
