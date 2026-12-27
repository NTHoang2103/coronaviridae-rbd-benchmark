# Internal Peer Review (3 Independent Perspectives) & Forensic Audit Report (`v1.1`)

- **Audit Target:** [manuscript_v1.md](manuscript_v1.md) (`v1.0`), [supplementary_information_v1.md](supplementary_information_v1.md) (`v1.1`), [references.bib](references.bib) (`49` entries), and [manuscript/tables/](tables/) (`Table 1–4`, `v1.1`)
- **Audit Date:** `2026-12-27` (Phase 8 — Checkpoint 8.1)
- **Governing Lock:** `DEC-01`–`DEC-12` ([docs/decisions_log.md](../docs/decisions_log.md) `v1.9`, Gate 1–4 Approved + Phase 7 Locked)
- **Overall Pre-Revision Editorial Verdict:** **Minor-to-Moderate Revision Required Prior to Submission** (Core scientific pipeline, statistical analyses, reproducibility manifests, and governance compliance are sound; however, forensic auditing uncovered **9 BibTeX metadata/author errors**, **3 minor numeric/ECE consistency items**, an **oversized 417-word Abstract**, **7 uncited Supplementary Tables (`Table S2–S8`)**, and an **under-developed Discussion** that must be resolved in Checkpoint 8.2 before external submission.)

---

## 1. Automated Forensic Audit Summary

### 1.1. Bibliography & DOI Verification (`49/49` Entries Audited Live)

All `46` DOI-bearing entries in `manuscript/references.bib` were queried programmatically against the live CrossRef REST API (`https://api.crossref.org/works/{doi}`), and the `3` proceedings/book-chapter entries without DOIs were verified directly against MIT Press CrossRef, PMLR, and NeurIPS proceedings endpoints:

- **DOI Resolution:** `46/46` (`100%`) resolved with `HTTP 200`, matching publication year, journal, and title overlap (`≥ 0.70`).
- **Citation Alignment:** `49/49` BibTeX keys cited 1-to-1 across manuscript and supplement (`0` dangling keys, `0` uncited keys).
- **CRITICAL DEFECTS FOUND (`12` entries requiring correction in Checkpoint 8.2):**
  1. **`Xia2025` (`10.1021/acs.biochem.4c00587`):** Draft listed **incorrect first-author given name** (`Xia, Yufeng and others`) and omitted volume/issue/pages. Verified CrossRef record: `Xia, Hui and Wei, Dacong and Guo, Zhihong and Chung, Lung Wa`, *Biochemistry*, Vol. `64`, No. `17`, pp. `3790--3800` (`2025`).
  2. **`Jiang2024` (`10.1016/j.bsheal.2024.09.002`):** Draft listed **incorrect first-author initial** (`Jiang, Y. and others`) and omitted volume/issue/pages. Verified CrossRef record: `Jiang, Qi and Wu, Xi and Dong, Fangyu and Qiao, Shan and Shi, Qiaoyun and Jian, Changyong and Chen, Chen and Zhou, Jiuyue and Wang, Youchun and Huang, Weijin`, *Biosafety and Health*, Vol. `6`, No. `5`, pp. `279--285` (`2024`).
  3. **`Liu2025` (`10.1038/s41564-025-02152-y`):** Draft truncated `13` authors down to `7` (without `and others`) and omitted `number = {11}` and `pages = {2860--2874}`.
  4. **Six additional silently truncated author lists (must be restored to full CrossRef author lists):**
     - `Ma2025` (`10.1016/j.cell.2024.12.031`): `16` vs `24` authors (`vol=188, issue=6, pages=1693--1710.e18`)
     - `Park2025` (`10.1016/j.cell.2024.12.032`): `12` vs `17` authors (`vol=188, issue=6, pages=1711--1728.e21`)
     - `Chen2025` (`10.1016/j.cell.2025.01.042`): `11` vs `25` authors (`vol=188, issue=6, pages=1729--1742.e16`)
     - `Catanzaro2025` (`10.1038/s41467-025-60286-3`): `4` vs `10` authors (`vol=16, issue=1`)
     - `Wang2023UniBind` (`10.1038/s41591-023-02483-5`): `16` vs `17` authors (`vol=29, issue=8, pages=2007--2018`)
     - `Walsh2021` (`10.1038/s41592-021-01205-4`): `8` vs `37` authors (`vol=18, issue=10, pages=1122--1127`)
  5. **Three non-DOI ML proceedings/chapter entries lacking persistent links:**
     - `Platt1999`: Verified live CrossRef chapter DOI `10.7551/mitpress/1113.003.0008` (*Advances in Large-Margin Classifiers*, MIT Press, pp. `61--74`; book release `2000`, original technical report `1999`).
     - `Guo2017`: Verified `HTTP 200` official PMLR URL `https://proceedings.mlr.press/v70/guo17a.html`.
     - `Geifman2017`: Verified `HTTP 200` official NeurIPS URL `https://proceedings.neurips.cc/paper/2017/hash/4a8423d5e91fda00bb7e46540e2b0cf1-Abstract.html`.

### 1.2. Data, Metric, Accession & Table Cross-Check

All counts, accessions, PDB anchors, and benchmark metrics in `manuscript_v1.md` were programmatically verified against locked `v1.1` CSV/JSON files (`coronaviridae_rbd_benchmark_v1.1.csv`, `wetlab_measurements.csv`, `duplicate_mapping.csv`, `review_records.csv`, `excluded_records.csv`, `source_manifest.csv`, `exposure_proxy_v1.1.csv`, `benchmark_oof_summary_v1.1.csv`, `protocol_shift_tests_v1.1.csv`, `exposure_similarity_correlations_v1.1.csv`, `calibration_results_v1.1.csv`, `abstention_risk_coverage_v1.1.csv`, `sensitivity_ablations_v1.1.csv`, `ablation_statistical_tests_v1.1.csv`, and `Table 1–4`):

- **Exact Matches Confirmed:**
  - Dataset & curation: `87` unique `ACCEPTED` natural RBDs (`77` GenBank, `8` RefSeq, `1` CNCB GenBase `C_AA085194.1`, `1` NGDC GWH `GWHBAUP01000000`, `0` GISAID); anchors `ALPHA_NL63` (`n=2`, `136–138` aa), `SARBECO_CLADE1A_SARS1` (`n=33`, `204–222` aa), `SARBECO_CLADE1B_SARS2` (`n=7`, `219–223` aa), `MERBECO_MERS` (`n=45`, `224–259` aa).
  - Wet-lab measurements: `449` rows (`268` `hACE2`, `181` `hDPP4`; `86` `biochemical_binding`, `363` `functional_entry`; `309` untreated/other, `140` `+trypsin`).
  - Strict consensus labels: `hACE2` `47` binary (`15` pos / `32` neg) + `40` `CONFLICT` (`36/40` trypsin-dependent); `hDPP4` `76` binary (`9` pos / `67` neg) + `9` `NA` + `2` `CONFLICT`; `36` strictly labeled on both.
  - Exclusions & review: `102` excluded (`81` `DEC-04`, `18` `DEC-07`, `2` `DEC-10`, `1` `DEC-05`), `58` review (`14` sequence QC, `41` `hACE2` conflict including `Rf1`, `3` `hDPP4` conflict including `Rf1`), `284` raw files (`124` `redistribution_allowed=TRUE`, `160` `FALSE`).
  - Pairwise homology & exposure proxy: median NN identity `97.31%` (`75/87 ≥ 80%`, `68/87 ≥ 90%`); `55/87` (`63.2%`) pre-`ESM-1b`, `58/87` (`66.7%`) pre-`ProtT5`, `72/87` (`82.8%`) pre-`ESM-2`; `37/87` (`42.5%`) publication-lag RBDs; `106/333` Spearman correlations FDR < 0.05 (`90/198` train–test NN, `16/135` `DEC-12` exposure proxy).
  - Phase 6 calibration, abstention, and ablations `A1`–`A4`: `763` Wilcoxon tests (`189` significant at family BH-FDR < 0.05), exact `Table 3` and `Table 4` metrics verified to 3–4 decimals.
- **DISCREPANCIES FOUND (`3` numeric/aggregation items requiring correction in Checkpoint 8.2):**
  1. **Section 3.3 `MCC` rounding typo (`L117`):** Prose states `plm_esm2_650m_rbfsvm` achieved `MCC +0.8554` on `hACE2` Clade LOCO; actual locked value in `benchmark_oof_summary_v1.1.csv` is **`+0.8552`** (`Δ = 0.0002`).
  2. **Section 3.3 `PR-AUC` upper bound typo (`L118`):** Prose states all 15 frozen pLM probes collapsed to `0.0702–0.1860` on `hDPP4 Sim-70`; actual locked range in `benchmark_oof_summary_v1.1.csv` is **`0.0702–0.1858`**.
  3. **Section 3.3 vs Table 3 uncalibrated ECE harmonization (`L119`):** Section 3.3 quoted Phase 5 seed-averaged per-model medians (`0.196`, `0.275`, `0.286`, `0.389`), whereas `Table 3` reports Phase 6 run-averaged mean 5-bin ECE (`0.192`, `0.248`, `0.303`, `0.340`; corresponding medians `0.163`, `0.260`, `0.278`, `0.357`). Section 3.3 must cite `Table 3`'s exact harmonized 5-bin mean ECE (`0.192`, `0.248`, `0.303`, `0.340`) directly so prose and Table 3 agree 100%.

### 1.3. Structural & Governance Audit

- **Word-count balance (`manuscript_v1.md` = `5,586` words):** Abstract (`417` words — **exceeds** standard 250–300 word journal ceilings), Introduction (`453` words — slightly compact), Materials & Methods (`1,551` words — strong), Results (`2,110` words — strong), Discussion (`436` words — **under-developed** for Q1/Q2 computational biology standards).
- **Supplementary Table cross-references:** `Table S1` is cited once (`L103`), while **`Table S2` through `Table S8` are never explicitly cited in the main text**.
- **Governance compliance (`DEC-02`, `DEC-10`, `DEC-12`):** `0` biosafety violations, `0` GISAID inclusions, `0` local absolute paths, and `confirmed pretraining leakage` appears solely inside an explicit `DEC-12` negation (`L74`).

---

## 2. Independent Internal Peer Review (3 Perspectives)

### Reviewer 1 — Virology, Structural Biology & RBD Annotation

**Summary Assessment:** The curation rigor is unusually strong for a computational coronavirus benchmark. Enforcing clade-specific structural anchors (`6M0J`, `2AJF`, `4KR0`, `3KBH`), excluding DMS/ancestral/engineered constructs, separating biochemical binding from pseudovirus entry, and refusing to collapse trypsin-dependent calls or `NA` values into binary classes address pervasive biological flaws in prior ML datasets.

- **[MAJOR — R1.1] Deepen biological interpretation of receptor asymmetry and convergent evolution in Discussion (within `DEC-02` bounds):** Section 4 currently summarizes methodological lessons in 436 words but barely explains *why* `hACE2` and `hDPP4` behave asymmetrically across ML models. Specifically, Discussion should contextualize at a high-level evolutionary scale (strictly without inferring residue hotspots or proposing mutations per `DEC-02`): (i) `hACE2` usage represents repeated convergent acquisition across phylogenetically distant lineages (*Sarbecovirus* Clades 1a/1b/3, *Merbecovirus* NeoCoV/MOW15-22/HKU5/HKU25, and $\beta$-sandwich *Alphacoronavirus* HCoV-NL63), providing multiple distinct evolutionary modes across clades, whereas known natural `hDPP4` usage in this curated corpus is restricted exclusively to two *Merbecovirus* sublineages (`MERS-CoV` and `HKU4`-like) separated at ~63.3% RBD identity; and (ii) why exogenous trypsin supplementation in pseudovirus entry assays (`36/40` `hACE2` conflicts) reflects proteolytic activation sensitivity rather than baseline biochemical `hACE2` binding affinity, justifying separate preservation (`DEC-06`/`DEC-07`).
- **[MINOR — R1.2] Clarify construct and assay-exclusion criteria in Section 2.1–2.3:** Briefly explain for virology readers why the 12 Dual Split Protein (DSP) cell–cell fusion assays from Xiong et al. (2022) were excluded from direct receptor binding/entry endpoints (fusion assays measure syncytia formation under exogenous protease rather than direct RBD–receptor attachment or viral entry) and why non-human receptor orthologs (bat/camel/civet ACE2/DPP4) are kept out of human-receptor consensus labels.
- **[MINOR — R1.3] Cite Supplementary Tables S1–S3 and S8 directly in Section 2:** Explicitly point readers to `Table S1` (87 RBDs), `Table S2` (449 unmerged wet-lab records), `Table S3` (duplicate mapping, 58 review records, 102 exclusions), and `Table S8` (284-file provenance ledger) at their exact Methods locations.

---

### Reviewer 2 — Machine Learning, Protein Language Models, Calibration & Selective Abstention

**Summary Assessment:** The 22-model suite, strict zero-leakage train-fold fitting (validated by adversarial test perturbation), post-hoc calibration benchmark, tie-safe AURC/E-AURC abstention analysis, and `A1`–`A4` ablations form a thorough, well-controlled evaluation paper. The discovery that tightening L2 regularization (`C=0.5 → 0.01`) *worsens* linear OOD false-positive rates on non-*Merbecovirus* sequences (`63.6% → 97.0%`) while localized `RBF-SVM` maintains `100%` specificity is a sharp, practically important insight.

- **[MAJOR — R2.1] Tighten Abstract to universal journal limits (`≤ 280` words):** At `417` words, the current Abstract exceeds the strict word caps of *JCIM* (~250 words), *Journal of Molecular Biology* (~250 words), *Briefings in Bioinformatics* (~250 words), *Bioinformatics* (~250–300 words), and *PLOS Computational Biology* (≤300 words). Condense to ~250–270 words while retaining exact dataset size (`87` RBDs, `449` assays), split inflation numbers, receptor asymmetry, Platt calibration gains, Combined abstention gains, and the mandatory retrospective `DEC-02` disclaimer.
- **[MAJOR — R2.2] Expand Discussion contextualizing pLM generalization, small-*n* representation limits, and practical deployment takeaways:** Engage directly with the broader protein ML benchmarking literature [@Park2012; @Walsh2021; @Teufel2023; @Bernett2024]: (i) contrast intra-species DMS fitness landscapes (high sequence density, smooth local neighborhood) against sparse cross-clade natural diversity (`n=47`/`76`, multi-fold divergence), explaining why high-dimensional frozen pLM embeddings (`1280-D`) can both capture remote cross-clade signals (`hACE2` LOCO) *and* fail catastrophically when positive support collapses to a single subgenus (`hDPP4` Sim-70 and Non-Merbeco); (ii) explain the geometric contrast between unbounded linear hyperplanes (`LogReg`, `MLP`) vs localized radial kernels (`RBF-SVM`) and distance-aware abstention under far-OOD shift; and (iii) discuss frozen mean-pooled embeddings versus sequence-level fine-tuning, LoRA, or structure-conditioned models (e.g., AlphaFold/ESMFold-derived complex features) as explicit future evaluation directions under identical leakage-controlled splits.
- **[MINOR — R2.3] Sharpen Section 3.2 phrasing on the `11/12` protocol-shift tests:** Line 109 currently reads as if all 12 tests were Random→Homology comparisons. Clarify accurately that **all 7/7** Random-to-homology/clade PR-AUC shifts were statistically significant (all FDR $\le 4.7 \times 10^{-4}$), and **11 of 12** pre-registered pairwise protocol-shift PR-AUC comparisons reached FDR < 0.05 (the sole non-significant shift being `hDPP4` Random vs `Temporal ≤2020`, `q = 0.900`).
- **[MINOR — R2.4] Clarify `A4` hyperplane-to-origin intuition cleanly:** In Section 3.7, ensure the explanation of why `C = 0.01` increases `plm_esm2_650m_logreg` FPR to `97.0%` notes clearly that under `class_weight="balanced"`, strong L2 weight shrinkage compresses $\|\mathbf{w}\|_2$ relative to the class-balanced intercept term, shifting the linear decision boundary so distant out-of-clade embeddings fall onto the positive half-space.

---

### Reviewer 3 — Biostatistics, Leakage Auditing, Reproducibility & Submission Governance

**Summary Assessment:** The cryptographic provenance locking (`SHA-256` manifests), zero omitted runs, exact Phase 4→6 bit-for-bit continuity (`max |Δp| = 0.000e+00`), `DEC-10` licensing quarantine (`0` GISAID, `160/284` restricted raw files excluded), and `DEC-12` non-causal exposure-proxy framing set a high bar for computational reproducibility. Several forensic details must be cleaned up before journal submission.

- **[MAJOR — R3.1] Repair all `12` BibTeX entries identified in the CrossRef/HTTP forensic audit:** Correct the wrong first-author names in `Xia2025` (`Xia, Hui...`) and `Jiang2024` (`Jiang, Qi...`), restore complete CrossRef author lists and missing volume/issue/pages in `Ma2025`, `Park2025`, `Chen2025`, `Catanzaro2025`, `Liu2025`, `Wang2023UniBind`, and `Walsh2021`, and attach verified persistent DOI/URL identifiers to `Platt1999`, `Guo2017`, and `Geifman2017`.
- **[MAJOR — R3.2] Eliminate all numeric/aggregation inconsistencies between prose, tables, and locked CSVs:** Fix `+0.8554 → +0.8552` (`plm_esm2_650m_rbfsvm` `hACE2` LOCO MCC), `0.1860 → 0.1858` (`hDPP4 Sim-70` pLM max PR-AUC), and harmonize Section 3.3 uncalibrated ECE with `Table 3` (`mean 5-bin ECE`: `0.192`, `0.248`, `0.303`, `0.340`), noting transparently in Methods that `Figure 5B` depicts per-model reliability curves while `Table 3` aggregates run-level 5-bin ECE across all 22 models.
- **[MINOR — R3.3] Add explicit in-text citations to `Table S4`–`Table S7` and normalize internal governance codes:** Cite `Table S4` (splits & exposure proxy), `Table S5` (full benchmark metrics & assay stratification), `Table S6` (protocol-shift tests, correlations, error stratification, hard cases), and `Table S7` (9,581-row ablation ledger & 763 statistical tests) in their exact Results sections. On first mention in Section 2, briefly define pre-registered decision codes (`DEC-01`–`DEC-12`) and source-group identifiers (`SRC-W01`–`SRC-W16`) as referring to the repository's pre-registered governance log (`docs/decisions_log.md`) and provenance manifest (`Table S8`) so external reviewers can follow seamlessly without prior project context.
- **[MINOR — R3.4] Explicit statistical power & multiplicity note for `A4` (`n=7`–`10` models):** In Section 2.7 / Section 4.2, explicitly state that paired two-sided Wilcoxon signed-rank tests over `n=7` models have a minimum possible unadjusted $p$-value of $2 / 2^7 = 0.0156$, which cannot survive strict BH-FDR across 54 simultaneous `A4a` family comparisons even when `6/7` or `7/7` models move directionally; distinguish `family-wise` vs `global` BH-FDR columns in `Table S7` so readers can judge both effect sizes and multiple-testing conservatism transparently.
- **[MINOR — R3.5] Add journal-compliant Declarations, AI-use transparency, and bioRxiv compatibility documentation:** Add standalone Cover Letter, Declarations (CRediT, Funding, Competing Interests, Ethics/Biosafety, AI-assisted workflow transparency template), Data/Code Availability Statement, target-journal & bioRxiv policy matrix, and end-to-end submission checklist in Checkpoint 8.3.

---

## 3. Consolidated Revision Action Tracker (Input to Checkpoint 8.2 & 8.3)

| Action ID | Source Review | Severity | Concrete Resolution Target | Target Checkpoint |
|---|---|---|---|---|
| `REV-01` | `R3.1` | **Critical** | Fix `Xia2025` (`Xia, Hui...`) and `Jiang2024` (`Jiang, Qi...`) author lists, volumes, issues, and pages in `manuscript/references.bib`. | Checkpoint 8.2 |
| `REV-02` | `R3.1` | **Major** | Restore full CrossRef author lists and missing volume/issue/pages for `Ma2025`, `Park2025`, `Chen2025`, `Catanzaro2025`, `Liu2025`, `Wang2023UniBind`, and `Walsh2021` in `references.bib`. | Checkpoint 8.2 |
| `REV-03` | `R3.1` | **Minor** | Add verified DOI/URL links to `Platt1999` (`10.7551/mitpress/1113.003.0008`), `Guo2017` (PMLR), and `Geifman2017` (NeurIPS) in `references.bib`. | Checkpoint 8.2 |
| `REV-04` | `R2.1` | **Major** | Condense Abstract from `417` words to `≤ 270` words (compatible with JCIM, JMB, Proteins, Briefings in Bioinformatics, Bioinformatics, PLOS Computational Biology, and bioRxiv). | Checkpoint 8.2 |
| `REV-05` | `R1.1`, `R2.2` | **Major** | Expand Introduction (~550–650 words) and Discussion (~1,000–1,200 words) covering biological receptor asymmetry, trypsin conflict biology, pLM generalization literature, linear vs RBF-SVM OOD geometry, frozen vs fine-tuned/structure-aware scope, and small-*n* Wilcoxon power (`R3.4`), strictly respecting `DEC-02` & `DEC-12`. | Checkpoint 8.2 |
| `REV-06` | `R3.2` | **Major** | Fix `+0.8554 → +0.8552`, `0.1860 → 0.1858`, and harmonize Section 3.3 uncalibrated ECE with `Table 3` (`0.192`, `0.248`, `0.303`, `0.340`). | Checkpoint 8.2 |
| `REV-07` | `R2.3` | **Minor** | Clarify Section 3.2 `7/7` Random→Homology/Clade vs `11/12` pairwise protocol-shift PR-AUC tests. | Checkpoint 8.2 |
| `REV-08` | `R1.2`, `R1.3`, `R3.3` | **Minor** | Add explicit main-text citations to all `Table S1`–`Table S8`, clarify DSP fusion exclusion & non-human ortholog exclusion, and introduce pre-registered `DEC-*` / `SRC-W*` IDs cleanly on first mention. | Checkpoint 8.2 |
| `REV-09` | `R2.4`, `R3.4` | **Minor** | Sharpen `A4` L2 boundary-to-origin explanation and add small-*n* Wilcoxon power + family vs global BH-FDR transparency note. | Checkpoint 8.2 |
| `REV-10` | `R3.5` | **Minor** | Update `supplementary_information_v1.md` to reference `manuscript_final_v1.md` and `decisions_log.md` `v1.9`/`v2.0`. | Checkpoint 8.2 |
| `REV-11` | `R3.5` | **Major** | Produce `manuscript/journal_and_preprint_options_v1.1.md`, `cover_letter_v1.md`, `declarations_and_availability_v1.md` (including optional Highlights & Author Summary templates), and `submission_checklist_v1.1.md`. | Checkpoint 8.3 |
| `REV-12` | `R3.5` | **Major** | Implement `tests/packaging/test_phase8_submission_readiness.py`, refresh `release_package_manifest_v1.1.json`, run full test suite (`tests/`), and lock `decisions_log.md` `v2.0`. | Checkpoint 8.4 |

---

## 4. Resolution Sign-Off (Checkpoints 8.2–8.4)

- **Status:** **ALL `12/12` ACTION ITEMS (`REV-01`–`REV-12`) RESOLVED (`2026-12-27`).**
- **Extended CrossRef Author-by-Author Audit (`46/46` DOI Entries):** Beyond the initial 9 author-count truncations (`REV-01`/`REV-02`), full author-by-author comparison against canonical CrossRef records additionally detected and repaired five subtle co-author name discrepancies (`Yan2021`: `Wang, Bing-Jie` → `Wang, Bing-Jun`; `Seifert2022`: `Norton, Emily B.` → `Norton, Elizabeth B.`; `Yang2014`: `Wang, Linfang` → `Wang, Lili`; `Xiong2022`: `Shi, Lu` → `Shi, Lulu`; `Taft2022`: `Overath, Margarita D.` → `Overath, Max D.`), yielding **100% CrossRef/proceedings-verified metadata across all `49/49` BibTeX entries** (`0` `and others`, `49/49` DOI or persistent URL, `0` unbalanced braces).
- **Final Manuscript Metrics ([manuscript_final_v1.md](manuscript_final_v1.md)):** Abstract `≤ 270` words (universally compatible with JCIM, JMB, Proteins, Briefings in Bioinformatics, Bioinformatics, PLOS Computational Biology, and bioRxiv), Discussion expanded to `~1,115` words, all `Figure 1–7`, `Table 1–4`, and `Table S1–S8` explicitly cited, and `100%` numeric agreement with locked `v1.1` tables and CSVs.
- **Submission Package Delivered:** [journal_and_preprint_options_v1.1.md](journal_and_preprint_options_v1.1.md), [cover_letter_v1.md](cover_letter_v1.md), [declarations_and_availability_v1.md](declarations_and_availability_v1.md), and [submission_checklist_v1.1.md](submission_checklist_v1.1.md), verified automatically by `tests/packaging/test_phase8_submission_readiness.py`.
