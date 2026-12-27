# Preprint (bioRxiv) Readiness & Target Journal Policy Comparison (`v1.1`)

- **Prepared:** `2026-12-27` (Phase 8 — Checkpoint 8.3)
- **Linked Manuscript:** [manuscript_final_v1.md](manuscript_final_v1.md) (`v1.1`, Abstract `≤ 275` words, `7` main figures, `4` main tables, `8` supplementary tables, `49` verified references)
- **Governing Policy Reminders:**
  1. **Verify Live Immediately Before Submission:** Article Processing Charges (APCs), institutional Read & Publish coverage, LMIC waiver country lists, supplementary/page charges, indexing status (SCIE/Scopus/PubMed), journal quartiles, and generative-AI disclosure rules change periodically and **must be confirmed directly on the official publisher portal on the day of submission**.
  2. **Q1/Q2 Is a Submission Target, Not a Guarantee:** Selecting a strong Q1/Q2 venue guides manuscript formatting and scoping; editorial triage, peer-review acceptance, and future quartile rank cannot be guaranteed.
  3. **Clear Cost Separation:** Traditional **subscription (Hybrid, \$0 APC)** routes and **fully Gold Open Access (APC-bearing)** routes are strictly separated below.

---

## 1. Preprint Readiness Assessment — bioRxiv (*openRxiv*)

| Audit Dimension | Current Project Status | Action / Caveat Before Upload |
|---|---|---|
| **Scientific & Biosafety Screening (DURC)** | **PASS — Low Risk.** bioRxiv conducts two-step screening (in-house completeness/plagiarism check + volunteer PI affiliate screening specifically inspecting for public harm, Dual-Use Research of Concern [DURC], or pathogen enhancement). Our locked `DEC-02` framing explicitly enforces a **strictly retrospective methodological benchmark** on previously published wet-lab measurements, with zero uncharacterized sequence screening, zero mutation proposals, zero residue hotspot inference, and zero epidemiological risk claims. | Include the explicit `DEC-02` Retrospective Biosafety Statement directly in the Abstract, Section 6, and bioRxiv submission notes to facilitate smooth affiliate screening. |
| **Copyright & Redistribution (`DEC-10`)** | **PASS.** Public package contains `0` GISAID sequences and excludes all `160/284` restricted raw publisher files (`data/raw/`). All shared metadata/outputs carry CC BY 4.0 and code carries MIT License. | Verify all co-authors agree to preprint posting prior to upload. |
| **License Selection** | Recommended: **CC BY 4.0** (aligns with `DATA_LICENSE.md` and funder OA norms; bioRxiv also offers CC BY-NC, CC BY-ND, CC BY-NC-ND, CC0, or All Rights Reserved). | Confirm compatibility with the chosen target journal's copyright/preprint policy (all 7 journals below explicitly permit bioRxiv preprints). |
| **DOI Permanence & Timing** | bioRxiv assigns a permanent Crossref `10.1101/` DOI that **cannot be deleted** once posted (new versions can be uploaded). | **Do not assume a fixed posting/DOI turnaround window**—affiliate screening duration varies, particularly for virology manuscripts. |

---

## 2. Target Journal Comparison Matrix

### Pathway A — Hybrid Journals with Traditional Subscription Route (\$0 APC)

Authors publish at **\$0 APC** under the traditional subscription model (with optional Green OA self-archiving per publisher embargo rules), OR optionally elect Gold Open Access by paying the publisher's hybrid APC (often covered if the corresponding author's institution holds a Read & Publish agreement).

| Target Journal (Publisher) | Publishing Model & Indicative Cost | Thematic & Scope Fit | bioRxiv Policy | Key Formatting / Portal Requirements |
|---|---|---|---|---|
| ***Journal of Chemical Information and Modeling* (JCIM)** *(American Chemical Society)* | **Hybrid:** **\$0 APC** (Subscription) or optional Gold OA (indicative ~\$4,500 USD; ACS Read & Publish available). Check ACS portal for current hybrid rates and zero-embargo/Green OA terms. | **Very High.** Strong home for protein ML benchmarking, representation learning, data leakage, uncertainty quantification, and OOD calibration studies. | **Permitted.** Disclose bioRxiv URL/DOI and major updates in Cover Letter; link published DOI after acceptance. | Structured or unstructured Abstract (~250 words; current draft fits); TOC/Abstract Graphic required at revision/acceptance (can adapt `Figure 1` overview panel); verify ACS AI-tool policy. |
| ***Journal of Molecular Biology* (JMB)** *(Elsevier)* | **Hybrid:** **\$0 APC** (Subscription + Green OA after embargo) or optional Gold OA (indicative hybrid APC several thousand USD; Elsevier Read & Publish available). | **High.** Well-suited when framed around coronavirus RBD structural anchoring, convergent `hACE2` vs `hDPP4` receptor biology, and computational validation standards. | **Permitted** (supports bioRxiv B2J direct transfer + anti-scooping protection). | Mandatory **Graphical Abstract** + **3–5 Highlights** (`≤ 85` chars each — drafted in `declarations_and_availability_v1.md`) + **strict Elsevier AI policy** (confirm exact compliance before submission). |
| ***Proteins: Structure, Function, and Bioinformatics*** *(Wiley)* | **Hybrid:** **\$0 APC** (Subscription) or optional Gold OA (indicative ~\$4,120 USD; Wiley Read & Publish available). | **High.** Dedicated focus on protein sequence/structure modeling, pLM evaluation, homology generalization, and functional benchmarks. | **Permitted.** Update bioRxiv record with final Wiley DOI upon publication. | Standard IMRaD format; verify optional color-in-print vs online-only (free) figure charges on Wiley portal. |

### Pathway B — Fully Gold Open Access Journals (APC Required Unless Covered/Waived)

All accepted articles publish immediately Open Access (typically CC BY 4.0). **There is no \$0 subscription route**; authors must fund the APC via grants, institutional Read & Publish / flat-fee agreements, or verified LMIC/fee-assistance waivers.

| Target Journal (Publisher) | Publishing Model & Indicative Cost | Thematic & Scope Fit | bioRxiv Policy | Key Formatting / Portal Requirements |
|---|---|---|---|---|
| ***PLOS Computational Biology*** *(PLOS)* | **Fully Gold OA (CC BY):** Indicative APC ~\$3,165 USD. Institutional flat-fee agreements + **Publication Fee Assistance (PFA)** / Research4Life Group A & B waivers/reductions (verify eligibility directly at submission). | **Very High.** Premier computational biology venue for reproducible benchmarking, leakage audits, calibration/abstention methods, and open science. | **Encouraged** (supports direct bioRxiv transfer). | Abstract **≤ 300 words** (current draft fits) + mandatory **Author Summary** (150–200 words — drafted in `declarations_and_availability_v1.md`); strict open-data/code mandate (fully met by `DEC-10` release). |
| ***Briefings in Bioinformatics*** *(Oxford Academic)* | **Fully Gold OA** *(transitioned from hybrid to Gold OA starting Vol. 25, Jan 2024 — no \$0 subscription option)*. Indicative APC ~\$3,885 USD; OUP Read & Publish, Developing Countries Initiative / EIFL automatic waivers/discounts, and discretionary waivers. | **Very High.** High visibility specifically for systematic bioinformatics benchmarks, ML evaluation methodology, and reproducible audit studies. | **Permitted.** | Verify current OUP country-tier automatic waiver list before submitting; Key Points (3–5 short bullets) typically requested. |
| ***Bioinformatics*** *(Oxford Academic / ISCB)* | **Fully Gold OA (CC BY):** Indicative APC ~\$3,989–\$4,376 USD (15% ISCB member discount; OUP Read & Publish & LMIC waivers). | **High** (with length adjustment). Strong algorithmic/methodology reputation and strict code reproducibility checks. | **Encouraged** (supports direct bioRxiv transfer). | **Strict length cap:** Original Papers limited to **~7 typeset pages (~5,000 words)** excluding references/supplement — would require trimming ~1,400 words from `manuscript_final_v1.md` into Supplementary Information; figures ≥ 350 DPI; Oxford SCIMED style. |
| ***NAR Genomics and Bioinformatics*** *(Oxford Academic)* | **Fully Gold OA:** Indicative APC ~\$2,400–\$2,766+ USD; OUP Read & Publish & LMIC waivers. | **Moderate–High.** Broad bioinformatics methodology & benchmark scope; lower list APC than flagship OUP titles. | **Permitted.** | Verify current scope alignment with protein/viral bioinformatics editors before submission. |

---

## 3. Recommended Decision Tree for the Authors

1. **If zero publication budget (\$0 APC) and no institutional Read & Publish / LMIC waiver:** Prioritize **Pathway A**, starting with ***Journal of Chemical Information and Modeling* (JCIM, ACS)** (best ML/benchmarking scope match, no page-limit trimming needed) or ***Journal of Molecular Biology* (JMB, Elsevier)** / ***Proteins* (Wiley)** via the **Traditional Subscription route (\$0 APC)**.
2. **If APC funding, institutional Read & Publish, or verified LMIC automatic waiver is available:** Prioritize **Pathway B**, starting with ***PLOS Computational Biology*** or ***Briefings in Bioinformatics*** (both fit full manuscript length and rigorous benchmark audit scope seamlessly), with ***Bioinformatics*** as an option if condensed to ~5,000 words.
3. **Preprint Sequence:** Mint the public GitHub release + Zenodo archival DOI first → verify `0` restricted files and `0` GISAID records → optionally post on **bioRxiv** (CC BY 4.0) → submit to the selected target journal referencing both the Zenodo DOI and bioRxiv DOI in [cover_letter_v1.md](cover_letter_v1.md).
