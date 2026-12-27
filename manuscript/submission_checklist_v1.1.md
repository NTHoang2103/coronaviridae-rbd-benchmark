# Pre-Submission & Public Release Checklist (`v1.1`)

- **Project:** *Coronaviridae* Spike RBD–Human Receptor Retrospective AI Benchmark (`v1.1`)
- **Prepared:** `2026-12-27` (Phase 8 — Checkpoint 8.3)
- **Purpose:** End-to-end verification checklist covering internal quality control, open-data licensing (`DEC-10`), GitHub/Zenodo release, optional bioRxiv preprint deposition, and target journal submission.

---

## Stage A — Author Metadata & Manuscript Finalization (Manual Author Input)

- [ ] Replace `[Author 1 Full Name...]`, `[Affiliations]`, `[Corresponding Author Email]`, and `[ORCID]` in [manuscript_final_v1.md](manuscript_final_v1.md) and [cover_letter_v1.md](cover_letter_v1.md).
- [ ] Complete CRediT roles, Funding, Competing Interests, and AI-Assisted Workflow Disclosure in [manuscript_final_v1.md](manuscript_final_v1.md) Section 7 and [declarations_and_availability_v1.md](declarations_and_availability_v1.md).
- [ ] Update copyright holder line in [LICENSE](../LICENSE) if naming specific authors/institution (currently neutral: `Coronaviridae RBD Retrospective Benchmark Authors`).
- [ ] Confirm every co-author has reviewed and approved `manuscript_final_v1.md`, `supplementary_information_v1.md`, `references.bib`, and the preprint/journal target choice.

---

## Stage B — Automated Scientific, Bibliographic & Governance Verification

- [ ] Run full repository test suite: `python -m unittest discover -s tests -t . -q` (confirm **100% PASS** across Phases 2–8, including `test_phase8_submission_readiness.py`).
- [ ] Run release package auditor: `python -m src.packaging.verify_release_package` (confirm `results/release_package_manifest_v1.1.json` passes `100%` of compliance checks: `0` GISAID, `0` local absolute paths, `.gitignore` excludes `data/raw/`, `23/23` upstream SHA-256 digests match).
- [ ] Confirm `data/raw/` remains untouched (`284/284` immutable files) and is **NOT** tracked by Git.
- [ ] Confirm `manuscript/references.bib` has `49/49` verified references (`0` `and others`, `49/49` DOI or persistent proceedings URL, `100%` cited 1-to-1).
- [ ] Visually inspect all 7 final figures (`results/figures/fig0..fig6_v1.1.{png,pdf}`) and confirm resolution matches target journal DPI rules (`≥ 300` DPI standard; `≥ 350` DPI for *Bioinformatics*).

---

## Stage C — Public GitHub Release & Zenodo Archival DOI (`DEC-10` Critical!)

- [ ] Initialize Git repository (if not yet initialized) and verify `git status --ignored` shows `data/raw/` is **completely ignored** (`160/284` files `redistribution_allowed=FALSE`, including `CC BY-NC-ND 4.0` `SRC-W11`, must **NEVER** be committed or pushed!).
- [ ] Perform a clean-clone CPU reproduction smoke check following [REPRODUCIBILITY.md](../REPRODUCIBILITY.md) (confirming Phases 3–7 outputs and tests pass without `data/raw/`).
- [ ] Create tagged public GitHub release (e.g., `v1.1.0`) and archive the exact tag via **Zenodo** to mint a permanent archival DOI.
- [ ] Insert the live GitHub URL and Zenodo DOI into [manuscript_final_v1.md](manuscript_final_v1.md) Section 5, [cover_letter_v1.md](cover_letter_v1.md), [declarations_and_availability_v1.md](declarations_and_availability_v1.md), and [README.md](../README.md).

---

## Stage D — Manuscript Rendering (DOCX / PDF / LaTeX)

- [ ] Export [manuscript_final_v1.md](manuscript_final_v1.md) with [references.bib](references.bib) into journal-required format (`.docx` or `.pdf`/`.tex`) using Pandoc (`--citeproc --bibliography=manuscript/references.bib --csl=<journal-style>.csl`) and embed `Table 1–4` (`manuscript/tables/table{1..4}_*_v1.1.md`).
- [ ] Export [supplementary_information_v1.md](supplementary_information_v1.md) to Supplementary PDF and bundle Supplementary Tables `S1`–`S8` per target journal upload guidelines.
- [ ] Inspect rendered PDF/DOCX page-by-page for math symbols ($\le$, $\ge$, $\Delta$, $\rho$, $\|\mathbf{w}\|_2$), italicized viral taxa (*Coronaviridae*, *Sarbecovirus*, *Merbecovirus*, *Alphacoronavirus*, *Homo sapiens*), table wrapping, and bibliography formatting.

---

## Stage E — Optional Preprint Posting (bioRxiv / *openRxiv*)

- [ ] Re-verify current bioRxiv submission & screening policies directly on `https://www.biorxiv.org/submit-a-manuscript`.
- [ ] Confirm bioRxiv compatibility with your chosen target journal (all 7 journals in [journal_and_preprint_options_v1.1.md](journal_and_preprint_options_v1.1.md) permit bioRxiv).
- [ ] Select **CC BY 4.0** license (or co-author-approved license) and include the explicit `DEC-02` Retrospective Biosafety Statement in the bioRxiv submission notes to streamline DURC affiliate screening.
- [ ] Wait for live bioRxiv DOI (`10.1101/...`; do not assume fixed screening turnaround time) and add the DOI to [cover_letter_v1.md](cover_letter_v1.md) before journal upload.

---

## Stage F — Target Journal Portal Live Policy Check & Submission

- [ ] **Re-verify live on the official publisher website on submission day:**
  - Exact publishing model (**Hybrid Subscription \$0 APC** vs **Gold OA APC**).
  - Exact current APC rate, institutional Read & Publish coverage, or LMIC/waiver eligibility (do not rely on cached/historical fees).
  - Any supplementary data, color-figure, or excess-page charges.
  - Current indexing status (SCIE/Scopus/PubMed) and journal scope/aims.
  - Exact generative-AI / AI-assisted tools policy (especially for Elsevier/JMB, ACS/JCIM, OUP, and PLOS).
- [ ] Confirm journal-specific required components:
  - *JCIM (ACS):* Abstract ≤ ~250 words, TOC/Abstract Graphic, bioRxiv disclosure in Cover Letter, Subscription (\$0 APC) vs OA selection.
  - *Journal of Molecular Biology (Elsevier):* Graphical Abstract, 3–5 Highlights (≤ 85 chars each — ready in `declarations_and_availability_v1.md`), Elsevier AI declaration, Subscription (\$0 APC) vs OA selection.
  - *PLOS Computational Biology (PLOS):* Abstract ≤ 300 words, Author Summary (150–200 words — ready in `declarations_and_availability_v1.md`), PFA/waiver or institutional billing selection.
  - *Briefings in Bioinformatics / Bioinformatics (OUP):* Verify OUP Gold OA APC / LMIC waiver or Read & Publish; if submitting *Bioinformatics* Original Paper, condense main text to ~5,000 words (~7 typeset pages) and verify figures ≥ 350 DPI.
- [ ] Upload final manuscript, high-res `Figure 1–7`, `Table 1–4`, `Supplementary Information`, `Cover Letter`, and `Declarations`; inspect final compiled submission proof PDF thoroughly before clicking **Submit**.
