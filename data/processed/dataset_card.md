# Dataset Card — Coronaviridae RBD Human Receptor Interaction Retrospective Benchmark (`v1.1`)

- **Dataset Name:** `coronaviridae_rbd_benchmark_v1.1`
- **Version:** `v1.1` (`DEC-11`, SemVer — minor release upgrading `v1.0` within identical locked schema; `v1.0` benchmark & intermediate snapshots preserved)
- **Release Date:** `2026-12-26`
- **Reporting Standard:** DOME Recommendations for Supervised Machine Learning Validation in Biology (Walsh et al., 2021, *Nature Methods*, DOI `10.1038/s41592-021-01205-4`, `LIT-ML02`)
- **Governing Phase 1 Decisions:** `DEC-01`–`DEC-12` ([docs/decisions_log.md](../../docs/decisions_log.md) `v1.3`, [docs/phase1_handover.md](../../docs/phase1_handover.md) `v1.1`)
- **Primary Quantitative Evidence:** [data/intermediate/checkpoint2_6_build_summary_v1.1.json](../intermediate/checkpoint2_6_build_summary_v1.1.json), [data/intermediate/checkpoint2_5_reconciliation_summary_v1.1.json](../intermediate/checkpoint2_5_reconciliation_summary_v1.1.json), [data/processed/curation_log.csv](curation_log.csv)

---

## 1. Purpose, Scope, and Biosafety Guardrails (`DEC-02`, `DEC-03`, `DEC-04`)

### 1.1. Intended Scientific Use
This curated dataset is a **retrospective bioinformatics benchmark** compiled strictly from published experimental (*wet-lab*) receptor-interaction measurements on natural *Coronaviridae* Spike Receptor-Binding Domains (RBDs) tested directly against human ACE2 (`hACE2`, UniProt `Q9BYF1`) or human DPP4 (`hDPP4`, UniProt `P27487`).

It is designed exclusively for:
1. Evaluating how classical ML and protein language model (pLM) benchmark metrics vary across retrospective splitting protocols (**Random**, **Sequence-similarity**, **Temporal**, and **Clade-held-out**) in Phase 3–4.
2. Quantifying sensitivity to duplicate sequences, cross-assay heterogeneity (*biochemical binding* vs *functional entry*), trypsin-dependent assay discrepancies, label uncertainty, and reference-database sequence similarity (*potential exposure proxy*, `DEC-12`) in Phase 5–6.

### 1.2. Prohibited Uses (`DEC-02` — Mandatory)
- **Do NOT** use this dataset or downstream pipelines to screen, rank, or predict receptor usage for uncharacterized or novel viral sequences.
- **Do NOT** use this dataset to design, optimize, mutate, or propose sequence alterations aimed at enhancing receptor binding, expanding host tropism, or altering infectivity.
- **Do NOT** infer biological hotspots for enhancement or interpret retrospective benchmark scores as epidemiological, spillover, or biosafety risk assessments.

---

## 2. Release Notes (`v1.0` → `v1.1`)

Per `DEC-11`, `v1.1` retains the exact locked `v1.0` schemas and all 12 Gate 1 decisions (`DEC-01`–`DEC-12`) while applying two verified pre-Gate 2 data audits documented in [docs/decisions_log.md](../../docs/decisions_log.md) `v1.3`:
1. **`SRC-W13` (Xiong et al., 2022, `PMC9734910` / `MOESM4`) extraction correction:** Removed 12 rows from `Fig. 1g` previously misclassified as `VSV_pseudotype` (primary XML caption confirms `Fig. 1f–g` is a Dual Split Protein [DSP] cell–cell syncytia fusion assay with 10 µg/mL TPCK-trypsin, no `Vector` control, and outside `DEC-06` `ALLOWED_ASSAY_METHODS`), and corrected `Fig. 1d` cell line metadata from HEK293T to verbatim `BHK-21`. This restored clean consensus labels for **`NeoCoV`** (`hACE2=1`, `hDPP4=0`) and **`MERS-CoV`** (`hACE2=0`, `hDPP4=1`) while keeping `PDF-2180` honestly `CONFLICT` due to Catanzaro 2025 untreated `WEAK` (`8.28`-fold).
2. **`SRC-W05` & `SRC-W06` public sequence retrieval (6 FASTAs, 2026-12-26):** Retrieved open GenBank/NGDC full-genome FASTAs into `data/raw/SRC-W05_20261226/` (`MZ937000.1` BANAL-52, `MZ937001.1` BANAL-103, `MZ937003.2` BANAL-236) and `data/raw/SRC-W06_20261226/` (`MT121216.1` Pangolin-CoV-GD, `MT072864.1` Pangolin-CoV-GX, and verified `GWHBAUP01000000` for RaTG15 sample `7909` via NGDC GWH API, correcting `GWHBAUM01000000` which corresponds to sample `7896`). Five sequences verified `ACCEPTED` (expanding Clade 1b from `2` to `7` benchmark RBDs, including `RaTG15` negative); `MT072864.1` (`Pangolin-CoV-GX`) carries 1 ambiguous residue `X` inside the RBD and therefore remains `REVIEW` per `DEC-09`.

---

## 3. Dataset Composition & Summary Statistics (`v1.1`)

All figures below are computed directly from the generated `v1.1` tables (logged in [checkpoint2_6_build_summary_v1.1.json](../intermediate/checkpoint2_6_build_summary_v1.1.json) and [checkpoint2_5_reconciliation_summary_v1.1.json](../intermediate/checkpoint2_5_reconciliation_summary_v1.1.json)):

### 3.1. Core Tables & Cryptographic Checksums (SHA-256)

| Artifact | Rows / Entries | Role | SHA-256 |
|---|---:|---|---|
| [coronaviridae_rbd_benchmark_v1.1.csv](coronaviridae_rbd_benchmark_v1.1.csv) | 87 | Deduplicated `ACCEPTED` natural RBD benchmark table (`≥1` strict binary label) | `8362a387fff79aba86376351b01ef0fcfd9c6c996da183a671e1987935c51a87` |
| [coronaviridae_rbd_benchmark_v1.1.fasta](coronaviridae_rbd_benchmark_v1.1.fasta) | 87 | Canonical FASTA matching CSV 1-to-1 (keyed by `unique_rbd_sequence_id`) | `d2e3408ab1b2ad01e3111b043de41cda073a9d0d1bb37b8c17ac678bcff991e4` |
| [sequence_metadata.csv](sequence_metadata.csv) | 177 | Full source-level sequence & coordinate metadata (`161 ACCEPTED`, `14 REVIEW`, `2 QUARANTINED`) | `8ba1f8dc4dd480cee0044406f0c0354f02f5d39ed98469579bd14014bbc0f95b` |
| [duplicate_mapping.csv](duplicate_mapping.csv) | 177 | Lossless mapping of all 177 sequence records to 104 `unique_rbd_sequence_id` clusters | `0de99e3d5b90a45e77fd44661798c67a4373b79d3906e5a973d670f71e3d4637` |
| [wetlab_measurements.csv](wetlab_measurements.csv) | 449 | Unmerged raw `DEC-06` wet-lab measurements by assay, construct, condition, value, and unit (100% linked to `unique_rbd_sequence_id`) | `9c3329f4da67702ca5664cf28c2c363acb6a1da2b6c22fb3af6d186b2ebb638f` |
| [review_records.csv](review_records.csv) | 58 | Governance queue: 14 sequence/coordinate `REVIEW` rows + 44 receptor-level `CONFLICT` rows | `171e07bcd6c7c643f577ef04eef1349d6bfed82b70e27f28297c7296e4d80fe4` |
| [excluded_records.csv](excluded_records.csv) | 102 | Full exclusion ledger (`81 DEC-04`, `1 DEC-05`, `18 DEC-07`, `2 DEC-10`) | `0eeb2ebf1f243d22b6420441edc9ce82fb9640ebfdd201e93ef79b88934a67f6` |
| [source_manifest.csv](source_manifest.csv) | 284 | Immutable SHA-256 inventory of all raw files under `data/raw/` (`278` from 2026-12-25 + `6` public FASTAs from 2026-12-26) | `70865492e5ced3824dcd3073569215c9a4649d43ac36151b9771bd2c97fb541e` |
| [curation_log.csv](curation_log.csv) | 7 | Reproducible stage-by-stage audit log (Checkpoints 2.1–2.6, `v1.1`) | `f1002036631b454c30c8b99f10f97eb7667a4ed0330f1ce33339d9f4667effa6` |

> **Note on `Rf1` (`RBD_5c2db269903f`):** 88 unique RBDs passed sequence and coordinate QC (`ACCEPTED` in `sequence_metadata.csv`). One unique RBD (`RBD_5c2db269903f`, `Rf1`) reconciled to `CONFLICT` on **both** `hACE2` and `hDPP4` (trypsin-dependent `WEAK` calls in `SRC-W02`) and therefore has zero strict binary labels; per [docs/phase1_handover.md](../../docs/phase1_handover.md) Section 3.3, it is held out of `coronaviridae_rbd_benchmark_v1.1.csv` and routed to [review_records.csv](review_records.csv), leaving **87** unique RBDs in the main benchmark table.

### 3.2. Taxonomic, Structural Anchor, and RBD Length Distribution (87 Benchmark RBDs)

Per `DEC-08`, no universal RBD boundary or length is imposed across *Coronaviridae*. Each sequence is anchored to its clade reference structure:

| Reference Anchor (`DEC-08`) | Genus / Lineage | Unique RBDs | Observed RBD Length (aa) | Representative Repositories |
|---|---|---:|---|---|
| `ALPHA_NL63` (`YP_003767.1`, `3KBH`, 481–616) | *Alphacoronavirus* (HCoV-NL63, HCoV-229E) | 2 | 136–138 | RefSeq (2) |
| `SARBECO_CLADE1A_SARS1` (`NP_828851.1`, `2AJF`, 306–527) | *Betacoronavirus* — *Sarbecovirus* (Clade 1a, 2, 3) | 33 | 204–222 | GenBank (31), RefSeq (2) |
| `SARBECO_CLADE1B_SARS2` (`YP_009724390.1`, `6M0J`, 319–541) | *Betacoronavirus* — *Sarbecovirus* (Clade 1b) | 7 | 219–223 | GenBank (5), RefSeq (1), NGDC_GWH (1) |
| `MERBECO_MERS` (`YP_009047204.1`, `4KR0`, 367–606) | *Betacoronavirus* — *Merbecovirus* | 45 | 224–259 | GenBank (41), RefSeq (3), GenBase (1) |
| **Total** | **2 Genera** (`2 Alpha`, `85 Beta`) | **87** | **136–259** | **GenBank (77), RefSeq (8), GenBase (1), NGDC_GWH (1); 0 GISAID** |

- **Intraspecies SARS-CoV-2 VOC/VOI count (`DEC-09`):** `0` (`is_sars2_variant=FALSE` for all 87 entries; ancestral SARS-CoV-2 Wuhan-Hu-1 `RBD_af5ee94d7b88`, representative `W02-Wuhan` / `YP_009724390.1`, consolidates 7 cross-source records in `duplicate_mapping.csv`).

### 3.3. Target Label Distribution (`DEC-06`, `DEC-07`)

Strict consensus (`consensus_strict`) across all 449 direct `Homo sapiens` measurements in [wetlab_measurements.csv](wetlab_measurements.csv):

| Target Receptor | Positive (`1`) | Negative (`0`) | Strict Binary Total (`1` + `0`) | `CONFLICT` (Routed to Review) | `NA` (Not Directly Measured) |
|---|---:|---:|---:|---:|---:|
| **`binds_hACE2`** (UniProt `Q9BYF1`) | **15** | **32** | **47** | 40 | 0 |
| **`binds_hDPP4`** (UniProt `P27487`) | **9** | **67** | **76** | 2 | 9 |

- **Joint binary coverage:** `36` unique RBDs have strict binary (`0`/`1`) labels on **both** `hACE2` and `hDPP4` (`24` `0/0`, `9` `1/0`, `3` `0/1`); `51` have a strict binary label on exactly one receptor (`34` `CONFLICT/0`, `6` `CONFLICT/1`, `5` `1/NA`, `4` `0/NA`, `1` `0/CONFLICT`, `1` `1/CONFLICT`).
- **Clade-level `hACE2` binary coverage across 87 benchmark RBDs:**
  - `ALPHA_NL63`: `1` pos (`HCoV-NL63`), `1` neg (`HCoV-229E`).
  - `SARBECO_CLADE1A_SARS1`: `7` pos, `16` neg (`10` conflict).
  - `SARBECO_CLADE1B_SARS2`: `5` pos (`SARS-CoV-2`, `BANAL-52`, `BANAL-103`, `BANAL-236`, `Pangolin-CoV-GD`), `1` neg (`RaTG15`), `1` conflict (`RaTG13`).
  - `MERBECO_MERS`: `2` pos (`NeoCoV`, `BtHKU5-CoV-2-441`), `14` neg (including `MERS-CoV`), `29` conflict.
- **Stratified assay breakdown (computed in [reconciled_labels_v1.1.csv](../intermediate/reconciled_labels_v1.1.csv) across all 88 `ACCEPTED` unique sequences):**
  - `biochemical_only` (`hACE2`): `14` pos, `32` neg, `1` conflict, `41` NA (`hDPP4`: `3` pos, `9` neg, `0` conflict, `76` NA).
  - `functional_entry_only` (`hACE2`): `14` pos, `30` neg, `40` conflict, `4` NA (`hDPP4`: `9` pos, `63` neg, `3` conflict, `13` NA).

### 3.4. Temporal Coverage (`earliest_publication_year` across 87 Benchmark RBDs)

| Year | 2003 | 2005 | 2013 | 2014 | 2017 | 2018 | 2020 | 2021 | 2022 | 2025 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Unique RBDs | 1 | 2 | 2 | 2 | 2 | 1 | 25 | 3 | 11 | 38 |

---

## 4. DOME Checklist Alignment (`LIT-ML02` — Data Pillar & Downstream Guidance)

1. **Data Provenance:** 100% of binary labels trace to peer-reviewed primary literature (`SRC-W01`–`SRC-W15`, covering 26 papers in [docs/literature_matrix.md](../../docs/literature_matrix.md)); candidate `SRC-W16` (`LIT-N01`, Jiang et al. 2024) was verified and excluded under `DEC-05` ([docs/decisions_log.md](../../docs/decisions_log.md) `v1.2`). All 284 raw files under `data/raw/` remain read-only and SHA-256 verified.
2. **Independence & Redundancy Control:** Exact RBD duplicates across papers/constructs (e.g., SARS-CoV-1 across 9 records, SARS-CoV-2 across 7, HKU5-1 and MERS-CoV across 6, WIV1 across 5) are collapsed to 1 row per `unique_rbd_sequence_id` in the benchmark CSV/FASTA while retaining complete cross-source traceability in [duplicate_mapping.csv](duplicate_mapping.csv). Downstream Phase 3 splits **must** additionally apply sequence-similarity clustering (e.g., MMseqs2/CD-HIT) because homologous non-identical RBDs exist within clades.
3. **Label Semantics & Non-Coercion:** Unmeasured receptors are explicitly `NA` (never imputed as `0`). Cross-assay, weak-call, and trypsin-dependent disagreements remain `CONFLICT` and are never coerced into binary labels (`DEC-07`). Evaluators in Phase 4 must mask `NA` and `CONFLICT` per target receptor when computing `hACE2` (`n=47`) and `hDPP4` (`n=76`) binary metrics.
4. **Exposure / Pretraining Terminology (`DEC-12`):** When comparing these 87 RBDs against UniRef50/UniRef90 or public sequence databases in Phase 3–5, report overlap strictly as **`reference-database similarity`** or **`potential exposure proxy`** unless an official model pretraining snapshot confirms exact inclusion.

---

## 5. Licensing & Redistribution Governance (`DEC-10`)

- **Public Benchmark Sequences (`coronaviridae_rbd_benchmark_v1.1.{csv,fasta}`):** 100% sourced from open public repositories (`77 GenBank`, `8 RefSeq`, `1 GenBase`, `1 NGDC_GWH`). **Zero GISAID (`EPI_ISL_*`) sequences** are included; the two GISAID-restricted records (`W01-31-Pangolin_GX_P2V_EPI_ISL_4105`, `W01-60-RmYN02_EPI_ISL_412977`) are `QUARANTINED` and logged in [excluded_records.csv](excluded_records.csv).
- **Restricted Literature Supplements (`CC BY-NC-ND 4.0`):** Raw supplemental files from `SRC-W11` (Catanzaro et al., 2025, DOI `10.1038/s41467-025-60286-3`) and other non-redistributable publisher PDFs/Excel files (`160/284` files marked `redistribution_allowed=FALSE` in [source_manifest.csv](source_manifest.csv)) **must NOT** be pushed to public repositories (GitHub/Zenodo). Only factual extracted measurements with full DOI citations and public NCBI/RefSeq/GenBase/NGDC sequences are included in `data/processed/`.

---

## 6. Known Limitations & Biases

1. **Sample Size & Class Imbalance:** Strict binary evaluation subsets remain modest and imbalanced (`hACE2`: `15` positive vs `32` negative; `hDPP4`: `9` positive vs `67` negative). Downstream Phase 4 reporting must prioritize PR-AUC, MCC, Macro-F1, and confidence intervals over accuracy, and must flag degenerate splits where a test fold lacks either class.
2. **Trypsin-Dependent Conflict Concentration:** Of the 41 `hACE2` conflicts across the 88 `ACCEPTED` unique sequences, 37 are driven solely by exogenous `+trypsin` pseudovirus conditions (`SRC-W02`, `SRC-W11`) producing `1` or `WEAK` where all untreated and biochemical assays are `0` (including branches of `HKU4`, `HKU5`, `ErinCoV`, and Clade 2 *Sarbecovirus*). These are intentionally retained as `CONFLICT` under `DEC-07` for researcher adjudication and Phase 6 sensitivity analysis rather than silently coerced.
3. **Taxonomic Skew & Remaining `REVIEW` Items:** *Alphacoronavirus* (`ALPHA_NL63`, `n=2`: HCoV-NL63, HCoV-229E) remains small; 11 SARS-CoV-1 partial yeast-display fragments (`SRC-W01`), `Pangolin_GD-consensus_Lam2020` (`SRC-W01`), `VsCoV-1` (`SRC-W12`), and `Pangolin-CoV-GX` (`MT072864.1`, containing 1 ambiguous `X` residue per `DEC-09`) remain in [review_records.csv](review_records.csv) rather than being edited or padded.
4. **Temporal Clustering:** Publication years cluster around `2020` (`n=25`, Letko et al. panel), `2022` (`n=11`), and `2025` (`n=38`, *Merbecovirus* panels), creating strong confounding between temporal cutoffs and taxonomic clades that must be explicitly analyzed in Phase 3–5.
