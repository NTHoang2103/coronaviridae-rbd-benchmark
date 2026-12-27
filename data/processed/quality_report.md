# Phase 2 Quality Control & Gate 2 Readiness Report (`v1.1`)

- **Dataset Version:** `v1.1` (`DEC-11`, upgrading `v1.0` with pre-Gate 2 data audit fixes; `v1.0` snapshots preserved)
- **Gate 2 Status:** `APPROVED (2026-12-26)` *(Bản dữ liệu `coronaviridae_rbd_benchmark_v1.1` đã khóa chính thức; sẵn sàng bước vào Read-only Audit đầu GĐ 3)*
- **Report Date:** `2026-12-26`
- **Governing Decisions:** `DEC-01`–`DEC-12` ([docs/decisions_log.md](../../docs/decisions_log.md) `v1.3`)
- **Evidence Sources & Logs (`v1.1`):**
  - [data/intermediate/checkpoint2_3_summary_v1.1.json](../intermediate/checkpoint2_3_summary_v1.1.json) / [logs/v1_1_extract.log](../../logs/v1_1_extract.log) / [logs/v1_1_coordinates.log](../../logs/v1_1_coordinates.log)
  - [data/intermediate/checkpoint2_4_qc_summary_v1.1.json](../intermediate/checkpoint2_4_qc_summary_v1.1.json) / [logs/v1_1_validate_records.log](../../logs/v1_1_validate_records.log)
  - [data/intermediate/checkpoint2_5_reconciliation_summary_v1.1.json](../intermediate/checkpoint2_5_reconciliation_summary_v1.1.json) / [logs/v1_1_reconcile_measurements.log](../../logs/v1_1_reconcile_measurements.log)
  - [data/intermediate/checkpoint2_6_build_summary_v1.1.json](../intermediate/checkpoint2_6_build_summary_v1.1.json) / [logs/v1_1_build_curated_dataset.log](../../logs/v1_1_build_curated_dataset.log)
  - [logs/v1_1_raw_audit.log](../../logs/v1_1_raw_audit.log) & [data/processed/curation_log.csv](curation_log.csv)

---

## 1. End-to-End Curation Funnel (`v1.1`)

```mermaid
flowchart TD
    R["data/raw/: 284 immutable files (278 2026-12-25 + 6 public FASTAs 2026-12-26)"] --> E["Extraction (SRC-W01..W15)"]
    E --> EX1["Stage 1 Excluded: 100 (81 DEC-04, 1 DEC-05 SRC-W16, 18 DEC-07)"]
    E --> S1["177 Natural Sequence Records + 449 DEC-06 Human Wet-lab Measurements"]
    S1 --> C["Coordinate & Sequence QC (DEC-08, DEC-09)"]
    C --> Q["2 QUARANTINED (GISAID DEC-10) -> excluded_records.csv (102 total)"]
    C --> RV["14 Sequence REVIEW (13 partial/consensus + 1 MT072864.1 X:1) -> review_records.csv"]
    C --> AC["161 ACCEPTED Sequence Records"]
    AC --> D["Exact Deduplication -> 88 ACCEPTED Unique RBDs (104 total unique; 0 empty)"]
    D --> M["Strict DEC-07 Reconciliation (449/449 linked measurements)"]
    M --> RF["1 HELD OUT: Rf1 (CONFLICT/CONFLICT) -> review_records.csv"]
    M --> B["Main Benchmark v1.1: 87 ACCEPTED Unique RBDs (CSV + FASTA)"]
```

| Stage | Metric | `v1.0` | `v1.1` | Audit Source (`v1.1`) |
|---|---|---:|---:|---|
| Raw Acquisition (`2.2`) | Immutable raw files in `data/raw/` & `source_manifest.csv` | 278 | **284** | `source_manifest.csv` |
| Extraction (`2.3`) | Stage 1 pre-extraction exclusions (`DEC-04`/`DEC-05`/`DEC-07`) | 100 | **100** | `excluded_records_stage1_v1.1.csv` |
| Extraction (`2.3`) | Extracted natural sequence records (`SRC-W01`–`SRC-W15`) | 177 | **177** | `extracted_sequences_v1.1.csv` |
| Extraction (`2.3`) | Extracted `DEC-06` `Homo sapiens` wet-lab measurements | 461 | **449** | `wetlab_measurements.csv` |
| Coordinate & Seq QC (`2.3`–`2.4`) | `ACCEPTED` / `REVIEW` / `QUARANTINED` sequence records | 156 / 19 / 2 | **161 / 14 / 2** | `sequence_metadata.csv` |
| Deduplication (`2.4`) | Records mapped → Unique RBDs (`ACCEPTED` / `REVIEW` / `QUARANTINED`) | 171 → 98 (83/13/2) | **177 → 104 (88/14/2)** | `duplicate_mapping.csv` |
| Reconciliation (`2.5`) | `review_records.csv` (`sequence` + `label conflicts`) | 65 (19 + 46) | **58 (14 + 44)** | `review_records.csv` |
| Reconciliation (`2.5`) | `excluded_records.csv` (`100` Stage 1 + `2` Stage 2 `DEC-10`) | 102 | **102** | `excluded_records.csv` |
| Benchmark Build (`2.6`) | Final `ACCEPTED` unique RBDs with ≥1 strict binary label | 82 | **87** | `coronaviridae_rbd_benchmark_v1.1.csv` |
| Benchmark Binary Labels | `binds_hACE2` (`1` / `0`) & `binds_hDPP4` (`1` / `0`) | 40 (10/30) & 76 (9/67) | **47 (15/32) & 76 (9/67)** | `checkpoint2_6_build_summary_v1.1.json` |

---

## 2. Coordinate Mapping & Sequence Integrity QC (`DEC-08`, `DEC-09`)

### 2.1. Coordinate Mapping Outcomes (`177` Sequence Records)
- `EXACT`: **24** (anchor self-matches / exact reference coordinates)
- `ALIGNED_VERIFIED`: **138** (full-length Spike BLOSUM62 alignment within clade-specific boundary & coverage envelope, including newly verified `BANAL-52`, `BANAL-103`, `BANAL-236`, `Pangolin-CoV-GD`, and `RaTG15`)
- `REVIEW`: **15** (13 partial RBD constructs/consensus fragments never padded + 1 `MT072864.1` `Pangolin-CoV-GX` containing `1` ambiguous residue `X` at RBD pos 197 per `DEC-09` + 1 GISAID partial construct `W01-31-Pangolin_GX_P2V_EPI_ISL_4105` also `QUARANTINED` under `DEC-10`)
- `FAILED`: **0**; empty sequences: **0**

### 2.2. Verification of Non-Universal, Clade-Specific RBD Boundaries (`DEC-08`)
Across the **87** benchmark RBDs in [coronaviridae_rbd_benchmark_v1.1.csv](coronaviridae_rbd_benchmark_v1.1.csv):

| Clade Reference Anchor | Anchor Span (aa) | Benchmark Unique RBDs | Observed Min–Max Length (aa) | Alphabet QC (`ACCEPTED`) |
|---|---|---:|---|---|
| `ALPHA_NL63` (`YP_003767.1`, `3KBH`) | `481–616` (136 aa) | 2 | `136–138` | 100% standard 20 AA (0 `X`, 0 `*`, 0 gaps) |
| `SARBECO_CLADE1A_SARS1` (`NP_828851.1`, `2AJF`) | `306–527` (222 aa) | 33 | `204–222` (reflects natural Clade 2 RBM deletions) | 100% standard 20 AA (0 `X`, 0 `*`, 0 gaps) |
| `SARBECO_CLADE1B_SARS2` (`YP_009724390.1`, `6M0J`) | `319–541` (223 aa) | 7 | `219–223` (`RaTG15` 219 aa; `BANAL`/SARS2/Pangolin-GD 223 aa) | 100% standard 20 AA (0 `X`, 0 `*`, 0 gaps) |
| `MERBECO_MERS` (`YP_009047204.1`, `4KR0`) | `367–606` (240 aa) | 45 | `224–259` | 100% standard 20 AA (0 `X`, 0 `*`, 0 gaps) |

---

## 3. Exact Duplicate Consolidation Audit (`DEC-09`, Gate 2 #4)

- **Mapping bijection:** `177/177` records in [sequence_metadata.csv](sequence_metadata.csv) map cleanly into **104** distinct `unique_rbd_sequence_id` clusters in [duplicate_mapping.csv](duplicate_mapping.csv) (`0` empty-sequence records).
- **Cluster integrity:**
  - `42` clusters have size ≥ 2; largest cluster size is `9` (`SARS-CoV-1`, `RBD_795a53ab437d`).
  - `mixed_anchor_clusters`: **0**; `mixed_status_clusters`: **0**; `review_fragment_substrings_of_accepted_rbds`: **0** (verified that `W01-29-Pangolin_GD_consensus_Lam202` differs from `MT121216.1` at position 519 `N/K`).
- **Benchmark uniqueness:** [coronaviridae_rbd_benchmark_v1.1.csv](coronaviridae_rbd_benchmark_v1.1.csv) and [coronaviridae_rbd_benchmark_v1.1.fasta](coronaviridae_rbd_benchmark_v1.1.fasta) contain **87** rows = **87** distinct `unique_rbd_sequence_id`s = **87** distinct `rbd_sequence` strings (**0 duplicates**).

---

## 4. Wet-lab Measurement & Label Semantics Audit (`DEC-06`, `DEC-07`)

### 4.1. Raw Measurement Preservation (`wetlab_measurements.csv`)
- **449** `DEC-06` measurements preserved completely unmerged across all **15** approved literature sources (`SRC-W01`–`SRC-W15`), after removing 12 misclassified DSP cell–cell fusion rows from `SRC-W13` `Fig. 1g` (`v1.1` audit fix).
- **100% human-receptor strictness & linkage:** `target_receptor_species == "Homo sapiens"` on `449/449` rows (`268 hACE2` / `Q9BYF1`, `181 hDPP4` / `P27487`); **449/449** rows linked to a canonical `unique_rbd_sequence_id`.
- **Assay diversity:** `86 biochemical_binding` (`46 yeast_display`, `16 BLI`, `12 flow_cytometry`, `5 SPR`, `4 pull_down`, `3 co_IP`) and `363 functional_entry` (`354 VSV_pseudotype`, `5 live_virus`, `4 lentivirus_pseudotype`).
- **Trypsin stratification:** `140` trypsin-treated vs `309` non-trypsin rows.

### 4.2. Strict Consensus Labels & Conflict Root-Cause Breakdown
Across the **88** `ACCEPTED` unique RBD sequences (`87` in benchmark + `1` `Rf1` held out):

| Label Status | `binds_hACE2` (88 ACCEPTED / 87 Benchmark) | `binds_hDPP4` (88 ACCEPTED / 87 Benchmark) |
|---|---:|---:|
| `1` (Consistent Positive) | 15 / 15 | 9 / 9 |
| `0` (Consistent Negative) | 32 / 32 | 67 / 67 |
| `CONFLICT` (Routed to `review_records.csv`) | 41 / 40 | 3 / 2 |
| `NA` (Not Directly Measured on Human Receptor) | 0 / 0 | 9 / 9 |

**Conflict Root-Cause Diagnosis (`44` receptor-level conflicts across `43` unique `ACCEPTED` RBDs):**

| Conflict Root Cause | `hACE2` Conflicts | `hDPP4` Conflicts | Representative Examples & Scientific Meaning |
|---|---:|---:|---|
| `trypsin_dependent_discrepancy` | 37 | 2 | All untreated & biochemical assays are `0`, while exogenous `+trypsin` pseudovirus (`SRC-W02`, `SRC-W11`) yields `1` or `WEAK` (e.g., `HKU4`, `HKU5`, `ErinCoV`, Clade 2 *Sarbecovirus*, `As6526`, `Rf1`). |
| `cross_assay_category_disagreement` | 2 | 0 | `EjCoV-3` (VSV entry `1` vs BLI `0` in `SRC-W12`); `LYRa11` (yeast-display `1` in `SRC-W01` vs VSV no-trypsin `0` / `+trypsin` `WEAK` in `SRC-W02`). |
| `weak_or_ambiguous_call_without_trypsin` | 2 | 1 | `RaTG13` on `hACE2` (`SRC-W01`/`W03` `1` vs `SRC-W06` BLI/VSV `WEAK`); `PDF-2180` on `hACE2` (`SRC-W13` `1` & `SRC-W11` `+trypsin` `1` vs `SRC-W11` untreated `WEAK` `8.28`-fold); `SARS-CoV-2 Wuhan` on `hDPP4` (`SRC-W03`/`W11` `0` vs `SRC-W02` Fig 3d `WEAK`). |
| `within_category_condition_disagreement` | 0 | 0 | Eliminated cleanly in `v1.1` after removing misclassified `SRC-W13` Fig 1g DSP fusion rows. |
| **Total** | **41** | **3** | **All 44 preserved in `review_records.csv`; 0 coerced.** |

---

## 5. Exclusion, Review, and Governance Audit (`DEC-04`, `DEC-05`, `DEC-10`)

- **Excluded Records ([excluded_records.csv](excluded_records.csv) — 102 rows):**
  - `DEC-04` (81): 27 `SRC-W01` ancestral reconstructions, 52 `SRC-W09` ancestral reconstructions + 1 `SRC-W09` engineered HKU5 mutant group, 1 `SRC-W13` engineered NeoCoV `T510F`.
  - `DEC-05` (1): `SRC-W16` (`LIT-N01`, Jiang et al. 2024, `PMC11894997`) excluded after full-text verification ([docs/decisions_log.md](../../docs/decisions_log.md) `v1.2`).
  - `DEC-07` (18): 6 `SRC-W04` unrescued BAC clones, 2 `SRC-W05` untested BANAL genomes, 1 `SRC-W14` Luo 2018 untested isolate (`845`), 4 `SRC-W15` Huynh 2012 RdRp fragments, 5 `SRC-W15` Tao 2017 surveillance-only genomes.
  - `DEC-10` (2): GISAID-restricted sequences `W01-31-Pangolin_GX_P2V_EPI_ISL_4105` (`EPI_ISL_410542`) and `W01-60-RmYN02_EPI_ISL_412977` (`EPI_ISL_412977`) quarantined and excluded from public benchmark redistribution.
- **Review Queue ([review_records.csv](review_records.csv) — 58 rows):**
  - `sequence_coordinate_or_qc_review` (14): `W01-29-Pangolin_GD_consensus_Lam202`, 11 `SRC-W01` partial SARS-CoV-1 RBD constructs (`318–517`), `W12-VsCoV_1` (`377–592`), and `W06-GUO-Pangolin_CoV_GX` (`MT072864.1`, `contains_ambiguous_aa(X:1)` per `DEC-09`).
  - `label_conflict_hACE2` (41) and `label_conflict_hDPP4` (3).
- **Raw Data Immutability:** `inspect_sources.py` verified **284/284** raw files against [source_manifest.csv](source_manifest.csv) (`278` untouched `2026-12-25` files + `6` newly archived `2026-12-26` public FASTAs) with `0` missing files, `0` untracked files, `0` SHA-256 mismatches (`Audit clean: True`, [logs/v1_1_raw_audit.log](../../logs/v1_1_raw_audit.log)).

---

## 6. Gate 2 Acceptance Checklist (`v1.1`)

### 6.1. Six Gate 2 Criteria (Automated Verification in `build_curated_dataset.py` & `tests/curation/`)

| Gate 2 Criterion | Status | Evidence |
|---|---|---|
| **1. 100% of binary labels in main analysis have traceable wet-lab sources** | **PASS** | All `47` `hACE2` binary labels and `76` `hDPP4` binary labels trace to `≥1` verified `Homo sapiens` measurement with valid DOI in `wetlab_measurements.csv`. |
| **2. 100% of main-analysis sequences have clear public accession/source** | **PASS** | `87/87` benchmark RBDs use public accessions (`77 GenBank`, `8 RefSeq`, `1 GenBase`, `1 NGDC_GWH`; `0 GISAID`, `0 UNKNOWN`) with valid DOIs. |
| **3. Every extracted sequence has verified clade mapping & coordinate convention; unverified routed out of `ACCEPTED`** | **PASS** | `87/87` benchmark RBDs have verified `reference_anchor_id`, integer `rbd_start`/`rbd_end`, `numbering_convention`, `mapping_status ∈ {EXACT, ALIGNED_VERIFIED}`, and 100% standard 20 AA; `14` `REVIEW` + `2` `QUARANTINED` held out. |
| **4. Zero duplicate sequences split across future partitions; source & repeat measurement mappings preserved** | **PASS** | `87` rows = `87` unique `rbd_sequence`s in `coronaviridae_rbd_benchmark_v1.1.{csv,fasta}`; `177` records preserved in `duplicate_mapping.csv`; `449` measurements in `wetlab_measurements.csv`. |
| **5. Contradictory/ambiguous/missing records are never coerced into `1` or `0`** | **PASS** | `44` receptor-level `CONFLICT`s routed to `review_records.csv`; `9` unmeasured `hDPP4` entries kept `NA`; `Rf1` (`CONFLICT/CONFLICT`) held out of main benchmark. |
| **6. Report states actual sample counts, exclusions, and reasons without target quotas** | **PASS** | Exact counts reported from actual `v1.1` outputs (`87` benchmark RBDs, `102` excluded, `58` review rows, `449` measurements) with limitations transparently documented. |

### 6.2. Timeline Section 8 Phase 2 Handover Checklist
- [x] Bản gốc `data/raw/` được bảo toàn và có [source_manifest.csv](source_manifest.csv) (284/284 SHA-256 khớp).
- [x] Sequence ID truy vết 100% về accession/nguồn gốc ([sequence_metadata.csv](sequence_metadata.csv)).
- [x] Tọa độ RBD và quy ước đánh số theo 4 mốc nhánh được ghi rõ (`DEC-08`).
- [x] Annotation/trình tự chưa chắc chắn (kể cả ký tự `X` ở `MT072864.1`) được gắn cờ `REVIEW`, không tự suy đoán ([review_records.csv](review_records.csv)).
- [x] Phép đo wet-lab giữ riêng theo assay/endpoint/đơn vị ([wetlab_measurements.csv](wetlab_measurements.csv)).
- [x] `NA` không bị biến thành nhãn âm tính `0` (`DEC-07`).
- [x] Duplicate mapping được bảo toàn ([duplicate_mapping.csv](duplicate_mapping.csv)) và không trùng lặp trong bảng benchmark.
- [x] Các bản ghi `ACCEPTED`, `REVIEW`, `QUARANTINED` được phân biệt chặt chẽ.
- [x] Bộ kiểm thử tự động (`tests/curation/`) chạy đầy đủ và lưu kết quả thực tế.
- [x] [quality_report.md](quality_report.md), [dataset_card.md](dataset_card.md) và [data_dictionary.md](data_dictionary.md) hoàn chỉnh cho `v1.1`.
- [x] **Người nghiên cứu duyệt Gate 2 trước khi bắt đầu GĐ 3** *(Đã phê duyệt chính thức ngày `2026-12-26` cho bản khóa `v1.1`).*
