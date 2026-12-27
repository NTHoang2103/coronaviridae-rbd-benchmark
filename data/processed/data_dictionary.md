# Data Dictionary — Phase 2 Curated Dataset (`v1.1`)

- **Version:** `v1.1` (`DEC-11`; identical locked column schemas as `v1.0`)
- **Last Updated:** `2026-12-26`
- **Source of Truth for Schemas:** [src/curation/schemas.py](../../src/curation/schemas.py), [src/curation/reconcile_measurements.py](../../src/curation/reconcile_measurements.py), [src/curation/build_curated_dataset.py](../../src/curation/build_curated_dataset.py), [src/curation/validate_coordinates.py](../../src/curation/validate_coordinates.py)

---

## 1. Relational Overview

```mermaid
erDiagram
    source_manifest ||--o{ sequence_metadata : "source_id / source_doi"
    sequence_metadata ||--|| duplicate_mapping : "record_id (177/177 non-empty)"
    sequence_metadata ||--o{ wetlab_measurements : "record_id"
    duplicate_mapping }o--|| coronaviridae_rbd_benchmark_v1_1 : "unique_rbd_sequence_id (ACCEPTED & >=1 binary)"
    wetlab_measurements }o--o| coronaviridae_rbd_benchmark_v1_1 : "unique_rbd_sequence_id"
    sequence_metadata ||--o{ review_records : "record_id / unique_rbd_sequence_id"
    sequence_metadata ||--o{ excluded_records : "record_id (QUARANTINED)"
```

### Global Missing-Value & Semantic Conventions
- `NA`: Receptor not directly measured on `Homo sapiens` (`DEC-07`), or quantitative titration failed to fit (`MEAS-00045` HKU3-8). **Never** coerced to `0`.
- `CONFLICT`: Real disagreement between `1` and `0` or presence of `WEAK`/`AMBIGUOUS` call on `Homo sapiens` receptor (`DEC-07`). **Never** coerced to `1` or `0`.
- `UNKNOWN`: Biological metadata field (e.g., `collection_year`, `host_source_as_reported`) not reported in the primary source; never inferred (`Timeline 0.1 #4`).
- Empty string (`""`): Intentionally blank relational key when unavailable (e.g., `binds_*_assay_categories` when `n_measurements == 0`, or `unique_rbd_sequence_id` if an empty-sequence `REVIEW` record existed; `0` empty sequences in `v1.1`).
- Delimiter for multi-valued fields: semicolon (`;`) with sorted unique tokens (e.g., `biochemical_binding;functional_entry`, `SRC-W01;SRC-W02`).

---

## 2. Processed Tables (`data/processed/`)

### 2.1. `coronaviridae_rbd_benchmark_v1.1.csv` (87 rows, 20 columns)
Primary deduplicated retrospective benchmark table (1 row = 1 `ACCEPTED` unique natural RBD sequence with at least one strict binary label in `{1, 0}`). *(Prior `coronaviridae_rbd_benchmark_v1.0.csv` [82 rows] is preserved intact.)*

| Column | Type | Allowed Values / Format | Nullable | Rule | Description |
|---|---|---|---|---|---|
| `unique_rbd_sequence_id` | `string` (PK) | `RBD_<12 lowercase hex>` | No | `DEC-09` | Deterministic ID derived from the first 12 hex characters of SHA-256 of the uppercased `rbd_sequence`. |
| `representative_record_id` | `string` (FK) | `sequence_metadata.record_id` | No | `DEC-09` | Deterministic representative record selected inside the duplicate cluster (priority: status → repository → mapping → earliest publication year → `record_id`). |
| `virus_name` | `string` | Free text as reported | No | `DEC-03` | Virus/isolate name from the representative record; aliases across other papers are retained in `duplicate_mapping.csv`. |
| `representative_accession_id` | `string` | Public GenBank/RefSeq/GenBase/NGDC_GWH accession | No | `DEC-10` | Accession ID (with version where provided) of the representative sequence. Guaranteed non-GISAID. |
| `taxonomy_genus` | `enum` | `Alphacoronavirus`, `Betacoronavirus` | No | `DEC-03` | Coronavirus genus as verified from primary source and NCBI taxonomy. |
| `subgenus_or_clade` | `string` | Clade label as reported | No | `DEC-03` | Subgenus and/or phylogenetic clade (e.g., `Sarbecovirus (Clade 1b)`, `Merbecovirus (HKU5 lineage 2)`, `Setracovirus (HCoV-NL63)`). |
| `is_sars2_variant` | `bool_str` | `TRUE`, `FALSE` | No | `DEC-09` | Flags post-Wuhan-Hu-1 intraspecies SARS-CoV-2 VOC/VOI lineages (`FALSE` for all 87 `v1.1` rows). |
| `reference_anchor_id` | `enum` | `SARBECO_CLADE1B_SARS2`, `SARBECO_CLADE1A_SARS1`, `MERBECO_MERS`, `ALPHA_NL63` | No | `DEC-08` | Locked clade structural/sequence anchor used to define RBD boundaries. |
| `numbering_convention` | `string` | e.g., `native_spike_aligned_to_MERS_YP_009047204.1` | No | `DEC-08` | Coordinate system used to map the extracted RBD span. |
| `rbd_sequence` | `string` | `[ACDEFGHIKLMNPQRSTVWY]+` | No | `DEC-09` | Canonical extracted RBD amino-acid sequence (100% standard 20 amino acids; 0 ambiguous, 0 stop, 0 gaps; unique across table). |
| `rbd_length` | `integer` | `> 0` (observed: `136`–`259`) | No | `DEC-08` | Exact amino-acid length (`len(rbd_sequence)`), clade-specific. |
| `binds_hACE2` | `enum` | `1`, `0`, `NA`, `CONFLICT` | No | `DEC-07` | Strict consensus label against human ACE2 (`Q9BYF1`, *Homo sapiens*). |
| `binds_hACE2_assay_categories` | `string` | `;`-joined subset of `{biochemical_binding, functional_entry}` or `""` | Yes (`""`) | `DEC-06` | Assay categories contributing valid non-`NA` `hACE2` measurements. |
| `binds_hACE2_n_measurements` | `integer` | `>= 0` | No | `DEC-06` | Count of valid non-`NA` `Homo sapiens` `hACE2` measurements in `wetlab_measurements.csv`. |
| `binds_hDPP4` | `enum` | `1`, `0`, `NA`, `CONFLICT` | No | `DEC-07` | Strict consensus label against human DPP4 (`P27487`, *Homo sapiens*). |
| `binds_hDPP4_assay_categories` | `string` | `;`-joined subset of `{biochemical_binding, functional_entry}` or `""` | Yes (`""`) | `DEC-06` | Assay categories contributing valid non-`NA` `hDPP4` measurements. |
| `binds_hDPP4_n_measurements` | `integer` | `>= 0` | No | `DEC-06` | Count of valid non-`NA` `Homo sapiens` `hDPP4` measurements in `wetlab_measurements.csv`. |
| `earliest_publication_year` | `integer/string` | 4-digit year (observed: `2003`–`2025`) or `UNKNOWN` | No | `DEC-03` | Minimum `publication_year` across all records in the `unique_rbd_sequence_id` cluster (for Phase 3 Temporal split). |
| `record_status` | `enum` | `ACCEPTED` | No | Gate 2 | All rows in the main benchmark table are strictly `ACCEPTED`. |
| `dataset_version` | `string` | `v1.1` | No | `DEC-11` | Dataset release SemVer tag. |

---

### 2.2. `coronaviridae_rbd_benchmark_v1.1.fasta` (87 FASTA entries)
Canonical sequence file aligned 1-to-1 with `coronaviridae_rbd_benchmark_v1.1.csv` (wrapped at 80 characters per line).
- **Header grammar:** `><unique_rbd_sequence_id> | <representative_accession_id> | <reference_anchor_id> | hACE2=<binds_hACE2> | hDPP4=<binds_hDPP4> | <virus_name>`
- **Primary FASTA ID token (`SeqIO` `record.id`):** `unique_rbd_sequence_id` (`RBD_<12 hex>`).

---

### 2.3. `sequence_metadata.csv` (177 rows, 28 columns)
Source-level natural sequence table preserving every extracted isolate record (`161 ACCEPTED`, `14 REVIEW`, `2 QUARANTINED`; `0` empty sequences in `v1.1`).

| Column | Type | Description |
|---|---|---|
| `record_id` | `string` (PK) | Unique source-scoped sequence record identifier (e.g., `W07-LAN2020-SARS2`, `W05-BANAL_52`, `W06-GUO-RaTG15`). |
| `unique_rbd_sequence_id` | `string` (FK) | `RBD_<12 hex>` for all 177 sequence records in `v1.1`. |
| `source_id` | `enum` | Registered literature source ID (`SRC-W01`–`SRC-W15`). |
| `virus_name` | `string` | Virus/strain name as reported in `source_id`. |
| `accession_id` | `string` | Sequence accession as reported (`GenBank`/`RefSeq`/`GenBase`/`NGDC_GWH`/`GISAID`/`LITERATURE_CONSENSUS`). |
| `accession_repository` | `string` | Repository hosting `accession_id`. |
| `taxonomy_genus` | `enum` | `Alphacoronavirus`, `Betacoronavirus`, `Gammacoronavirus`, `Deltacoronavirus`, `UNKNOWN`. |
| `subgenus_or_clade` | `string` | Subgenus/clade reported by source. |
| `host_source_as_reported` | `string` | Reported natural host species or `UNKNOWN`. |
| `collection_year` | `string` | Reported sampling year or `UNKNOWN`. |
| `publication_year` | `integer` | Publication year of `source_doi`. |
| `sequence_origin_type` | `enum` | `natural_wildtype` for all 177 retained records (`DEC-04` excludes engineered/ancestral/DMS prior to this table). |
| `is_sars2_variant` | `bool_str` | `TRUE` / `FALSE` (`DEC-09`). |
| `full_spike_or_fragment` | `enum` | `full_spike` or `rbd_fragment`. |
| `reference_anchor_id` | `enum` | Clade Reference Anchor (`DEC-08`). |
| `rbd_start` | `integer` | 1-based start residue coordinate in `numbering_convention`. |
| `rbd_end` | `integer` | 1-based inclusive end residue coordinate in `numbering_convention`. |
| `numbering_convention` | `string` | Coordinate numbering convention (`native_spike_aligned_to_*` or `anchor_mapped_*`). |
| `annotation_source` | `string` | Relative path or source table from which the sequence was extracted. |
| `mapping_status` | `enum` | `EXACT`, `ALIGNED_VERIFIED`, `REVIEW`, `FAILED`. |
| `rbd_sequence` | `string` | Extracted RBD amino-acid sequence verbatim (never edited or padded). |
| `rbd_length` | `integer` | Character length of `rbd_sequence`. |
| `record_status` | `enum` | `ACCEPTED`, `REVIEW`, `QUARANTINED`. |
| `status_reason` | `string` | Semicolon-delimited audit trail of QC/governance outcomes. |
| `source_doi` | `string` | Verified DOI (`^10\.\d{4,9}/\S+$`). |
| `source_url` | `string` | Source landing/repository URL. |
| `retrieval_date` | `date` | ISO-8601 retrieval date (`2026-12-25` or `2026-12-26`). |
| `record_version` | `string` | Record schema/pipeline version (`v1.1`). |

---

### 2.4. `wetlab_measurements.csv` (449 rows, 17 columns)
Unmerged experimental evidence table (1 row = 1 published `DEC-06` assay measurement under a specific experimental condition; 100% linked to `unique_rbd_sequence_id` in `v1.1`).

| Column | Type | Allowed Values / Description |
|---|---|---|
| `measurement_id` | `string` (PK) | Unique sequential ID (`MEAS-00001`–`MEAS-00449`). |
| `record_id` | `string` (FK) | Links to `sequence_metadata.record_id`. |
| `unique_rbd_sequence_id` | `string` (FK) | Links to canonical RBD cluster (`100%` populated in `v1.1`). |
| `source_id` | `enum` | Registered source ID (`SRC-W01`–`SRC-W15`). |
| `source_doi` | `string` | Verified DOI matching parent record. |
| `target_receptor` | `enum` | `hACE2`, `hDPP4`. |
| `target_receptor_species` | `enum` | Strictly `Homo sapiens` (`DEC-03`, `DEC-07`). |
| `target_receptor_uniprot` | `enum` | `Q9BYF1` (`hACE2`) or `P27487` (`hDPP4`). |
| `assay_category` | `enum` | `biochemical_binding`, `functional_entry`. |
| `assay_method` | `enum` | `yeast_display`, `BLI`, `SPR`, `ELISA`, `flow_cytometry`, `co_IP`, `pull_down`, `VSV_pseudotype`, `lentivirus_pseudotype`, `live_virus`. |
| `construct_type` | `enum` | `soluble_RBD`, `chimeric_spike_RBD`, `full_length_spike`. |
| `experimental_conditions` | `string` | Cell line, expression mode, trypsin condition (e.g., `untreated` vs `+100 ug/mL trypsin`), and figure reference. |
| `quantitative_value` | `string` | Published quantitative readout or qualitative outcome verbatim (never averaged across units). |
| `unit` | `string` | Measurement unit (`-log10(KD_app_M)`, `fold_RLU_over_no_spike`, `RLU`, `M`, `nM`, `uM`, `qualitative`, etc.). |
| `reported_call` | `enum` | `1`, `0`, `WEAK`, `AMBIGUOUS`, `NA`. |
| `threshold_as_reported` | `string` | Threshold/decision criterion reported by the original paper. |
| `notes` | `string` | Background controls (e.g., `BHK-empty_mean`, `no_receptor_untreated`), expression scores, or aliases. |

---

### 2.5. `duplicate_mapping.csv` (177 rows, 7 columns)
Lossless cluster membership table linking every `sequence_metadata` record to its exact-identity `unique_rbd_sequence_id` (`104` clusters total; `42` clusters with size ≥ 2).

| Column | Type | Description |
|---|---|---|
| `unique_rbd_sequence_id` | `string` | Cluster key (`RBD_<sha256[:12]>`). |
| `rbd_sequence_sha256` | `string` | Full 64-char lowercase SHA-256 hex digest of uppercased `rbd_sequence`. |
| `record_id` | `string` (PK/FK) | Member `sequence_metadata.record_id`. |
| `source_id` | `enum` | Source ID of the member record. |
| `accession_id` | `string` | Member accession ID. |
| `virus_name` | `string` | Member virus/isolate name as reported in `source_id`. |
| `is_representative` | `bool_str` | `TRUE` for exactly 1 deterministic representative per `unique_rbd_sequence_id`, else `FALSE`. |

---

### 2.6. `source_manifest.csv` (284 rows, 12 columns)
Immutable provenance and cryptographic hash registry for all files in `data/raw/` (`278` from `*_20261225` + `6` newly retrieved public FASTAs in `SRC-W05_20261226` and `SRC-W06_20261226`).

| Column | Type | Description |
|---|---|---|
| `source_id` | `string` | `SRC-W01`–`SRC-W16`, `DB-01`–`DB-03`, or `ANCHORS`. |
| `source_doi` | `string` | Primary DOI for literature sources (or `N/A` for reference databases). |
| `source_pmid` | `string` | PubMed ID where applicable. |
| `source_url` | `string` | Retrieval URL. |
| `retrieval_date` | `date` | ISO-8601 date parsed from `<source_id>_<YYYYMMDD>` (`2026-12-25` or `2026-12-26`). |
| `record_version` | `string` | Raw snapshot version (`raw-20261225` or `raw-20261226`). |
| `relative_path` | `string` (PK) | POSIX path relative to `data/raw/` following `<source_id>_<YYYYMMDD>/...` (`DEC-11`). |
| `file_size_bytes` | `integer` | Exact byte size on disk. |
| `file_sha256` | `string` | 64-char lowercase SHA-256 hex digest verified read-only by `inspect_sources.py`. |
| `source_license` | `string` | Verified license string (e.g., `CC BY 4.0`, `CC BY-NC-ND 4.0`, `CC0`, `NCBI Public Domain`, `NGDC GWH Open Access`). |
| `redistribution_allowed` | `bool_str` | `TRUE` (`124` files) or `FALSE` (`160` files; always `FALSE` for GISAID and `CC BY-NC-ND 4.0`, `DEC-10`). |
| `notes` | `string` | File provenance notes and citation details. |

---

### 2.7. `review_records.csv` (58 rows, 7 columns)
Governance queue capturing every non-accepted sequence (`14`) and every receptor-level label conflict (`44`).

| Column | Type | Allowed Values / Description |
|---|---|---|
| `record_id` | `string` (FK) | Individual `REVIEW` record ID or representative `record_id` of a `CONFLICT` cluster. |
| `unique_rbd_sequence_id` | `string` | `RBD_<12 hex>`. |
| `source_id` | `string` | Contributing source ID(s), `;`-joined when multi-source. |
| `virus_name` | `string` | Reported or representative virus name. |
| `review_category` | `enum` | `sequence_coordinate_or_qc_review` (14), `label_conflict_hACE2` (41), `label_conflict_hDPP4` (3), or `sequence_missing_sequence` / `label_missing_both_receptors` (0). |
| `review_reason` | `string` | Structured audit details: sequence QC reason or `conflict_cause`, `dec07_reason`, `non_trypsin_diagnostic`, stratified labels, cluster aliases, and per-measurement evidence list. |
| `source_doi` | `string` | Contributing verified DOI(s), `;`-joined when multi-source. |

---

### 2.8. `excluded_records.csv` (102 rows, 6 columns)
Unified ledger of Stage 1 pre-extraction exclusions (`100`) and Stage 2 `QUARANTINED` records (`2`).

| Column | Type | Description |
|---|---|---|
| `record_id` | `string` (PK) | Unique identifier of excluded/quarantined entry. |
| `source_id` | `enum` | Registered source ID (`SRC-W01`–`SRC-W16`). |
| `virus_name` | `string` | Construct, strain, or candidate panel name. |
| `exclusion_rule_id` | `enum` | Governing Phase 1 decision: `DEC-04` (81), `DEC-05` (1), `DEC-07` (18), `DEC-10` (2). |
| `exclusion_reason` | `string` | Explicit justification for exclusion. |
| `source_doi` | `string` | Verified DOI of the source paper. |

---

### 2.9. `curation_log.csv` (7 rows, 11 columns)
Reproducible stage-by-stage provenance log covering Checkpoints 2.1 through 2.6 for `v1.1`.

| Column | Type | Description |
|---|---|---|
| `log_id` | `string` (PK) | Sequential curation step ID (`CUR-01`–`CUR-07`). |
| `checkpoint` | `string` | Phase 2 checkpoint number (`2.1`–`2.6`). |
| `stage` | `string` | Machine-readable pipeline stage name. |
| `script_path` | `string` | `;`-joined relative path(s) of executing script(s). |
| `input_artifact` | `string` | `;`-joined input path(s). |
| `output_artifact` | `string` | `;`-joined output path(s). |
| `input_count` | `integer` | Actual input record/file count observed at stage entry. |
| `output_count` | `integer` | Actual output record/file count produced by stage. |
| `decision_rules` | `string` | `;`-joined governing `DEC-*` identifiers. |
| `status` | `enum` | `COMPLETED` or `FAILED`. |
| `details` | `string` | Exact quantitative summary of stage outcomes. |

---

## 3. Key Intermediate Diagnostic Tables (`data/intermediate/`)

- **`reconciled_labels_v1.1.csv` (104 rows, 39 columns):** Full per-`unique_rbd_sequence_id` reconciliation matrix across `ACCEPTED` (88), `REVIEW` (14), and `QUARANTINED` (2) clusters, adding `binds_<rec>_reason`, `binds_<rec>_conflict_cause`, `binds_<rec>_biochemical_only`, `binds_<rec>_functional_only`, `binds_<rec>_untreated_diagnostic` (diagnostic only, never replacing `consensus_strict`), and strict binary eligibility flags (`has_strict_binary_hACE2`, `has_strict_binary_hDPP4`, `has_any_strict_binary_label`).
- **`coordinate_validation_report_v1.1.csv` (177 rows):** Pairwise BLOSUM62 alignment diagnostics (`anchor_coverage`, `anchor_identity`, `start_shift`, `end_shift`, `alphabet_clean`, `alphabet_issues`) from `validate_coordinates.py`.
- **`checkpoint2_{3,4,5,6}_*_summary_v1.1.json`:** Machine-readable JSON audit snapshots for `v1.1` (alongside preserved `*_v1.0.json` snapshots).
