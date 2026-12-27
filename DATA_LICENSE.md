# Data Licensing, Attribution, and Redistribution Policy (`DEC-10`)

This repository separates **original code** (MIT License, see `LICENSE`) from **curated scientific metadata, derived tables, and third-party primary source files** to ensure strict legal compliance for GitHub and Zenodo deposition (`DEC-10`).

---

## 1. Shareable Curated Artifacts (CC BY 4.0)

Subject to upstream attribution of all 15 primary peer-reviewed literature sources (`SRC-W01`–`SRC-W15`, 26 papers listed in `docs/literature_matrix.md`) and public sequence databases, the following original curated tables, split indices, frozen mean-pooled embeddings, benchmark results, figures, and documentation are released under **Creative Commons Attribution 4.0 International (CC BY 4.0)**:

| Path | Contents | Upstream Sequence / Provenance Basis |
|---|---|---|
| `data/processed/coronaviridae_rbd_benchmark_v1.1.{csv,fasta}` | 87 deduplicated natural *Coronaviridae* RBD sequences (`ACCEPTED`) with strict `hACE2`/`hDPP4` consensus labels | 77 NCBI GenBank (Public Domain), 8 NCBI RefSeq (Public Domain), 1 CNCB GenBase (Open Access), 1 NGDC GWH (Open Access); **0 GISAID sequences** |
| `data/processed/wetlab_measurements.csv` | 449 extracted factual human-receptor wet-lab assay calls with assay method, construct, condition, unit, and primary DOI | Factual scientific measurements extracted from 15 peer-reviewed sources with full DOI/PMID attribution |
| `data/processed/{sequence_metadata,duplicate_mapping,review_records,excluded_records,source_manifest,curation_log}.csv` | Full provenance, coordinate mapping (`DEC-08`), exact duplicate linkage (`DEC-09`), exclusion ledger, and SHA-256 source inventory | Derived metadata and audit records |
| `data/splits/*_v1.1.{csv,json,yaml,md}` | Locked BLOSUM62 identity matrix, clusters, 79 fixed train/test fold indices, and `DEC-12` exposure-proxy metadata | Derived from `coronaviridae_rbd_benchmark_v1.1` + public NCBI/UniProt/UniRef REST metadata |
| `data/embeddings/*_v1.1.{npz,json}` | Frozen mean-pooled RBD vector representations (`ESM-1b 650M`, `ProtT5-XL-U50`, `ESM-2 8M/150M/650M`) | Numerical embeddings of the 87 open public RBD sequences |
| `results/` | Benchmark metrics, predictions, Phase 5 statistical analyses, Phase 6 `ablation_results.csv`, publication figures (`fig0`–`fig6`), and manifests | Derived computational evaluation outputs |

---

## 2. Files Excluded from Public Redistribution (`DEC-10` — Mandatory)

The directory **`data/raw/`** (284 local archived files tracked in `data/processed/source_manifest.csv`) is **strictly excluded** from public GitHub/Zenodo distribution (enforced via `.gitignore` and automated verification in `src/packaging/verify_release_package.py`):

1. **Non-redistributable publisher & CC BY-NC-ND 4.0 raw supplements (`160/284` files marked `redistribution_allowed=FALSE` in `source_manifest.csv`):**
   - `70` files under `CC BY-NC-ND 4.0` (e.g., `SRC-W11`, Catanzaro et al., 2025, DOI `10.1038/s41467-025-60286-3`) — prohibits derivative redistribution of raw supplemental files; only factual extracted measurements with full DOI citations are shared in `data/processed/`.
   - `35` Springer Nature PMC OA/TDM, `17` Elsevier OA User License 1.0, `14` ASM Non-Commercial TDM, `7` PNAS, `6` CC BY-NC 4.0, `1` AAAS, and `10` commit/retrieval-restricted files.
2. **GISAID-restricted sequences (`DB-06`):**
   - **Zero** GISAID (`EPI_ISL_*`) sequences are packaged anywhere in `data/processed/`, `data/splits/`, or `data/embeddings/`. Two records available exclusively via GISAID (`EPI_ISL_410542`, `EPI_ISL_412977`) were quarantined during Phase 2 curation and recorded only by accession identifier and exclusion reason in `data/processed/excluded_records.csv`.

Researchers wishing to re-run Phase 2 raw extraction from scratch can retrieve the primary publications directly via the DOIs, PMIDs, and public accessions listed in `data/processed/source_manifest.csv` and `docs/data_sources_inventory.md`.

---

## 3. Responsible Use & Biosafety Scope (`DEC-02`)

All data and code in this repository are strictly for **retrospective bioinformatics benchmarking** of published experimental measurements, split design, data leakage auditing, calibration, and selective abstention. They must **not** be used to screen or rank uncharacterized viral sequences, design or optimize viral protein sequences, infer residue hotspots for receptor-binding enhancement, or derive epidemiological spillover risk assessments.
