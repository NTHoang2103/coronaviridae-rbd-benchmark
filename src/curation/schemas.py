"""Locked schemas, constants, reference anchors, and semantic validators.

All definitions strictly reflect Gate 1 approved decisions (DEC-01 to DEC-12)
documented in docs/decisions_log.md (v1.1) and docs/data_sources_inventory.md (v1.0).
"""

from __future__ import annotations

from dataclasses import dataclass
import re
from typing import Any, Iterable, Mapping, Sequence

# ---------------------------------------------------------------------------
# Versioning & Core Domain Constants (DEC-01, DEC-03, DEC-04, DEC-06, DEC-11)
# ---------------------------------------------------------------------------

PROJECT_DATASET_VERSION: str = "v1.1"

ALLOWED_TARGET_RECEPTORS: frozenset[str] = frozenset({"hACE2", "hDPP4"})
TARGET_RECEPTOR_UNIPROT: dict[str, str] = {
    "hACE2": "Q9BYF1",
    "hDPP4": "P27487",
}
REQUIRED_HUMAN_SPECIES: str = "Homo sapiens"

ALLOWED_ASSAY_CATEGORIES: frozenset[str] = frozenset(
    {"biochemical_binding", "functional_entry"}
)
ALLOWED_ASSAY_METHODS: frozenset[str] = frozenset(
    {
        "yeast_display",
        "BLI",
        "SPR",
        "ELISA",
        "flow_cytometry",
        "co_IP",
        "pull_down",
        "VSV_pseudotype",
        "lentivirus_pseudotype",
        "live_virus",
    }
)
ALLOWED_CONSTRUCT_TYPES: frozenset[str] = frozenset(
    {"soluble_RBD", "chimeric_spike_RBD", "full_length_spike"}
)

ALLOWED_SEQUENCE_ORIGIN_TYPES: frozenset[str] = frozenset(
    {
        "natural_wildtype",
        "ancestral_reconstructed",
        "engineered_mutant",
        "dms_variant",
        "chimeric_non_natural",
        "UNKNOWN",
    }
)
MAIN_BENCHMARK_ORIGIN_TYPES: frozenset[str] = frozenset({"natural_wildtype"})

ALLOWED_REPORTED_CALLS: frozenset[str] = frozenset(
    {"1", "0", "AMBIGUOUS", "WEAK", "NA"}
)
ALLOWED_CONSENSUS_LABELS: frozenset[str] = frozenset(
    {"1", "0", "NA", "CONFLICT"}
)
ALLOWED_RECORD_STATUSES: frozenset[str] = frozenset(
    {"ACCEPTED", "REVIEW", "QUARANTINED"}
)
ALLOWED_MAPPING_STATUSES: frozenset[str] = frozenset(
    {"EXACT", "ALIGNED_VERIFIED", "REVIEW", "FAILED"}
)
ALLOWED_GENERA: frozenset[str] = frozenset(
    {
        "Alphacoronavirus",
        "Betacoronavirus",
        "Gammacoronavirus",
        "Deltacoronavirus",
        "UNKNOWN",
    }
)

# QC alphabet constants (DEC-09)
STANDARD_AMINO_ACIDS: frozenset[str] = frozenset("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS_AMINO_ACIDS: frozenset[str] = frozenset("XBZJOU")

# Governance & licensing guards (DEC-10)
DISALLOWED_REDISTRIBUTION_REPOS: frozenset[str] = frozenset({"GISAID"})
NO_DERIVATIVE_LICENSE_MARKERS: tuple[str, ...] = ("NC-ND", "NO-DERIV", "ND 4.0")

# Regex validators
DOI_PATTERN = re.compile(r"^10\.\d{4,9}/\S+$")
SHA256_PATTERN = re.compile(r"^[0-9a-f]{64}$")
ISO_DATE_PATTERN = re.compile(r"^\d{4}-\d{2}-\d{2}$")
RAW_SOURCE_DIR_PATTERN = re.compile(r"^(SRC-W\d{2}|DB-\d{2}|ANCHORS)_(\d{8})$")


# ---------------------------------------------------------------------------
# Reference Anchors for Clade-Specific RBD Coordinates (DEC-08)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ReferenceAnchor:
    """Verified structural/sequence anchor for clade-specific RBD mapping."""

    anchor_id: str
    genus: str
    subgenus_or_clade: str
    reference_virus: str
    genome_accession: str
    spike_refseq: str
    uniprot_id: str
    pdb_id: str
    rbd_start: int
    rbd_end: int
    numbering_convention: str
    pfam_id: str
    interpro_id: str
    uses_betacov_rbd_pfam: bool
    notes: str

    @property
    def canonical_length(self) -> int:
        return self.rbd_end - self.rbd_start + 1


REFERENCE_ANCHORS: dict[str, ReferenceAnchor] = {
    "SARBECO_CLADE1B_SARS2": ReferenceAnchor(
        anchor_id="SARBECO_CLADE1B_SARS2",
        genus="Betacoronavirus",
        subgenus_or_clade="Sarbecovirus (Clade 1b)",
        reference_virus="SARS-CoV-2 (Wuhan-Hu-1)",
        genome_accession="NC_045512.2",
        spike_refseq="YP_009724390.1",
        uniprot_id="P0DTC2",
        pdb_id="6M0J",
        rbd_start=319,
        rbd_end=541,
        numbering_convention="SARS2_YP_009724390.1",
        pfam_id="PF09408",
        interpro_id="IPR018548",
        uses_betacov_rbd_pfam=True,
        notes="Canonical SARS-CoV-2 RBD (RBM 438-506; Lan et al. 2020).",
    ),
    "SARBECO_CLADE1A_SARS1": ReferenceAnchor(
        anchor_id="SARBECO_CLADE1A_SARS1",
        genus="Betacoronavirus",
        subgenus_or_clade="Sarbecovirus (Clade 1a/2/3)",
        reference_virus="SARS-CoV-1 (Tor2)",
        genome_accession="NC_004718.3",
        spike_refseq="NP_828851.1",
        uniprot_id="P59594",
        pdb_id="2AJF",
        rbd_start=306,
        rbd_end=527,
        numbering_convention="SARS1_NP_828851.1",
        pfam_id="PF09408",
        interpro_id="IPR018548",
        uses_betacov_rbd_pfam=True,
        notes="Canonical SARS-CoV-1 RBD (RBM 424-494; allows natural Clade 2/3 RBM deletions).",
    ),
    "MERBECO_MERS": ReferenceAnchor(
        anchor_id="MERBECO_MERS",
        genus="Betacoronavirus",
        subgenus_or_clade="Merbecovirus",
        reference_virus="MERS-CoV (HCoV-EMC/2012)",
        genome_accession="NC_019843.3",
        spike_refseq="YP_009047204.1",
        uniprot_id="K9N5Q8",
        pdb_id="4KR0",
        rbd_start=367,
        rbd_end=606,
        numbering_convention="MERS_YP_009047204.1",
        pfam_id="PF09408",
        interpro_id="IPR018548",
        uses_betacov_rbd_pfam=True,
        notes="Canonical MERS-CoV RBD (crystal core 377-588; cross-check 4QZV/7WPO/9C6O/9D32/9JJ6).",
    ),
    "ALPHA_NL63": ReferenceAnchor(
        anchor_id="ALPHA_NL63",
        genus="Alphacoronavirus",
        subgenus_or_clade="Setracovirus (HCoV-NL63)",
        reference_virus="HCoV-NL63",
        genome_accession="NC_005831.2",
        spike_refseq="YP_003767.1",
        uniprot_id="Q6Q1S2",
        pdb_id="3KBH",
        rbd_start=481,
        rbd_end=616,
        numbering_convention="NL63_YP_003767.1",
        pfam_id="PF01600",
        interpro_id="IPR002551",
        uses_betacov_rbd_pfam=False,
        notes="Beta-sandwich RBD fold (~136 aa; resolved 482-602 in 3KBH; lacks PF09408).",
    ),
}


# ---------------------------------------------------------------------------
# Approved Primary Literature Sources Registry (DEC-05)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class SourceRegistryEntry:
    """Verified wet-lab source entry from docs/data_sources_inventory.md."""

    source_id: str
    lit_ids: tuple[str, ...]
    primary_dois: tuple[str, ...]
    gate1_status: str  # "APPROVED" or "CANDIDATE_VERIFY_AT_G2"
    license_status: str


APPROVED_SOURCES: dict[str, SourceRegistryEntry] = {
    "SRC-W01": SourceRegistryEntry(
        "SRC-W01", ("LIT-S09",), ("10.1038/s41586-022-04464-z",), "APPROVED", "VERIFY_LICENSE_AT_COMMIT"
    ),
    "SRC-W02": SourceRegistryEntry(
        "SRC-W02", ("LIT-S05",), ("10.1038/s41564-020-0688-y",), "APPROVED", "VERIFY_LICENSE_AT_RETRIEVAL"
    ),
    "SRC-W03": SourceRegistryEntry(
        "SRC-W03", ("LIT-S11",), ("10.1371/journal.ppat.1010828",), "APPROVED", "CC BY 4.0"
    ),
    "SRC-W04": SourceRegistryEntry(
        "SRC-W04", ("LIT-S04",), ("10.1371/journal.ppat.1006698",), "APPROVED", "CC BY"
    ),
    "SRC-W05": SourceRegistryEntry(
        "SRC-W05",
        ("LIT-S10",),
        ("10.1038/s41586-022-04532-4", "10.1038/s41586-022-05048-7"),
        "APPROVED",
        "VERIFY_LICENSE_AT_RETRIEVAL",
    ),
    "SRC-W06": SourceRegistryEntry(
        "SRC-W06",
        ("LIT-S07", "LIT-S08"),
        ("10.1080/22221751.2021.1956373", "10.1038/s41559-021-01407-1"),
        "APPROVED",
        "VERIFY_LICENSE_AT_RETRIEVAL",
    ),
    "SRC-W07": SourceRegistryEntry(
        "SRC-W07",
        ("LIT-S01", "LIT-S02", "LIT-S03", "LIT-S06"),
        (
            "10.1038/nature02145",
            "10.1126/science.1116480",
            "10.1038/nature12711",
            "10.1038/s41586-020-2180-5",
        ),
        "APPROVED",
        "VERIFY_LICENSE_AT_RETRIEVAL",
    ),
    "SRC-W08": SourceRegistryEntry(
        "SRC-W08", ("LIT-M07",), ("10.1016/j.cell.2024.12.031",), "APPROVED", "VERIFY_LICENSE_AT_RETRIEVAL"
    ),
    "SRC-W09": SourceRegistryEntry(
        "SRC-W09", ("LIT-M08",), ("10.1016/j.cell.2024.12.032",), "APPROVED", "VERIFY_LICENSE_AT_RETRIEVAL"
    ),
    "SRC-W10": SourceRegistryEntry(
        "SRC-W10", ("LIT-M09",), ("10.1016/j.cell.2025.01.042",), "APPROVED", "VERIFY_LICENSE_AT_RETRIEVAL"
    ),
    "SRC-W11": SourceRegistryEntry(
        "SRC-W11", ("LIT-M10",), ("10.1038/s41467-025-60286-3",), "APPROVED", "CC BY-NC-ND 4.0"
    ),
    "SRC-W12": SourceRegistryEntry(
        "SRC-W12", ("LIT-M11",), ("10.1038/s41564-025-02152-y",), "APPROVED", "VERIFY_LICENSE_AT_RETRIEVAL"
    ),
    "SRC-W13": SourceRegistryEntry(
        "SRC-W13", ("LIT-M06",), ("10.1038/s41586-022-05513-3",), "APPROVED", "VERIFY_LICENSE_AT_RETRIEVAL"
    ),
    "SRC-W14": SourceRegistryEntry(
        "SRC-W14",
        ("LIT-M01", "LIT-M02", "LIT-M03", "LIT-M04", "LIT-M05"),
        (
            "10.1038/nature12005",
            "10.1038/nature12328",
            "10.1073/pnas.1405889111",
            "10.1016/j.chom.2014.08.009",
            "10.1128/JVI.00116-18",
        ),
        "APPROVED",
        "VERIFY_LICENSE_AT_RETRIEVAL",
    ),
    "SRC-W15": SourceRegistryEntry(
        "SRC-W15",
        ("LIT-A01", "LIT-A02", "LIT-A03", "LIT-A04"),
        (
            "10.1073/pnas.0409465102",
            "10.1073/pnas.0908837106",
            "10.1128/JVI.00906-12",
            "10.1128/JVI.01953-16",
        ),
        "APPROVED",
        "VERIFY_LICENSE_AT_RETRIEVAL",
    ),
    "SRC-W16": SourceRegistryEntry(
        "SRC-W16",
        ("LIT-N01",),
        ("10.1016/j.bsheal.2024.09.002",),
        "CANDIDATE_VERIFY_AT_G2",
        "VERIFY_LICENSE_AT_RETRIEVAL",
    ),
}


# ---------------------------------------------------------------------------
# Required Table Schemas (docs/data_sources_inventory.md Section 3 & Timeline)
# ---------------------------------------------------------------------------

SOURCE_MANIFEST_COLUMNS: tuple[str, ...] = (
    "source_id",
    "source_doi",
    "source_pmid",
    "source_url",
    "retrieval_date",
    "record_version",
    "relative_path",
    "file_size_bytes",
    "file_sha256",
    "source_license",
    "redistribution_allowed",
    "notes",
)

SEQUENCE_METADATA_COLUMNS: tuple[str, ...] = (
    "record_id",
    "unique_rbd_sequence_id",
    "source_id",
    "virus_name",
    "accession_id",
    "accession_repository",
    "taxonomy_genus",
    "subgenus_or_clade",
    "host_source_as_reported",
    "collection_year",
    "publication_year",
    "sequence_origin_type",
    "is_sars2_variant",
    "full_spike_or_fragment",
    "reference_anchor_id",
    "rbd_start",
    "rbd_end",
    "numbering_convention",
    "annotation_source",
    "mapping_status",
    "rbd_sequence",
    "rbd_length",
    "record_status",
    "status_reason",
    "source_doi",
    "source_url",
    "retrieval_date",
    "record_version",
)

WETLAB_MEASUREMENTS_COLUMNS: tuple[str, ...] = (
    "measurement_id",
    "record_id",
    "unique_rbd_sequence_id",
    "source_id",
    "source_doi",
    "target_receptor",
    "target_receptor_species",
    "target_receptor_uniprot",
    "assay_category",
    "assay_method",
    "construct_type",
    "experimental_conditions",
    "quantitative_value",
    "unit",
    "reported_call",
    "threshold_as_reported",
    "notes",
)

DUPLICATE_MAPPING_COLUMNS: tuple[str, ...] = (
    "unique_rbd_sequence_id",
    "rbd_sequence_sha256",
    "record_id",
    "source_id",
    "accession_id",
    "virus_name",
    "is_representative",
)

BENCHMARK_DATASET_COLUMNS: tuple[str, ...] = (
    "unique_rbd_sequence_id",
    "representative_record_id",
    "virus_name",
    "representative_accession_id",
    "taxonomy_genus",
    "subgenus_or_clade",
    "is_sars2_variant",
    "reference_anchor_id",
    "numbering_convention",
    "rbd_sequence",
    "rbd_length",
    "binds_hACE2",
    "binds_hACE2_assay_categories",
    "binds_hACE2_n_measurements",
    "binds_hDPP4",
    "binds_hDPP4_assay_categories",
    "binds_hDPP4_n_measurements",
    "earliest_publication_year",
    "record_status",
    "dataset_version",
)

REVIEW_RECORDS_COLUMNS: tuple[str, ...] = (
    "record_id",
    "unique_rbd_sequence_id",
    "source_id",
    "virus_name",
    "review_category",
    "review_reason",
    "source_doi",
)

EXCLUDED_RECORDS_COLUMNS: tuple[str, ...] = (
    "record_id",
    "source_id",
    "virus_name",
    "exclusion_rule_id",
    "exclusion_reason",
    "source_doi",
)


# ---------------------------------------------------------------------------
# Pure Validation & Semantic Reconciliation Functions (DEC-04, DEC-07, DEC-10)
# ---------------------------------------------------------------------------


def validate_columns(
    actual_columns: Iterable[str], required_columns: Sequence[str]
) -> list[str]:
    """Return sorted list of required column names missing from actual_columns."""
    actual_set = set(actual_columns)
    return [col for col in required_columns if col not in actual_set]


def is_eligible_origin(sequence_origin_type: str) -> bool:
    """Return True iff sequence origin is permitted in the main benchmark (DEC-04)."""
    return sequence_origin_type in MAIN_BENCHMARK_ORIGIN_TYPES


def validate_source_manifest_row(
    row: Mapping[str, Any],
) -> tuple[list[str], list[str]]:
    """Validate provenance and licensing fields of a source_manifest row.

    Returns:
        (errors, warnings): errors block acceptance; warnings flag governance rules.
    """
    errors: list[str] = []
    warnings: list[str] = []

    missing = validate_columns(row.keys(), SOURCE_MANIFEST_COLUMNS)
    if missing:
        errors.append(f"Missing required manifest columns: {', '.join(missing)}")
        return errors, warnings

    source_id = str(row["source_id"]).strip()
    if source_id not in APPROVED_SOURCES and not re.match(
        r"^(DB-\d{2}|ANCHORS)$", source_id
    ):
        errors.append(f"Unregistered source_id: {source_id!r}")

    source_doi = str(row["source_doi"]).strip()
    if source_id.startswith("SRC-W"):
        if not DOI_PATTERN.match(source_doi):
            errors.append(f"Invalid or missing source_doi for {source_id}: {source_doi!r}")

    retrieval_date = str(row["retrieval_date"]).strip()
    if not ISO_DATE_PATTERN.match(retrieval_date):
        errors.append(
            f"Invalid retrieval_date (expected YYYY-MM-DD): {retrieval_date!r}"
        )

    sha = str(row["file_sha256"]).strip().lower()
    if not SHA256_PATTERN.match(sha):
        errors.append(f"Invalid file_sha256 (expected 64 lowercase hex chars): {sha!r}")

    rel_path = str(row["relative_path"]).strip()
    if not rel_path:
        errors.append("Empty relative_path in source manifest.")

    license_str = str(row["source_license"]).strip()
    if not license_str:
        errors.append("Empty source_license in source manifest.")

    redist = str(row["redistribution_allowed"]).strip().upper()
    if "GISAID" in source_id.upper() or "GISAID" in license_str.upper():
        if redist != "FALSE":
            errors.append(
                "DEC-10 violation: GISAID sources must set redistribution_allowed=FALSE."
            )
    if any(marker in license_str.upper() for marker in NO_DERIVATIVE_LICENSE_MARKERS):
        if redist == "TRUE":
            errors.append(
                "DEC-10 violation: ND-licensed raw supplements must not set redistribution_allowed=TRUE."
            )
        warnings.append(
            f"Restricted ND license detected ({license_str}); extract factual measurements + DOI only."
        )

    return errors, warnings


def reconcile_receptor_calls(
    measurements: Sequence[Mapping[str, Any]],
    target_receptor: str,
) -> tuple[str, str, tuple[str, ...], int]:
    """Reconcile wet-lab measurements into a strict benchmark label (DEC-06, DEC-07).

    Rules enforced:
      - Only measurements matching `target_receptor` AND
        `target_receptor_species == "Homo sapiens"` are eligible.
      - Missing or non-human-only evidence ALWAYS resolves to "NA" (never "0").
      - Disagreement between positive ("1") and negative ("0"), or presence of
        "AMBIGUOUS"/"WEAK" calls, resolves to "CONFLICT" for human review
        (never silently coerced or averaged into "1" or "0").

    Returns:
        (consensus_label, reason, sorted_assay_categories, n_valid_human_measurements)
    """
    if target_receptor not in ALLOWED_TARGET_RECEPTORS:
        raise ValueError(
            f"Unsupported target_receptor {target_receptor!r}; expected one of {sorted(ALLOWED_TARGET_RECEPTORS)}"
        )

    valid_rows: list[Mapping[str, Any]] = []
    for row in measurements:
        if str(row.get("target_receptor", "")).strip() != target_receptor:
            continue
        species = str(row.get("target_receptor_species", "")).strip()
        if species != REQUIRED_HUMAN_SPECIES:
            continue
        call = str(row.get("reported_call", "")).strip()
        if call not in ALLOWED_REPORTED_CALLS:
            raise ValueError(
                f"Invalid reported_call {call!r}; expected one of {sorted(ALLOWED_REPORTED_CALLS)}"
            )
        if call == "NA":
            continue
        assay_cat = str(row.get("assay_category", "")).strip()
        if assay_cat not in ALLOWED_ASSAY_CATEGORIES:
            raise ValueError(
                f"Invalid assay_category {assay_cat!r}; expected one of {sorted(ALLOWED_ASSAY_CATEGORIES)}"
            )
        valid_rows.append(row)

    if not valid_rows:
        return ("NA", "no_direct_human_receptor_measurement", (), 0)

    calls = {str(r["reported_call"]).strip() for r in valid_rows}
    assay_categories = tuple(sorted({str(r["assay_category"]).strip() for r in valid_rows}))
    n_meas = len(valid_rows)

    if "AMBIGUOUS" in calls or "WEAK" in calls:
        return (
            "CONFLICT",
            "weak_or_ambiguous_measurement_requires_review",
            assay_categories,
            n_meas,
        )

    if "1" in calls and "0" in calls:
        return (
            "CONFLICT",
            "disagreement_between_positive_and_negative_measurements",
            assay_categories,
            n_meas,
        )

    if calls == {"1"}:
        return ("1", "consistent_positive", assay_categories, n_meas)

    if calls == {"0"}:
        return ("0", "consistent_negative", assay_categories, n_meas)

    return ("CONFLICT", "unexpected_call_combination", assay_categories, n_meas)
