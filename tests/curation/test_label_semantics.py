"""Unit and integration tests for DEC-04/06/07/10 label semantics & reconciliation (Checkpoint 2.5)."""

from __future__ import annotations

import collections
import csv
import json
from pathlib import Path
import tempfile
import unittest

from src.curation.inspect_sources import audit_against_manifest
from src.curation.reconcile_measurements import (
    RECONCILED_LABELS_COLUMNS,
    classify_conflict_cause,
    is_trypsin_treated_condition,
    main as reconcile_main,
    reconcile_all_measurements,
)
from src.curation.schemas import (
    ALLOWED_ASSAY_CATEGORIES,
    ALLOWED_ASSAY_METHODS,
    ALLOWED_CONSTRUCT_TYPES,
    ALLOWED_CONSENSUS_LABELS,
    ALLOWED_REPORTED_CALLS,
    ALLOWED_TARGET_RECEPTORS,
    APPROVED_SOURCES,
    DOI_PATTERN,
    DUPLICATE_MAPPING_COLUMNS,
    EXCLUDED_RECORDS_COLUMNS,
    PROJECT_DATASET_VERSION,
    REQUIRED_HUMAN_SPECIES,
    REVIEW_RECORDS_COLUMNS,
    SEQUENCE_METADATA_COLUMNS,
    TARGET_RECEPTOR_UNIPROT,
    WETLAB_MEASUREMENTS_COLUMNS,
    is_eligible_origin,
    reconcile_receptor_calls,
    validate_columns,
)

PROCESSED_METADATA = Path("data/processed/sequence_metadata.csv")
PROCESSED_DUPLICATES = Path("data/processed/duplicate_mapping.csv")
PROCESSED_WETLAB = Path("data/processed/wetlab_measurements.csv")
PROCESSED_REVIEW = Path("data/processed/review_records.csv")
PROCESSED_EXCLUDED = Path("data/processed/excluded_records.csv")
INTERMEDIATE_RECONCILED = Path(
    f"data/intermediate/reconciled_labels_{PROJECT_DATASET_VERSION}.csv"
)
INTERMEDIATE_SUMMARY = Path(
    f"data/intermediate/checkpoint2_5_reconciliation_summary_{PROJECT_DATASET_VERSION}.json"
)


class TestOriginEligibility(unittest.TestCase):
    """DEC-04: Only natural_wildtype sequences enter the main benchmark."""

    def test_only_natural_wildtype_is_eligible(self) -> None:
        self.assertTrue(is_eligible_origin("natural_wildtype"))
        for excluded in (
            "dms_variant",
            "ancestral_reconstructed",
            "engineered_mutant",
            "chimeric_non_natural",
            "UNKNOWN",
        ):
            self.assertFalse(
                is_eligible_origin(excluded),
                f"{excluded} must be excluded from main natural benchmark",
            )


class TestLabelSemantics(unittest.TestCase):
    """DEC-06 & DEC-07: Strict {1, 0, NA, CONFLICT} semantics without coercion."""

    def test_no_measurements_returns_na_never_zero(self) -> None:
        label, reason, cats, n = reconcile_receptor_calls([], "hACE2")
        self.assertEqual(label, "NA")
        self.assertEqual(reason, "no_direct_human_receptor_measurement")
        self.assertEqual(cats, ())
        self.assertEqual(n, 0)

    def test_non_human_ortholog_never_populates_human_label(self) -> None:
        """Bat ACE2 binding (e.g., Pipistrellus abramus) must NOT set binds_hACE2."""
        measurements = [
            {
                "target_receptor": "hACE2",
                "target_receptor_species": "Pipistrellus abramus",
                "assay_category": "functional_entry",
                "reported_call": "1",
            },
            {
                "target_receptor": "hACE2",
                "target_receptor_species": "Rhinolophus sinicus",
                "assay_category": "biochemical_binding",
                "reported_call": "0",
            },
        ]
        label, _, _, n = reconcile_receptor_calls(measurements, "hACE2")
        self.assertEqual(label, "NA")
        self.assertEqual(n, 0)

    def test_other_receptor_measurements_do_not_bleed_across_targets(self) -> None:
        """Positive hACE2 measurement must leave unmeasured hDPP4 as NA (not 0)."""
        measurements = [
            {
                "target_receptor": "hACE2",
                "target_receptor_species": "Homo sapiens",
                "assay_category": "biochemical_binding",
                "reported_call": "1",
            }
        ]
        ace2_label, _, ace2_cats, ace2_n = reconcile_receptor_calls(
            measurements, "hACE2"
        )
        dpp4_label, _, dpp4_cats, dpp4_n = reconcile_receptor_calls(
            measurements, "hDPP4"
        )
        self.assertEqual(ace2_label, "1")
        self.assertEqual(ace2_cats, ("biochemical_binding",))
        self.assertEqual(ace2_n, 1)
        self.assertEqual(dpp4_label, "NA")
        self.assertEqual(dpp4_cats, ())
        self.assertEqual(dpp4_n, 0)

    def test_consistent_positive_and_negative_across_assays(self) -> None:
        pos_meas = [
            {
                "target_receptor": "hDPP4",
                "target_receptor_species": "Homo sapiens",
                "assay_category": "biochemical_binding",
                "reported_call": "1",
            },
            {
                "target_receptor": "hDPP4",
                "target_receptor_species": "Homo sapiens",
                "assay_category": "functional_entry",
                "reported_call": "1",
            },
        ]
        label, reason, cats, n = reconcile_receptor_calls(pos_meas, "hDPP4")
        self.assertEqual(label, "1")
        self.assertEqual(reason, "consistent_positive")
        self.assertEqual(cats, ("biochemical_binding", "functional_entry"))
        self.assertEqual(n, 2)

        neg_meas = [
            {
                "target_receptor": "hDPP4",
                "target_receptor_species": "Homo sapiens",
                "assay_category": "functional_entry",
                "reported_call": "0",
            }
        ]
        nlabel, nreason, ncats, nn = reconcile_receptor_calls(neg_meas, "hDPP4")
        self.assertEqual(nlabel, "0")
        self.assertEqual(nreason, "consistent_negative")
        self.assertEqual(ncats, ("functional_entry",))
        self.assertEqual(nn, 1)

    def test_assay_disagreement_routes_to_conflict_not_coerced(self) -> None:
        """Biochemical=1 vs Functional=0 must return CONFLICT for REVIEW."""
        measurements = [
            {
                "target_receptor": "hACE2",
                "target_receptor_species": "Homo sapiens",
                "assay_category": "biochemical_binding",
                "reported_call": "1",
            },
            {
                "target_receptor": "hACE2",
                "target_receptor_species": "Homo sapiens",
                "assay_category": "functional_entry",
                "reported_call": "0",
            },
        ]
        label, reason, cats, n = reconcile_receptor_calls(measurements, "hACE2")
        self.assertEqual(label, "CONFLICT")
        self.assertEqual(
            reason, "disagreement_between_positive_and_negative_measurements"
        )
        self.assertEqual(cats, ("biochemical_binding", "functional_entry"))
        self.assertEqual(n, 2)

    def test_weak_or_ambiguous_never_coerced_to_binary(self) -> None:
        for call in ("WEAK", "AMBIGUOUS"):
            measurements = [
                {
                    "target_receptor": "hACE2",
                    "target_receptor_species": "Homo sapiens",
                    "assay_category": "functional_entry",
                    "reported_call": call,
                }
            ]
            label, reason, _, n = reconcile_receptor_calls(measurements, "hACE2")
            self.assertEqual(label, "CONFLICT")
            self.assertEqual(
                reason, "weak_or_ambiguous_measurement_requires_review"
            )
            self.assertEqual(n, 1)

    def test_invalid_target_or_call_raises_value_error(self) -> None:
        with self.assertRaises(ValueError):
            reconcile_receptor_calls([], "hAPN")
        with self.assertRaises(ValueError):
            reconcile_receptor_calls(
                [
                    {
                        "target_receptor": "hACE2",
                        "target_receptor_species": "Homo sapiens",
                        "assay_category": "functional_entry",
                        "reported_call": "POSITIVE",
                    }
                ],
                "hACE2",
            )


class TestReconcileMeasurementsLogic(unittest.TestCase):
    """Unit tests for trypsin parsing, conflict root-cause taxonomy, and guards."""

    def test_trypsin_condition_classifier(self) -> None:
        for pos in (
            "BHK-21 transfected with human receptor; +trypsin (Fig 3b)",
            "HEK293T stably transduced with hACE2; +100 ug/mL trypsin (Fig 2F)",
            "HEK293T expressing human receptor; +100 ug/mL TPCK-trypsin (Fig 1g)",
            "HEK293 transiently expressing hACE2; with trypsin treatment (Fig 2A)",
        ):
            self.assertTrue(is_trypsin_treated_condition(pos), pos)

        for neg in (
            "BHK-21 transfected with human receptor; no trypsin (Fig 3b)",
            "HEK293T expressing human receptor; control without trypsin (Fig 1g)",
            "HEK293T stably transduced with hACE2; untreated (Fig 2F)",
            "S. cerevisiae surface-displayed RBD titration with monomeric hACE2",
            "",
        ):
            self.assertFalse(is_trypsin_treated_condition(neg), neg)

    def test_conflict_root_cause_classification(self) -> None:
        def _m(cat: str, cond: str, call: str) -> dict[str, str]:
            return {
                "target_receptor": "hACE2",
                "target_receptor_species": "Homo sapiens",
                "assay_category": cat,
                "experimental_conditions": cond,
                "reported_call": call,
            }

        # 1. Trypsin-dependent discrepancy (non-trypsin cleanly 0)
        cause, diag = classify_conflict_cause(
            [
                _m("biochemical_binding", "yeast titration", "0"),
                _m("functional_entry", "BHK-21; no trypsin", "0"),
                _m("functional_entry", "BHK-21; +trypsin", "1"),
            ],
            "hACE2",
        )
        self.assertEqual(cause, "trypsin_dependent_discrepancy")
        self.assertEqual(diag, "0")

        # 2. Cross-assay category disagreement (biochemical 0 vs functional 1)
        cause2, diag2 = classify_conflict_cause(
            [
                _m("biochemical_binding", "BLI soluble hACE2", "0"),
                _m("functional_entry", "HEK293T untreated", "1"),
            ],
            "hACE2",
        )
        self.assertEqual(cause2, "cross_assay_category_disagreement")
        self.assertEqual(diag2, "CONFLICT")

        # 3. Weak call without trypsin (no direct 1 vs 0)
        cause3, diag3 = classify_conflict_cause(
            [
                _m("biochemical_binding", "yeast titration", "1"),
                _m("biochemical_binding", "BLI untreated", "WEAK"),
            ],
            "hACE2",
        )
        self.assertEqual(cause3, "weak_or_ambiguous_call_without_trypsin")
        self.assertEqual(diag3, "CONFLICT")

        # 4. Within-category condition disagreement (untreated 1 vs untreated 0)
        cause4, diag4 = classify_conflict_cause(
            [
                _m("functional_entry", "HEK293T untreated (Fig 1d)", "1"),
                _m("functional_entry", "HEK293T control without trypsin (Fig 1g)", "0"),
            ],
            "hACE2",
        )
        self.assertEqual(cause4, "within_category_condition_disagreement")
        self.assertEqual(diag4, "CONFLICT")

        # 5. Consistent label returns empty conflict cause
        cause5, diag5 = classify_conflict_cause(
            [_m("biochemical_binding", "SPR", "1")], "hACE2"
        )
        self.assertEqual(cause5, "")
        self.assertEqual(diag5, "1")

    def test_validation_rejects_non_human_species_and_unknown_record_id(self) -> None:
        seq_row = {col: "" for col in SEQUENCE_METADATA_COLUMNS}
        seq_row.update(
            {
                "record_id": "REC-1",
                "unique_rbd_sequence_id": "RBD_000000000001",
                "source_id": "SRC-W01",
                "virus_name": "TestCoV",
                "accession_id": "MN000001",
                "accession_repository": "GenBank",
                "taxonomy_genus": "Betacoronavirus",
                "subgenus_or_clade": "Sarbecovirus (Clade 1b)",
                "publication_year": "2022",
                "sequence_origin_type": "natural_wildtype",
                "is_sars2_variant": "FALSE",
                "reference_anchor_id": "SARBECO_CLADE1B_SARS2",
                "numbering_convention": "SARS2_YP_009724390.1",
                "rbd_sequence": "A" * 223,
                "rbd_length": "223",
                "record_status": "ACCEPTED",
                "source_doi": "10.1038/s41586-022-04464-z",
            }
        )
        dup_row = {
            "unique_rbd_sequence_id": "RBD_000000000001",
            "rbd_sequence_sha256": "a" * 64,
            "record_id": "REC-1",
            "source_id": "SRC-W01",
            "accession_id": "MN000001",
            "virus_name": "TestCoV",
            "is_representative": "TRUE",
        }
        base_meas = {
            "measurement_id": "MEAS-1",
            "record_id": "REC-1",
            "unique_rbd_sequence_id": "",
            "source_id": "SRC-W01",
            "source_doi": "10.1038/s41586-022-04464-z",
            "target_receptor": "hACE2",
            "target_receptor_species": "Homo sapiens",
            "target_receptor_uniprot": "Q9BYF1",
            "assay_category": "biochemical_binding",
            "assay_method": "yeast_display",
            "construct_type": "soluble_RBD",
            "experimental_conditions": "untreated",
            "quantitative_value": "10.0",
            "unit": "-log10(KD)",
            "reported_call": "1",
            "threshold_as_reported": ">=6",
            "notes": "",
        }

        # Bat ortholog must be rejected at linkage validation
        bad_species = dict(base_meas, target_receptor_species="Pipistrellus abramus")
        with self.assertRaises(ValueError):
            reconcile_all_measurements([seq_row], [dup_row], [bad_species], [])

        # Unknown record_id must be rejected
        bad_rec = dict(base_meas, record_id="MISSING-REC")
        with self.assertRaises(ValueError):
            reconcile_all_measurements([seq_row], [dup_row], [bad_rec], [])

        # ACCEPTED sequence with only NA measurements triggers label_missing_both_receptors review
        na_meas = dict(base_meas, reported_call="NA")
        _, reconciled, reviews, _, summary = reconcile_all_measurements(
            [seq_row], [dup_row], [na_meas], []
        )
        self.assertEqual(reconciled[0]["binds_hACE2"], "NA")
        self.assertEqual(reconciled[0]["binds_hDPP4"], "NA")
        self.assertEqual(summary["accepted_with_both_na"], 1)
        self.assertEqual(reviews[0]["review_category"], "label_missing_both_receptors")

    def test_cli_refuses_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            existing = tmp / "wetlab.csv"
            existing.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                reconcile_main(
                    [
                        "--wetlab-out",
                        str(existing),
                        "--review-out",
                        str(tmp / "review.csv"),
                        "--excluded-out",
                        str(tmp / "excluded.csv"),
                        "--reconciled-out",
                        str(tmp / "reconciled.csv"),
                        "--summary-out",
                        str(tmp / "summary.json"),
                        "--log-file",
                        str(tmp / "run.log"),
                    ]
                )


class TestProcessedReconciliationIntegrity(unittest.TestCase):
    """Audit actual Checkpoint 2.5 outputs against Gate 2 #1, #4, #5 and DEC-06/07/10."""

    @classmethod
    def setUpClass(cls) -> None:
        with PROCESSED_METADATA.open("r", encoding="utf-8", newline="") as f:
            cls.meta_rows = list(csv.DictReader(f))
        with PROCESSED_DUPLICATES.open("r", encoding="utf-8", newline="") as f:
            cls.dup_rows = list(csv.DictReader(f))
        with PROCESSED_WETLAB.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.wetlab_cols = tuple(r.fieldnames or ())
            cls.wetlab_rows = list(r)
        with PROCESSED_REVIEW.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.review_cols = tuple(r.fieldnames or ())
            cls.review_rows = list(r)
        with PROCESSED_EXCLUDED.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.excl_cols = tuple(r.fieldnames or ())
            cls.excl_rows = list(r)
        with INTERMEDIATE_RECONCILED.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.rec_cols = tuple(r.fieldnames or ())
            cls.rec_rows = list(r)
        cls.summary = json.loads(INTERMEDIATE_SUMMARY.read_text(encoding="utf-8"))

    def test_all_checkpoint2_5_schemas_match_locked_columns(self) -> None:
        self.assertEqual(validate_columns(self.wetlab_cols, WETLAB_MEASUREMENTS_COLUMNS), [])
        self.assertEqual(validate_columns(self.review_cols, REVIEW_RECORDS_COLUMNS), [])
        self.assertEqual(validate_columns(self.excl_cols, EXCLUDED_RECORDS_COLUMNS), [])
        self.assertEqual(validate_columns(self.rec_cols, RECONCILED_LABELS_COLUMNS), [])

    def test_wetlab_measurements_provenance_and_linkage(self) -> None:
        self.assertEqual(len(self.wetlab_rows), 449)
        meta_by_rec = {r["record_id"]: r for r in self.meta_rows}
        dup_uids = {d["unique_rbd_sequence_id"] for d in self.dup_rows}

        seen_ids: set[str] = set()
        linked_count = 0
        unlinked_count = 0
        for row in self.wetlab_rows:
            mid = row["measurement_id"]
            self.assertNotIn(mid, seen_ids)
            seen_ids.add(mid)

            rid = row["record_id"]
            self.assertIn(rid, meta_by_rec)
            parent = meta_by_rec[rid]
            self.assertEqual(row["unique_rbd_sequence_id"], parent["unique_rbd_sequence_id"])
            if row["unique_rbd_sequence_id"]:
                self.assertIn(row["unique_rbd_sequence_id"], dup_uids)
                linked_count += 1
            else:
                self.assertEqual(parent["record_status"], "REVIEW")
                self.assertEqual(parent["rbd_sequence"], "")
                unlinked_count += 1

            self.assertIn(row["source_id"], APPROVED_SOURCES)
            self.assertRegex(row["source_doi"], DOI_PATTERN)
            self.assertIn(row["target_receptor"], ALLOWED_TARGET_RECEPTORS)
            self.assertEqual(row["target_receptor_species"], REQUIRED_HUMAN_SPECIES)
            self.assertEqual(
                row["target_receptor_uniprot"],
                TARGET_RECEPTOR_UNIPROT[row["target_receptor"]],
            )
            self.assertIn(row["assay_category"], ALLOWED_ASSAY_CATEGORIES)
            self.assertIn(row["assay_method"], ALLOWED_ASSAY_METHODS)
            self.assertIn(row["construct_type"], ALLOWED_CONSTRUCT_TYPES)
            self.assertIn(row["reported_call"], ALLOWED_REPORTED_CALLS)

        self.assertEqual(linked_count, 449)
        self.assertEqual(unlinked_count, 0)

    def test_independent_recomputation_matches_reconciled_labels_exact(self) -> None:
        """Re-derive every consensus and stratified label directly from wetlab_measurements.csv."""
        meas_by_uid: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
        for m in self.wetlab_rows:
            if m["unique_rbd_sequence_id"]:
                meas_by_uid[m["unique_rbd_sequence_id"]].append(m)

        self.assertEqual(len(self.rec_rows), 104)
        for row in self.rec_rows:
            uid = row["unique_rbd_sequence_id"]
            mlist = meas_by_uid[uid]
            bio = [m for m in mlist if m["assay_category"] == "biochemical_binding"]
            func = [m for m in mlist if m["assay_category"] == "functional_entry"]

            for receptor in ("hACE2", "hDPP4"):
                lbl, rsn, cats, n_valid = reconcile_receptor_calls(mlist, receptor)
                bio_lbl, _, _, bio_n = reconcile_receptor_calls(bio, receptor)
                func_lbl, _, _, func_n = reconcile_receptor_calls(func, receptor)
                cause, nt_diag = classify_conflict_cause(mlist, receptor)

                self.assertIn(lbl, ALLOWED_CONSENSUS_LABELS)
                self.assertEqual(row[f"binds_{receptor}"], lbl)
                self.assertEqual(row[f"binds_{receptor}_reason"], rsn)
                self.assertEqual(row[f"binds_{receptor}_conflict_cause"], cause)
                self.assertEqual(row[f"binds_{receptor}_assay_categories"], ";".join(cats))
                self.assertEqual(int(row[f"binds_{receptor}_n_measurements"]), n_valid)
                self.assertEqual(row[f"binds_{receptor}_biochemical_only"], bio_lbl)
                self.assertEqual(int(row[f"binds_{receptor}_biochemical_n"]), bio_n)
                self.assertEqual(row[f"binds_{receptor}_functional_only"], func_lbl)
                self.assertEqual(int(row[f"binds_{receptor}_functional_n"]), func_n)
                self.assertEqual(row[f"binds_{receptor}_untreated_diagnostic"], nt_diag)

    def test_dec07_known_biological_and_conflict_edge_cases(self) -> None:
        by_uid = {r["unique_rbd_sequence_id"]: r for r in self.rec_rows}

        # HCoV-NL63: hACE2=1, hDPP4 never measured -> NA (never 0)
        nl63 = by_uid["RBD_50266a5e56a6"]
        self.assertEqual(nl63["binds_hACE2"], "1")
        self.assertEqual(nl63["binds_hDPP4"], "NA")

        # BtKY72: hACE2=0, hDPP4 never measured -> NA
        btky72 = by_uid["RBD_c057c0ab9e98"]
        self.assertEqual(btky72["binds_hACE2"], "0")
        self.assertEqual(btky72["binds_hDPP4"], "NA")

        # SARS-CoV-2 Wuhan: hACE2=1, hDPP4=CONFLICT (W02 WEAK without trypsin)
        sars2 = by_uid["RBD_af5ee94d7b88"]
        self.assertEqual(sars2["binds_hACE2"], "1")
        self.assertEqual(sars2["binds_hDPP4"], "CONFLICT")
        self.assertEqual(
            sars2["binds_hDPP4_conflict_cause"], "weak_or_ambiguous_call_without_trypsin"
        )

        # MERS-CoV: after removing misclassified DSP fusion Fig 1g in v1.1 -> clean hACE2=0, hDPP4=1
        mers = by_uid["RBD_ec28e4a85236"]
        self.assertEqual(mers["binds_hDPP4"], "1")
        self.assertEqual(mers["binds_hACE2"], "0")
        self.assertEqual(mers["binds_hACE2_conflict_cause"], "")

        # EjCoV-3: cross-assay disagreement (BLI=0 vs VSV=1)
        ejcov3 = by_uid["RBD_23ff1d38aa8f"]
        self.assertEqual(ejcov3["binds_hACE2"], "CONFLICT")
        self.assertEqual(
            ejcov3["binds_hACE2_conflict_cause"], "cross_assay_category_disagreement"
        )
        self.assertEqual(ejcov3["binds_hACE2_biochemical_only"], "0")
        self.assertEqual(ejcov3["binds_hACE2_functional_only"], "1")

        # NeoCoV: after removing misclassified DSP fusion Fig 1g in v1.1 -> clean hACE2=1, hDPP4=0
        neocov = by_uid["RBD_bc41deabecd9"]
        self.assertEqual(neocov["binds_hACE2"], "1")
        self.assertEqual(neocov["binds_hDPP4"], "0")

        # PDF-2180: still honestly CONFLICT due to Catanzaro 2025 untreated WEAK (8.28-fold)
        pdf2180 = by_uid["RBD_e016fd672e37"]
        self.assertEqual(pdf2180["binds_hACE2"], "CONFLICT")
        self.assertEqual(
            pdf2180["binds_hACE2_conflict_cause"], "weak_or_ambiguous_call_without_trypsin"
        )
        self.assertEqual(pdf2180["binds_hDPP4"], "0")

        # RaTG15 (v1.1 GWHBAUP01000000): Clade 1b negative on hACE2, NA on hDPP4
        ratg15 = next(r for r in self.rec_rows if r["representative_record_id"] == "W06-GUO-RaTG15")
        self.assertEqual(ratg15["sequence_record_status"], "ACCEPTED")
        self.assertEqual(ratg15["binds_hACE2"], "0")
        self.assertEqual(ratg15["binds_hDPP4"], "NA")

        # Rf1: CONFLICT on both receptors -> has_any_strict_binary_label=FALSE
        rf1 = by_uid["RBD_5c2db269903f"]
        self.assertEqual(rf1["binds_hACE2"], "CONFLICT")
        self.assertEqual(rf1["binds_hDPP4"], "CONFLICT")
        self.assertEqual(rf1["has_any_strict_binary_label"], "FALSE")

    def test_review_and_excluded_governance_completeness(self) -> None:
        # Every REVIEW sequence record + every receptor-level CONFLICT must appear in review_records.csv
        seq_review_ids = {
            r["record_id"] for r in self.meta_rows if r["record_status"] == "REVIEW"
        }
        review_seq_rows = [
            r for r in self.review_rows if r["review_category"].startswith("sequence_")
        ]
        self.assertEqual({r["record_id"] for r in review_seq_rows}, seq_review_ids)
        self.assertEqual(len(review_seq_rows), 14)

        expected_conflicts = {
            (r["unique_rbd_sequence_id"], f"label_conflict_{rec}")
            for r in self.rec_rows
            for rec in ("hACE2", "hDPP4")
            if r[f"binds_{rec}"] == "CONFLICT"
        }
        actual_conflicts = {
            (r["unique_rbd_sequence_id"], r["review_category"])
            for r in self.review_rows
            if r["review_category"].startswith("label_conflict_")
        }
        self.assertEqual(actual_conflicts, expected_conflicts)
        self.assertEqual(len(actual_conflicts), 44)
        self.assertEqual(len(self.review_rows), 58)

        # Verify every source_id and source_doi token in review_records.csv is valid
        for r in self.review_rows:
            for sid in r["source_id"].split(";"):
                self.assertIn(sid, APPROVED_SOURCES)
            for doi in r["source_doi"].split(";"):
                self.assertRegex(doi, DOI_PATTERN)

        # Excluded records: 100 Stage 1 + 2 QUARANTINED GISAID (DEC-10) = 102 unique record_ids
        excl_ids = [r["record_id"] for r in self.excl_rows]
        self.assertEqual(len(excl_ids), len(set(excl_ids)))
        self.assertEqual(len(self.excl_rows), 102)
        quarantined_ids = {
            r["record_id"] for r in self.meta_rows if r["record_status"] == "QUARANTINED"
        }
        self.assertEqual(len(quarantined_ids), 2)
        dec10_ids = {
            r["record_id"] for r in self.excl_rows if r["exclusion_rule_id"] == "DEC-10"
        }
        self.assertEqual(dec10_ids, quarantined_ids)
        self.assertTrue(
            any(
                r["source_id"] == "SRC-W16" and r["exclusion_rule_id"] == "DEC-05"
                for r in self.excl_rows
            )
        )

    def test_summary_json_matches_actual_outputs_and_raw_is_immutable(self) -> None:
        self.assertEqual(self.summary["total_wetlab_measurements"], len(self.wetlab_rows))
        self.assertEqual(self.summary["unique_rbds_reconciled_total"], len(self.rec_rows))
        self.assertEqual(self.summary["review_records_total"], len(self.review_rows))
        self.assertEqual(self.summary["excluded_records_total"], len(self.excl_rows))
        self.assertEqual(self.summary["accepted_unique_rbds_total"], 88)
        self.assertEqual(self.summary["accepted_with_both_na"], 0)

        _, audit = audit_against_manifest(
            Path("data/raw"), Path("data/processed/source_manifest.csv")
        )
        self.assertTrue(audit.is_clean)


if __name__ == "__main__":
    unittest.main()
