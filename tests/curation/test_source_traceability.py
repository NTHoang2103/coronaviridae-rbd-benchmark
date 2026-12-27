"""Unit tests for source traceability, reference anchors, and raw data hashing."""

from __future__ import annotations

import csv
from pathlib import Path
import tempfile
import unittest

from src.curation.inspect_sources import (
    audit_against_manifest,
    compute_sha256,
    scan_raw_directory,
    write_inventory_csv,
)
from src.curation.schemas import (
    APPROVED_SOURCES,
    DOI_PATTERN,
    REFERENCE_ANCHORS,
    SOURCE_MANIFEST_COLUMNS,
    validate_source_manifest_row,
)


class TestSourceRegistryAndAnchors(unittest.TestCase):
    """Verify DEC-05 source registry and DEC-08 clade-specific RBD anchors."""

    def test_approved_sources_registry_completeness(self) -> None:
        self.assertEqual(len(APPROVED_SOURCES), 16)
        approved_count = sum(
            1 for s in APPROVED_SOURCES.values() if s.gate1_status == "APPROVED"
        )
        candidate_count = sum(
            1
            for s in APPROVED_SOURCES.values()
            if s.gate1_status == "CANDIDATE_VERIFY_AT_G2"
        )
        self.assertEqual(approved_count, 15)
        self.assertEqual(candidate_count, 1)
        self.assertEqual(APPROVED_SOURCES["SRC-W16"].gate1_status, "CANDIDATE_VERIFY_AT_G2")

        for source_id, entry in APPROVED_SOURCES.items():
            self.assertTrue(entry.primary_dois, f"{source_id} must list primary DOIs")
            for doi in entry.primary_dois:
                self.assertRegex(doi, DOI_PATTERN, f"Invalid DOI for {source_id}: {doi}")

    def test_clade_specific_rbd_anchors_are_not_universal(self) -> None:
        """DEC-08: RBD boundaries and folds differ across Coronaviridae clades."""
        self.assertEqual(len(REFERENCE_ANCHORS), 4)
        spans = {
            (a.rbd_start, a.rbd_end) for a in REFERENCE_ANCHORS.values()
        }
        # Every clade anchor has a distinct residue coordinate boundary
        self.assertEqual(len(spans), 4)

        # Alphacoronavirus HCoV-NL63 uses beta-sandwich fold and lacks PF09408
        nl63 = REFERENCE_ANCHORS["ALPHA_NL63"]
        self.assertFalse(nl63.uses_betacov_rbd_pfam)
        self.assertNotEqual(nl63.pfam_id, "PF09408")
        self.assertEqual((nl63.rbd_start, nl63.rbd_end), (481, 616))

        # Betacoronavirus anchors use PF09408
        for key in ("SARBECO_CLADE1B_SARS2", "SARBECO_CLADE1A_SARS1", "MERBECO_MERS"):
            self.assertTrue(REFERENCE_ANCHORS[key].uses_betacov_rbd_pfam)
            self.assertEqual(REFERENCE_ANCHORS[key].pfam_id, "PF09408")


class TestSourceManifestValidation(unittest.TestCase):
    """Verify provenance validation and DEC-10 licensing guards."""

    def _valid_row(self) -> dict[str, str]:
        return {
            "source_id": "SRC-W03",
            "source_doi": "10.1371/journal.ppat.1010828",
            "source_pmid": "36136995",
            "source_url": "https://doi.org/10.1371/journal.ppat.1010828",
            "retrieval_date": "2026-12-25",
            "record_version": "v1.0",
            "relative_path": "SRC-W03_20261225/table_s1.csv",
            "file_size_bytes": "1024",
            "file_sha256": "a" * 64,
            "source_license": "CC BY 4.0",
            "redistribution_allowed": "TRUE",
            "notes": "",
        }

    def test_valid_manifest_row_passes(self) -> None:
        errors, warnings = validate_source_manifest_row(self._valid_row())
        self.assertEqual(errors, [])
        self.assertEqual(warnings, [])

    def test_missing_doi_rejected_for_literature_source(self) -> None:
        row = self._valid_row()
        row["source_doi"] = "UNKNOWN"
        errors, _ = validate_source_manifest_row(row)
        self.assertTrue(any("source_doi" in e for e in errors))

    def test_invalid_sha256_rejected(self) -> None:
        row = self._valid_row()
        row["file_sha256"] = "not-a-sha256"
        errors, _ = validate_source_manifest_row(row)
        self.assertTrue(any("file_sha256" in e for e in errors))

    def test_cc_by_nc_nd_blocks_raw_redistribution_and_warns(self) -> None:
        row = self._valid_row()
        row["source_id"] = "SRC-W11"
        row["source_doi"] = "10.1038/s41467-025-60286-3"
        row["source_license"] = "CC BY-NC-ND 4.0"
        row["redistribution_allowed"] = "TRUE"
        errors, warnings = validate_source_manifest_row(row)
        self.assertTrue(any("DEC-10" in e for e in errors))
        self.assertTrue(warnings)

        row["redistribution_allowed"] = "FALSE"
        errors2, warnings2 = validate_source_manifest_row(row)
        self.assertEqual(errors2, [])
        self.assertTrue(warnings2)

    def test_gisaid_redistribution_blocked(self) -> None:
        row = self._valid_row()
        row["source_id"] = "DB-06"
        row["source_doi"] = "N/A"
        row["source_license"] = "GISAID Data Access Agreement"
        row["redistribution_allowed"] = "TRUE"
        errors, _ = validate_source_manifest_row(row)
        self.assertTrue(any("GISAID" in e for e in errors))


class TestRawDirectoryInspector(unittest.TestCase):
    """Verify read-only hashing, DEC-11 naming checks, and drift detection."""

    def test_scan_and_manifest_audit_detects_tampering(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            raw_dir = Path(tmpdir) / "raw"
            src_dir = raw_dir / "SRC-W03_20261225"
            src_dir.mkdir(parents=True)
            (raw_dir / ".gitkeep").write_text("", encoding="utf-8")

            sample_file = src_dir / "table_s1.csv"
            sample_file.write_text("virus,call\nKhosta-1,0\n", encoding="utf-8")
            sha = compute_sha256(sample_file)

            entries = scan_raw_directory(raw_dir)
            self.assertEqual(len(entries), 1)
            self.assertTrue(entries[0].naming_valid)
            self.assertEqual(entries[0].parsed_source_id, "SRC-W03")
            self.assertEqual(entries[0].parsed_retrieval_yyyymmdd, "20261225")
            self.assertEqual(entries[0].file_sha256, sha)

            manifest_path = Path(tmpdir) / "source_manifest.csv"
            with manifest_path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=SOURCE_MANIFEST_COLUMNS)
                writer.writeheader()
                writer.writerow(
                    {
                        "source_id": "SRC-W03",
                        "source_doi": "10.1371/journal.ppat.1010828",
                        "source_pmid": "36136995",
                        "source_url": "https://doi.org/10.1371/journal.ppat.1010828",
                        "retrieval_date": "2026-12-25",
                        "record_version": "v1.0",
                        "relative_path": "SRC-W03_20261225/table_s1.csv",
                        "file_size_bytes": str(sample_file.stat().st_size),
                        "file_sha256": sha,
                        "source_license": "CC BY 4.0",
                        "redistribution_allowed": "TRUE",
                        "notes": "",
                    }
                )

            _, clean_audit = audit_against_manifest(raw_dir, manifest_path)
            self.assertTrue(clean_audit.is_clean)

            # Simulate unexpected modification of raw file -> must fail SHA check
            sample_file.write_text("virus,call\nKhosta-1,1\n", encoding="utf-8")
            _, tampered_audit = audit_against_manifest(raw_dir, manifest_path)
            self.assertFalse(tampered_audit.is_clean)
            self.assertEqual(len(tampered_audit.sha256_mismatches), 1)

    def test_refuses_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            out = Path(tmpdir) / "inventory.csv"
            out.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                write_inventory_csv([], out, allow_overwrite=False)

    def test_source_manifest_is_not_treated_as_raw_source_file(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            raw_dir = Path(tmpdir) / "raw"
            raw_dir.mkdir()
            (raw_dir / "source_manifest.csv").write_text(
                "source_id\n", encoding="utf-8"
            )
            self.assertEqual(scan_raw_directory(raw_dir), [])


if __name__ == "__main__":
    unittest.main()
