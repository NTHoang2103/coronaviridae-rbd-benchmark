"""Checkpoint 7.4 tests: Fig 0, Tables 1-4, BibTeX citation integrity, IMRaD compliance, and release manifest."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import re
import unittest

from src.curation.inspect_sources import audit_against_manifest, compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION
from src.packaging.verify_release_package import check_no_local_paths_in_public_docs

V = PROJECT_DATASET_VERSION
MANUSCRIPT_DIR = Path("manuscript")
MANUSCRIPT_MD = MANUSCRIPT_DIR / "manuscript_v1.md"
SUPP_MD = MANUSCRIPT_DIR / "supplementary_information_v1.md"
BIB_FILE = MANUSCRIPT_DIR / "references.bib"
TABLES_DIR = MANUSCRIPT_DIR / "tables"
FIG_DIR = Path("results/figures")
RELEASE_MANIFEST = Path(f"results/release_package_manifest_{V}.json")
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"


def _parse_bib_keys(bib_text: str) -> dict[str, str]:
    """Return mapping of BibTeX entry_key -> entry_body."""
    entries: dict[str, str] = {}
    matches = list(re.finditer(r"@\w+\s*\{\s*([^,\s]+)\s*,", bib_text))
    for i, m in enumerate(matches):
        key = m.group(1).strip()
        start = m.start()
        end = matches[i + 1].start() if i + 1 < len(matches) else len(bib_text)
        entries[key] = bib_text[start:end]
    return entries


class TestCheckpoint7_2To7_4Deliverables(unittest.TestCase):
    """Comprehensive audit of Fig 0, Tables 1-4, IMRaD manuscript, BibTeX, and release manifest."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.manuscript_text = MANUSCRIPT_MD.read_text(encoding="utf-8")
        cls.supp_text = SUPP_MD.read_text(encoding="utf-8")
        cls.bib_text = BIB_FILE.read_text(encoding="utf-8")
        cls.bib_entries = _parse_bib_keys(cls.bib_text)

    def test_fig0_overview_exists_and_valid(self) -> None:
        png = FIG_DIR / f"fig0_workflow_dataset_and_splits_{V}.png"
        pdf = FIG_DIR / f"fig0_workflow_dataset_and_splits_{V}.pdf"
        self.assertTrue(png.exists() and pdf.exists())
        self.assertGreater(png.stat().st_size, 100_000)
        self.assertGreater(pdf.stat().st_size, 25_000)
        self.assertEqual(png.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")
        self.assertEqual(pdf.read_bytes()[:5], b"%PDF-")

    def test_manuscript_tables_1_to_4_exist_with_exact_row_counts(self) -> None:
        expected = (
            (f"table1_dataset_and_splits_{V}", 14),
            (f"table2_benchmark_family_shift_{V}", 7),
            (f"table3_calibration_and_abstention_{V}", 7),
            (f"table4_ablations_summary_{V}", 12),
        )
        for base, n_rows in expected:
            csv_p = TABLES_DIR / f"{base}.csv"
            md_p = TABLES_DIR / f"{base}.md"
            self.assertTrue(csv_p.exists(), f"Missing {csv_p}")
            self.assertTrue(md_p.exists(), f"Missing {md_p}")
            with csv_p.open("r", encoding="utf-8", newline="") as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows), n_rows, f"Unexpected row count in {csv_p}")

    def test_all_manuscript_citations_resolve_to_verified_bibtex(self) -> None:
        self.assertGreaterEqual(len(self.bib_entries), 45)
        # Verify every BibTeX entry has author, title, year
        for key, body in self.bib_entries.items():
            bl = body.lower()
            self.assertIn("author", bl, f"Missing author in BibTeX entry {key}")
            self.assertIn("title", bl, f"Missing title in BibTeX entry {key}")
            self.assertIn("year", bl, f"Missing year in BibTeX entry {key}")

        # Extract all @Key citation tokens inside [...] blocks in manuscript & supplement
        cite_tokens: set[str] = set()
        for txt in (self.manuscript_text, self.supp_text):
            for bracket in re.findall(r"\[([^\]]*@[^\]]+)\]", txt):
                for key in re.findall(r"@([A-Za-z][A-Za-z0-9_]+)", bracket):
                    cite_tokens.add(key)
        self.assertGreaterEqual(len(cite_tokens), 35, "Expected comprehensive literature citations")
        missing = sorted(cite_tokens - set(self.bib_entries.keys()))
        self.assertEqual(missing, [], f"Unresolved citation key(s) missing from references.bib: {missing}")

    def test_imrad_structure_quantitative_anchors_and_compliance(self) -> None:
        self.assertGreater(len(self.manuscript_text), 15_000)
        for section in (
            "## Abstract",
            "## 1. Introduction",
            "## 2. Materials and Methods",
            "## 3. Results",
            "## 4. Discussion",
            "## 5. Data and Code Availability",
            "## 6. Ethics, Responsible Use, and Biosafety Statement",
            "## 7. Declarations",
            "## 9. References",
        ):
            self.assertIn(section, self.manuscript_text, f"Missing IMRaD section {section!r}")

        # Verify all 7 figures and 4 tables are referenced in manuscript
        for fig_n in range(1, 8):
            self.assertIn(f"Figure {fig_n}", self.manuscript_text)
        for tbl_n in range(1, 5):
            self.assertIn(f"Table {tbl_n}", self.manuscript_text)

        # Verify key locked v1.1 empirical numbers appear verbatim in manuscript
        for anchor_num in (
            "87",
            "449",
            "79",
            "22",
            "41,292",
            "0.9048",
            "0.6315",
            "0.9255",
            "0.9571",
            "0.9283",
            "72.2%",
            "63.6%",
            "0.9929",
            "0.9955",
        ):
            self.assertIn(anchor_num, self.manuscript_text, f"Locked quantitative anchor {anchor_num!r} missing")

        # Strict DEC-02, DEC-10, DEC-12 compliance & zero local paths
        leaks = check_no_local_paths_in_public_docs([MANUSCRIPT_MD, SUPP_MD, BIB_FILE])
        self.assertEqual(leaks, {}, f"Local absolute paths leaked into manuscript files: {leaks}")

        ml = self.manuscript_text.lower()
        self.assertIn("potential exposure proxy", ml)
        self.assertIn("reference-database similarity", ml)
        self.assertIn("retrospective", ml)
        self.assertIn("zero gisaid", ml)
        for bad in (
            "proves pretraining leakage",
            "recommended mutation",
            "gain-of-function",
            "hotspot for enhancing",
        ):
            self.assertNotIn(bad, ml, f"Prohibited phrase {bad!r} detected in manuscript_v1.md")

    def test_release_manifest_includes_all_phase7_artifacts_and_matches_disk(self) -> None:
        man = json.loads(RELEASE_MANIFEST.read_text(encoding="utf-8"))
        files = man["shareable_files"]
        for expected_rel in (
            "README.md",
            "REPRODUCIBILITY.md",
            "LICENSE",
            "DATA_LICENSE.md",
            ".gitignore",
            f"results/figures/fig0_workflow_dataset_and_splits_{V}.png",
            f"results/figures/fig0_workflow_dataset_and_splits_{V}.pdf",
            "manuscript/manuscript_v1.md",
            "manuscript/supplementary_information_v1.md",
            "manuscript/references.bib",
            f"manuscript/tables/table1_dataset_and_splits_{V}.csv",
            f"manuscript/tables/table4_ablations_summary_{V}.csv",
        ):
            self.assertIn(expected_rel, files, f"Missing {expected_rel} in release_package_manifest")
            self.assertEqual(
                compute_sha256(Path(expected_rel)),
                files[expected_rel]["sha256"],
                f"SHA-256 mismatch for {expected_rel}",
            )

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean)


if __name__ == "__main__":
    unittest.main()
