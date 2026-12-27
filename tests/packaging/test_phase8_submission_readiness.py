"""Phase 8 end-to-end submission-readiness, bibliographic integrity, and governance audit tests."""

from __future__ import annotations

import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MANUSCRIPT_DIR = ROOT / "manuscript"


class TestPhase8SubmissionReadiness(unittest.TestCase):
    """Verify all Phase 8 deliverables, CrossRef BibTeX repairs, numeric alignment, and policies."""

    def test_01_all_phase8_deliverables_exist_and_nonempty(self) -> None:
        required = [
            MANUSCRIPT_DIR / "manuscript_final_v1.md",
            MANUSCRIPT_DIR / "supplementary_information_v1.md",
            MANUSCRIPT_DIR / "references.bib",
            MANUSCRIPT_DIR / "internal_peer_review_v1.1.md",
            MANUSCRIPT_DIR / "journal_and_preprint_options_v1.1.md",
            MANUSCRIPT_DIR / "cover_letter_v1.md",
            MANUSCRIPT_DIR / "declarations_and_availability_v1.md",
            MANUSCRIPT_DIR / "submission_checklist_v1.1.md",
        ]
        for p in required:
            self.assertTrue(p.is_file(), f"Missing Phase 8 deliverable: {p}")
            self.assertGreater(p.stat().st_size, 1000, f"Deliverable unexpectedly small: {p}")

    def test_02_manuscript_final_structure_word_limits_and_crossrefs(self) -> None:
        ms = (MANUSCRIPT_DIR / "manuscript_final_v1.md").read_text(encoding="utf-8")

        # Abstract must be concise enough for universal Q1/Q2 journal limits (<= 270 words)
        m_abs = re.search(r"## Abstract\n(.*?)\n---", ms, re.S)
        self.assertIsNotNone(m_abs, "Missing Abstract section in manuscript_final_v1.md")
        abs_words = len(m_abs.group(1).split())
        self.assertLessEqual(abs_words, 270, f"Abstract too long ({abs_words} > 270 words)")
        self.assertGreaterEqual(abs_words, 200, f"Abstract unexpectedly short ({abs_words} words)")

        # Discussion expanded to substantive depth (>= 900 words)
        m_disc = re.search(r"## 4\. Discussion\n(.*?)\n## 5\.", ms, re.S)
        self.assertIsNotNone(m_disc, "Missing Discussion section")
        self.assertGreaterEqual(len(m_disc.group(1).split()), 900)

        # Every main Figure (1-7), Table (1-4), and Supplementary Table (S1-S8) explicitly cited
        for i in range(1, 8):
            self.assertRegex(ms, rf"\bFigure {i}\b", f"Missing main-text citation to Figure {i}")
        for i in range(1, 5):
            self.assertRegex(ms, rf"\bTable {i}\b", f"Missing main-text citation to Table {i}")
        for i in range(1, 9):
            self.assertRegex(ms, rf"\bTable S{i}\b", f"Missing main-text citation to Table S{i}")

        # Verify Checkpoint 8.1 forensic numeric corrections are applied
        self.assertIn("+0.8552", ms)
        self.assertNotIn("+0.8554", ms)
        self.assertIn("0.0702–0.1858", ms)
        self.assertNotIn("0.1860", ms)
        for val in ("0.192", "0.248", "0.303", "0.340"):
            self.assertIn(val, ms, f"Harmonized Table 3 ECE value {val} missing from manuscript_final_v1.md")

    def test_03_bibtex_crossref_integrity_and_exact_citation_match(self) -> None:
        ms = (MANUSCRIPT_DIR / "manuscript_final_v1.md").read_text(encoding="utf-8")
        supp = (MANUSCRIPT_DIR / "supplementary_information_v1.md").read_text(encoding="utf-8")
        bib = (MANUSCRIPT_DIR / "references.bib").read_text(encoding="utf-8")

        entries = [e.strip() for e in re.split(r"(?=@\w+\{)", bib) if e.strip().startswith("@")]
        self.assertEqual(len(entries), 49, f"Expected 49 BibTeX entries, got {len(entries)}")

        # Zero truncated 'and others', 100% persistent DOI/URL, balanced braces
        self.assertEqual(len(re.findall(r"\band others\b", bib, re.I)), 0, "Found remaining 'and others' in references.bib")
        for e in entries:
            key = re.match(r"@\w+\{([^,]+),", e).group(1).strip()
            self.assertEqual(e.count("{"), e.count("}"), f"Unbalanced braces in BibTeX entry {key}")
            self.assertTrue(
                re.search(r"\b(doi|url)\s*=", e, re.I),
                f"BibTeX entry {key} lacks both DOI and URL",
            )

        # Verify specific CrossRef forensic repairs
        for expected in (
            "Xia, Hui and Wei, Dacong and Guo, Zhihong and Chung, Lung Wa",
            "Jiang, Qi and Wu, Xi and Dong, Fangyu",
            "Wang, Guangyu and Liu, Xiaohong",
            "Catanzaro, Nicholas J. and Wu, Ziyan",
            "Yang, Yang and Du, Lanying and Liu, Chang and Wang, Lili",
            "10.7551/mitpress/1113.003.0008",
            "https://proceedings.mlr.press/v70/guo17a.html",
            "https://proceedings.neurips.cc/paper/2017/hash/4a8423d5e91fda00bb7e46540e2b0cf1-Abstract.html",
            "Brier, Glenn W.",
        ):
            self.assertIn(expected, bib, f"Verified CrossRef repair missing: {expected}")

        # 1-to-1 citation mapping between manuscript_final + supplement and references.bib
        bib_keys = set(re.findall(r"@\w+\{([^,]+),", bib))
        cited = set()
        for txt in (ms, supp):
            for block in re.findall(r"\[@([^\]]+)\]", txt):
                for tok in re.split(r"[;,]\s*@?", block):
                    tok = tok.strip().lstrip("@")
                    if tok:
                        cited.add(tok)
        self.assertEqual(cited, bib_keys, f"Citation mismatch: missing={cited - bib_keys}, unused={bib_keys - cited}")

    def test_04_submission_package_policies_and_journal_formatting(self) -> None:
        opts = (MANUSCRIPT_DIR / "journal_and_preprint_options_v1.1.md").read_text(encoding="utf-8")
        cl = (MANUSCRIPT_DIR / "cover_letter_v1.md").read_text(encoding="utf-8")
        decl = (MANUSCRIPT_DIR / "declarations_and_availability_v1.md").read_text(encoding="utf-8")

        # Mandatory policy separation & disclaimers from timeline Phase 8
        self.assertIn("bioRxiv", opts)
        self.assertIn("Hybrid", opts)
        self.assertIn("Gold Open Access", opts)
        self.assertIn("not a guarantee", opts.lower())
        self.assertIn("day of submission", opts.lower())

        # Cover letter must contain explicit DEC-02 retrospective biosafety & DEC-10 statements
        self.assertIn("strictly a **retrospective computational methodology audit**", cl)
        self.assertIn("zero GISAID", cl)
        self.assertIn("bioRxiv", cl)

        # Elsevier Highlights <= 85 characters each (5 bullets)
        hl_bullets = []
        for line in decl.splitlines():
            if line.startswith("- ") and "chars)" in line:
                txt = re.sub(r"\s*\*\(\d+ chars\)\*\s*$", "", line[2:]).replace("*", "").replace("`", "")
                hl_bullets.append(txt)
        self.assertEqual(len(hl_bullets), 5, f"Expected 5 Highlights bullets, found {len(hl_bullets)}")
        for b in hl_bullets:
            self.assertLessEqual(len(b), 85, f"Highlight exceeds 85 chars ({len(b)}): {b}")

        # PLOS Author Summary 150-200 words
        m_as = re.search(r"### 7\.2\. Author Summary.*?\n\n(.*?)$", decl, re.S)
        self.assertIsNotNone(m_as)
        as_words = len(m_as.group(1).split())
        self.assertTrue(150 <= as_words <= 200, f"Author Summary word count {as_words} outside 150-200")

    def test_05_governance_no_local_paths_and_manifest_updated(self) -> None:
        docs_to_scan = [
            MANUSCRIPT_DIR / "manuscript_final_v1.md",
            MANUSCRIPT_DIR / "supplementary_information_v1.md",
            MANUSCRIPT_DIR / "internal_peer_review_v1.1.md",
            MANUSCRIPT_DIR / "journal_and_preprint_options_v1.1.md",
            MANUSCRIPT_DIR / "cover_letter_v1.md",
            MANUSCRIPT_DIR / "declarations_and_availability_v1.md",
            MANUSCRIPT_DIR / "submission_checklist_v1.1.md",
        ]
        local_pat = re.compile(r"[A-Za-z]:\\|/Users/|d:/26_27", re.I)
        for p in docs_to_scan:
            txt = p.read_text(encoding="utf-8")
            self.assertIsNone(local_pat.search(txt), f"Local path leaked into {p.name}")

        # Verify release manifest includes Phase 8 files and passes all compliance checks
        mf = json.loads((ROOT / "results/release_package_manifest_v1.1.json").read_text(encoding="utf-8"))
        for k, v in mf["compliance_checks"].items():
            if isinstance(v, bool):
                self.assertTrue(v, f"Manifest compliance check failed: {k}")
        manifest_paths = set(mf["shareable_files"].keys())
        for rel in (
            "manuscript/manuscript_final_v1.md",
            "manuscript/internal_peer_review_v1.1.md",
            "manuscript/journal_and_preprint_options_v1.1.md",
            "manuscript/cover_letter_v1.md",
            "manuscript/declarations_and_availability_v1.md",
            "manuscript/submission_checklist_v1.1.md",
        ):
            self.assertIn(rel, manifest_paths, f"Missing from release manifest: {rel}")

    def test_06_decisions_log_locked_v20(self) -> None:
        dl = (ROOT / "docs/decisions_log.md").read_text(encoding="utf-8")
        self.assertIn("v1.9", dl)
        self.assertIn("v2.0", dl)
        self.assertIn("manuscript_final_v1.md", dl)


if __name__ == "__main__":
    unittest.main()
