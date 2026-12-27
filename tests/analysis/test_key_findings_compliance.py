"""Compliance, link-integrity, SHA-256, and traceability tests for docs/key_findings.md (Checkpoint 5.3)."""

from __future__ import annotations

import json
from pathlib import Path
import re
import unittest

from src.curation.inspect_sources import audit_against_manifest, compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION

V = PROJECT_DATASET_VERSION
DOCS_DIR = Path("docs")
KEY_FINDINGS_MD = DOCS_DIR / "key_findings.md"
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"
ANALYSIS_SUMMARY_JSON = Path(f"results/analysis/analysis_summary_{V}.json")
FIG_MANIFEST_JSON = Path(f"results/figures/figures_manifest_{V}.json")
SPLIT_AUDIT_JSON = Path(f"data/splits/split_audit_summary_{V}.json")


class TestKeyFindingsCompliance(unittest.TestCase):
    """Automated traceability, DEC-02/DEC-07/DEC-12 compliance, and hash audit for Checkpoint 5.3."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.text = KEY_FINDINGS_MD.read_text(encoding="utf-8")
        cls.text_lower = cls.text.lower()
        cls.analysis_summary = json.loads(ANALYSIS_SUMMARY_JSON.read_text(encoding="utf-8"))
        cls.fig_manifest = json.loads(FIG_MANIFEST_JSON.read_text(encoding="utf-8"))
        cls.split_audit = json.loads(SPLIT_AUDIT_JSON.read_text(encoding="utf-8"))

    def test_key_findings_exists_versioned_and_covers_all_required_sections(self) -> None:
        self.assertTrue(KEY_FINDINGS_MD.exists())
        self.assertGreater(len(self.text), 5_000)
        self.assertIn(f"`{V}`", self.text)
        for token in (
            "DEC-02",
            "DEC-07",
            "DEC-12",
            "KF-1",
            "KF-2",
            "KF-3",
            "KF-4",
            "KF-5",
            "KF-6",
            "Giai đoạn 6",
        ):
            self.assertIn(token, self.text, f"Missing required marker {token!r} in docs/key_findings.md")

    def test_all_markdown_links_resolve_and_phase5_sha256_prefixes_match_disk(self) -> None:
        links = re.findall(r"\[[^\]]+\]\(([^)]+)\)", self.text)
        self.assertGreaterEqual(len(links), 20, "Expected comprehensive traceability links")
        resolved_rel_paths: set[str] = set()
        for raw_target in links:
            if raw_target.startswith(("http://", "https://", "mailto:", "#")):
                continue
            target_no_anchor = raw_target.split("#", 1)[0]
            resolved = (DOCS_DIR / target_no_anchor).resolve()
            self.assertTrue(
                resolved.exists(),
                f"Broken Markdown link in docs/key_findings.md: {raw_target!r} -> {resolved}",
            )
            rel_posix = resolved.relative_to(Path.cwd().resolve()).as_posix()
            resolved_rel_paths.add(rel_posix)

        # Ensure every canonical Phase 5 deliverable is explicitly linked
        required_artifacts = [
            f"results/analysis/protocol_shift_tests_{V}.csv",
            f"results/analysis/exposure_similarity_correlations_{V}.csv",
            f"results/analysis/error_stratification_{V}.csv",
            f"results/analysis/hard_cases_retrospective_{V}.csv",
            f"results/analysis/analysis_summary_{V}.json",
            f"results/analysis/embedding_projections_{V}.csv",
            f"results/figures/fig1_protocol_shift_heatmap_{V}.png",
            f"results/figures/fig1_protocol_shift_heatmap_{V}.pdf",
            f"results/figures/fig2_homology_and_exposure_reliability_{V}.png",
            f"results/figures/fig2_homology_and_exposure_reliability_{V}.pdf",
            f"results/figures/fig3_embedding_tsne_pca_descriptive_{V}.png",
            f"results/figures/fig3_embedding_tsne_pca_descriptive_{V}.pdf",
            f"results/figures/fig4_error_stratification_and_calibration_{V}.png",
            f"results/figures/fig4_error_stratification_and_calibration_{V}.pdf",
            f"results/figures/figures_manifest_{V}.json",
        ]
        for rel in required_artifacts:
            self.assertIn(rel, resolved_rel_paths, f"Canonical Phase 5 artifact not linked: {rel}")

        # Verify every SHA-256 16-char prefix cited in the Phase 5 traceability table matches disk
        expected_hashes = {
            "src/analysis/error_and_reliability.py": compute_sha256(Path("src/analysis/error_and_reliability.py"))[:16],
            "src/analysis/generate_figures.py": compute_sha256(Path("src/analysis/generate_figures.py"))[:16],
        }
        for rel in required_artifacts:
            expected_hashes[rel] = compute_sha256(Path(rel))[:16]

        for rel, prefix in expected_hashes.items():
            self.assertIn(
                f"`{prefix}`",
                self.text,
                f"SHA-256 prefix {prefix} for {rel} missing or mismatched in docs/key_findings.md",
            )

    def test_scientific_and_biosafety_compliance_dec02_dec12(self) -> None:
        # Mandatory neutral DEC-12 terminology & non-causal observational framing
        self.assertIn("reference-database similarity", self.text_lower)
        self.assertIn("potential exposure proxy", self.text_lower)
        self.assertIn("observational correlation, non-causal", self.text_lower)
        self.assertIn("tương quan quan sát", self.text_lower)

        # Mandatory descriptive-embedding disclaimer (Timeline Phase 5)
        self.assertIn("trực quan hóa mô tả", self.text_lower)
        self.assertIn("không phải bằng chứng trực tiếp về cơ chế sinh học", self.text_lower)

        # Mandatory DEC-02 retrospective & biosafety boundary
        self.assertIn("tin sinh học hồi cứu", self.text_lower)
        self.assertIn("không** đề xuất biến đổi hay đột biến trình tự", self.text_lower)

        # Zero prohibited affirmative claims
        prohibited_phrases = (
            "confirmed pretraining leakage",
            "proves pretraining leakage",
            "causal proof of pretraining",
            "chứng minh rò rỉ tiền huấn luyện",
            "recommended mutation",
            "candidate mutation",
            "hotspot engineering",
            "gain-of-function",
        )
        for bad in prohibited_phrases:
            self.assertNotIn(bad, self.text_lower, f"Prohibited phrase found in key_findings.md: {bad!r}")

        # Zero point-mutation notations (e.g., N501Y, T510F) in retrospective Phase 5 findings
        mutation_hits = re.findall(r"\b[ACDEFGHIKLMNPQRSTVWY]\d{3,4}[ACDEFGHIKLMNPQRSTVWY]\b", self.text)
        self.assertEqual(
            mutation_hits,
            [],
            f"Unexpected point-mutation notation(s) in docs/key_findings.md: {mutation_hits}",
        )

    def test_key_quantitative_claims_consistent_with_manifests(self) -> None:
        counts = self.analysis_summary["row_counts"]
        self.assertEqual(counts["protocol_shift_tests"], 192)
        self.assertEqual(counts["exposure_similarity_correlations"], 333)
        self.assertEqual(counts["error_stratification"], 1278)
        self.assertEqual(counts["hard_cases_retrospective"], 484)
        self.assertEqual(len(self.analysis_summary["significant_all22_pr_auc_shifts_fdr_lt_005"]), 11)
        self.assertEqual(self.fig_manifest["embedding_projections_csv"]["rows"], 261)
        self.assertEqual(
            self.split_audit["checkpoint3_3_reference_db_exposure_proxy"]["all_87_rbds"][
                "n_wetlab_post_2020_but_seq_pre_esm2"
            ],
            37,
        )

        # Verify key numbers appear verbatim in Vietnamese locale formatting in docs/key_findings.md
        for expected_snippet in (
            "`192`",
            "`333`",
            "`1.278`",
            "`484`",
            "`261`",
            "`11/12`",
            "`37/87`",
            "`37,92%`",
            "`40,62%`",
            "`52,96%`",
        ):
            self.assertIn(
                expected_snippet,
                self.text,
                f"Expected verified figure {expected_snippet} missing from docs/key_findings.md",
            )

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean, f"Raw data immutability violated: {audit}")


if __name__ == "__main__":
    unittest.main()
