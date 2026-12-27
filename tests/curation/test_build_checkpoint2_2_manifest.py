"""Tests for offline Checkpoint 2.2 manifest generation."""

from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

from src.curation.build_checkpoint2_2_manifest import (
    _metadata_for_path,
    build_manifest_rows,
)


class TestCheckpoint2_2Manifest(unittest.TestCase):
    def test_source_metadata_uses_correct_w16_pmid(self) -> None:
        metadata = _metadata_for_path("SRC-W16_20261225/main.pdf")
        self.assertEqual(metadata.source_doi, "10.1016/j.bsheal.2024.09.002")
        self.assertEqual(metadata.source_pmid, "40078732")
        self.assertEqual(metadata.redistribution_allowed, "FALSE")

    def test_file_specific_doi_and_pmid_overrides(self) -> None:
        w15 = _metadata_for_path("SRC-W15_20261225/JX537911.fasta")
        self.assertEqual(w15.source_doi, "10.1128/JVI.00906-12")
        self.assertEqual(w15.source_pmid, "22993147")

        w14 = _metadata_for_path("SRC-W14_20261225/pnas.201405889.pdf")
        self.assertEqual(w14.source_doi, "10.1073/pnas.1405889111")
        self.assertEqual(w14.source_pmid, "25114257")

    def test_epmc_and_correction_overrides(self) -> None:
        correction = _metadata_for_path(
            "SRC-W05_20261225/epmc/"
            "Temmam2022_Correction_PMC9263033_fulltext.xml"
        )
        self.assertEqual(correction.source_doi, "10.1038/s41586-022-05048-7")
        self.assertEqual(correction.source_pmid, "35798954")

        lu = _metadata_for_path(
            "SRC-W14_20261225/epmc/Lu2013_PMC7095341_fulltext.xml"
        )
        self.assertEqual(lu.source_doi, "10.1038/nature12328")
        self.assertEqual(lu.source_pmid, "23831647")

        wang = _metadata_for_path(
            "SRC-W14_20261225/epmc/Wang2014_PMC7104937_fulltext.xml"
        )
        self.assertEqual(wang.source_doi, "10.1016/j.chom.2014.08.009")
        self.assertEqual(wang.source_pmid, "25211075")

        supp = _metadata_for_path(
            "SRC-W14_20261225/supp_111_34_12516__index.html"
        )
        self.assertEqual(supp.source_doi, "10.1016/j.chom.2014.08.009")
        self.assertEqual(supp.source_pmid, "25211075")

    def test_database_accessions_are_parsed_from_filenames(self) -> None:
        db01 = _metadata_for_path(
            "DB-01_20261225/SARS-CoV-2_Wuhan-Hu-1_YP_009724390.1.fasta"
        )
        self.assertIn("id=YP_009724390.1", db01.source_url)

        db02 = _metadata_for_path("DB-02_20261225/hACE2_Q9BYF1.fasta")
        self.assertTrue(db02.source_url.endswith("/Q9BYF1.fasta"))

        anchor = _metadata_for_path(
            "ANCHORS_20261225/ncbi/NeoCoV_Spike_AGY29650.2.fasta"
        )
        self.assertIn("id=AGY29650.2", anchor.source_url)

    def test_manifest_rows_are_hashes_and_validated(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            raw_dir = Path(tmpdir) / "raw"
            source_dir = raw_dir / "SRC-W16_20261225"
            source_dir.mkdir(parents=True)
            (source_dir / "main.pdf").write_bytes(b"%PDF-1.7\n")

            rows = build_manifest_rows(raw_dir)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["source_pmid"], "40078732")
            self.assertEqual(rows[0]["file_size_bytes"], "9")
            self.assertEqual(len(rows[0]["file_sha256"]), 64)

    def test_v1_1_public_fasta_overrides_and_dynamic_retrieval_date(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            raw_dir = Path(tmpdir) / "raw"
            d5 = raw_dir / "SRC-W05_20261226"
            d6 = raw_dir / "SRC-W06_20261226"
            d5.mkdir(parents=True)
            d6.mkdir(parents=True)
            (d5 / "MZ937000.1.fasta").write_text(">MZ937000.1\nATGC\n", encoding="utf-8")
            (d6 / "GWHBAUP01000000.fasta").write_text(">GWHBAUP01000001\nATGC\n", encoding="utf-8")

            rows = build_manifest_rows(raw_dir)
            self.assertEqual(len(rows), 2)
            by_rel = {r["relative_path"]: r for r in rows}
            banal = by_rel["SRC-W05_20261226/MZ937000.1.fasta"]
            self.assertEqual(banal["retrieval_date"], "2026-12-26")
            self.assertEqual(banal["record_version"], "raw-20261226")
            self.assertEqual(banal["redistribution_allowed"], "TRUE")
            self.assertEqual(banal["source_license"], "NCBI Public Domain")

            ratg15 = by_rel["SRC-W06_20261226/GWHBAUP01000000.fasta"]
            self.assertEqual(ratg15["retrieval_date"], "2026-12-26")
            self.assertEqual(ratg15["redistribution_allowed"], "TRUE")
            self.assertIn("GWHBAUP01000000", ratg15["source_url"])


if __name__ == "__main__":
    unittest.main()
