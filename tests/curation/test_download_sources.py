"""Tests for checkpoint 2.2 source downloading and manifest generation."""

from __future__ import annotations

import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from src.curation.download_sources import (
    REFERENCE_SPECS,
    _extract_meta_refresh,
    download_url,
    priority_source_specs,
    write_manifest,
)
from src.curation.schemas import SOURCE_MANIFEST_COLUMNS


class TestDownloadSources(unittest.TestCase):
    def test_reference_specs_cover_four_anchors_and_two_receptors(self) -> None:
        self.assertEqual(len(REFERENCE_SPECS), 10)
        self.assertEqual(sum(s.source_id == "DB-01" for s in REFERENCE_SPECS), 4)
        self.assertEqual(sum(s.source_id == "DB-02" for s in REFERENCE_SPECS), 2)
        self.assertEqual(sum(s.source_id == "DB-03" for s in REFERENCE_SPECS), 4)

    def test_priority_specs_cover_registered_sources(self) -> None:
        specs = priority_source_specs("2026-12-25")
        self.assertEqual({s.source_id for s in specs}, {f"SRC-W{i:02d}" for i in range(1, 17)})
        self.assertTrue(all(s.relative_path.startswith(s.source_id) for s in specs))
        correction = next(
            s
            for s in specs
            if s.source_doi == "10.1038/s41586-022-05048-7"
        )
        self.assertEqual(correction.source_pmid, "35798954")
        unknown_pmid = next(
            s
            for s in specs
            if s.source_doi == "10.1126/science.1116480"
        )
        self.assertEqual(unknown_pmid.source_pmid, "")

    def test_meta_refresh_parser_resolves_relative_url(self) -> None:
        body = (
            b'<meta http-equiv="REFRESH" '
            b'content="2; url=\'/retrieve/article?Redirect=https%3A%2F%2Fcell.com&amp;key=1\'">'
        )
        self.assertEqual(
            _extract_meta_refresh(body, "https://doi.org/10.1016/j.cell.test"),
            "https://doi.org/retrieve/article?Redirect=https%3A%2F%2Fcell.com&key=1",
        )

    def test_download_url_is_atomic_and_refuses_overwrite_by_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            output = Path(tmpdir) / "source.txt"
            with patch(
                "src.curation.download_sources.urlopen"
            ) as mocked_urlopen:
                mocked_urlopen.return_value.__enter__.return_value.read.side_effect = [
                    b"raw-data",
                    b"",
                ]
                size, sha = download_url("https://example.test/source", output)

            self.assertEqual(size, len(b"raw-data"))
            self.assertEqual(output.read_bytes(), b"raw-data")
            self.assertEqual(len(sha), 64)

            with patch(
                "src.curation.download_sources.urlopen"
            ) as mocked_urlopen:
                download_url("https://example.test/source", output)
                mocked_urlopen.assert_not_called()

    def test_manifest_writer_uses_locked_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "source_manifest.csv"
            write_manifest([], path)
            with path.open("r", encoding="utf-8", newline="") as handle:
                self.assertEqual(
                    tuple(next(csv.reader(handle))), SOURCE_MANIFEST_COLUMNS
                )


if __name__ == "__main__":
    unittest.main()
