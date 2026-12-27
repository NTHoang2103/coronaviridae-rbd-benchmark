"""Unit and integration tests for Checkpoint 5.2 projections and 4 publication figures."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from src.analysis.generate_figures import (
    PROJECTION_COLUMNS,
    compute_deterministic_projections,
    main as figures_main,
)
from src.curation.inspect_sources import audit_against_manifest, compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns

V = PROJECT_DATASET_VERSION
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"
CONFIG_PATH = Path(f"src/benchmark/config_{V}.yaml")
PROJ_CSV = Path(f"results/analysis/embedding_projections_{V}.csv")
FIG_DIR = Path("results/figures")
FIG_MANIFEST_JSON = FIG_DIR / f"figures_manifest_{V}.json"


class TestProjectionDeterminismAndGuards(unittest.TestCase):
    """Offline unit tests for deterministic PCA/t-SNE projection and CLI overwrite guard."""

    def test_compute_deterministic_projections_reproducible_and_finite(self) -> None:
        rng = np.random.default_rng(123)
        bench = {
            f"U{i:02d}": {
                "virus_name": f"Virus_{i}",
                "reference_anchor_id": "SARBECO_CLADE1A_SARS1" if i % 2 == 0 else "MERBECO_MERS",
                "binds_hACE2": "1" if i % 3 == 0 else "0",
                "binds_hDPP4": "0",
            }
            for i in range(12)
        }
        embs = {"toy_plm": {uid: rng.normal(0.0, 1.0, size=16) for uid in bench}}

        rows1, var1 = compute_deterministic_projections(
            embs, bench, dataset_version=V, seed=42, perplexity=3.0
        )
        rows2, var2 = compute_deterministic_projections(
            embs, bench, dataset_version=V, seed=42, perplexity=3.0
        )
        self.assertEqual(rows1, rows2)
        self.assertEqual(var1, var2)
        self.assertEqual(len(rows1), 12)
        self.assertGreater(var1["toy_plm"]["pc1_pc2_cumulative"], 0.0)
        self.assertLessEqual(var1["toy_plm"]["pc1_pc2_cumulative"], 1.0 + 1e-6)

    def test_figures_cli_refuses_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            existing = tmp / f"figures_manifest_{V}.json"
            existing.write_text("{}", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                figures_main(
                    [
                        "--config",
                        str(CONFIG_PATH),
                        "--results-dir",
                        "results",
                        "--analysis-dir",
                        str(tmp / "analysis"),
                        "--figures-dir",
                        str(tmp),
                        "--embeddings-dir",
                        "data/embeddings",
                        "--log-file",
                        str(tmp / "fig.log"),
                    ]
                )


class TestCheckpoint5_2FigureDeliverables(unittest.TestCase):
    """Exhaustive integrity, format, SHA-256, and disclaimer audit of Checkpoint 5.2."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.manifest = json.loads(FIG_MANIFEST_JSON.read_text(encoding="utf-8"))
        with PROJ_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.proj_cols = tuple(r.fieldnames or ())
            cls.proj_rows = list(r)

    def test_projection_csv_schema_counts_and_sha256(self) -> None:
        self.assertEqual(validate_columns(self.proj_cols, PROJECTION_COLUMNS), [])
        # 87 unique RBDs x 3 flagship pLM backbones = 261 rows
        self.assertEqual(len(self.proj_rows), 261)
        self.assertEqual(
            {r["backbone_id"] for r in self.proj_rows},
            {"esm1b_650m", "prott5_xl_u50", "esm2_650m"},
        )
        for row in self.proj_rows:
            for col in ("pc1", "pc2", "tsne1", "tsne2"):
                val = float(row[col])
                self.assertTrue(np.isfinite(val), f"Non-finite {col} in {row}")
        self.assertEqual(
            compute_sha256(PROJ_CSV),
            self.manifest["embedding_projections_csv"]["sha256"],
        )

    def test_all_four_png_and_pdf_figures_valid_and_sha256_matched(self) -> None:
        expected_figs = {
            "fig1_protocol_shift_heatmap",
            "fig2_homology_and_exposure_reliability",
            "fig3_embedding_tsne_pca_descriptive",
            "fig4_error_stratification_and_calibration",
        }
        self.assertEqual(set(self.manifest["figures"].keys()), expected_figs)
        for name, info in self.manifest["figures"].items():
            png_p = Path(info["png_path"])
            pdf_p = Path(info["pdf_path"])
            self.assertTrue(png_p.name.endswith(f"_{V}.png"), f"Bad PNG version name: {png_p}")
            self.assertTrue(pdf_p.name.endswith(f"_{V}.pdf"), f"Bad PDF version name: {pdf_p}")
            self.assertTrue(png_p.exists(), f"Missing {png_p}")
            self.assertTrue(pdf_p.exists(), f"Missing {pdf_p}")
            self.assertGreater(png_p.stat().st_size, 50_000, f"PNG too small: {png_p}")
            self.assertGreater(pdf_p.stat().st_size, 30_000, f"PDF too small: {pdf_p}")
            self.assertEqual(png_p.read_bytes()[:8], b"\x89PNG\r\n\x1a\n", f"Invalid PNG magic: {name}")
            self.assertEqual(pdf_p.read_bytes()[:5], b"%PDF-", f"Invalid PDF magic: {name}")
            self.assertEqual(compute_sha256(png_p), info["png_sha256"])
            self.assertEqual(compute_sha256(pdf_p), info["pdf_sha256"])

        # Verify mandatory DEC-02, DEC-12, and descriptive-embedding disclaimers
        disc = self.manifest["compliance_disclaimers"]
        self.assertIn("not causal proof", disc["fig2_dec12"].lower())
        self.assertIn("not direct evidence of biological mechanism", disc["fig3_descriptive_embedding"].lower())
        self.assertIn("no residue-hotspot", disc["fig4_dec02"].lower())

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean, f"Raw data immutability violated: {audit}")


if __name__ == "__main__":
    unittest.main()
