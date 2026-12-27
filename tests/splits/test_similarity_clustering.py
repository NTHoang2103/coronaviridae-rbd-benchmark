"""Unit and integration tests for Checkpoint 3.1 BLOSUM62 similarity & clustering."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import tempfile
import unittest

import yaml

from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns
from src.splits.sequence_similarity import (
    PAIRWISE_IDENTITY_COLUMNS,
    SIMILARITY_CLUSTERS_COLUMNS,
    SIMILARITY_THRESHOLDS,
    build_global_blosum62_aligner,
    compute_connected_component_clusters,
    compute_pairwise_alignment_metrics,
    main as similarity_main,
)

V = PROJECT_DATASET_VERSION
BENCHMARK_CSV = Path(f"data/processed/coronaviridae_rbd_benchmark_{V}.csv")
PAIRWISE_CSV = Path(f"data/splits/pairwise_identity_{V}.csv")
CLUSTERS_CSV = Path(f"data/splits/similarity_clusters_{V}.csv")
SUMMARY_JSON = Path(f"data/splits/similarity_summary_{V}.json")
SPLIT_CONFIG_YAML = Path(f"data/splits/split_config_{V}.yaml")


class TestSimilarityClusteringLogic(unittest.TestCase):
    """Unit tests for global BLOSUM62 alignment metrics and single-linkage clustering."""

    def test_pairwise_metrics_identity_symmetry_and_length_penalty(self) -> None:
        aligner = build_global_blosum62_aligner()
        seq = "ACDEFGHIKLMNPQRSTVWY"
        same = compute_pairwise_alignment_metrics(seq, seq, aligner)
        self.assertEqual(same.exact_matches, len(seq))
        self.assertAlmostEqual(same.identity_max_len, 1.0)
        self.assertAlmostEqual(same.coverage_max_len, 1.0)

        mut = "ACDEFGHIKLMNPQRSTVWA"  # 19/20 match
        m1 = compute_pairwise_alignment_metrics(seq, mut, aligner)
        m2 = compute_pairwise_alignment_metrics(mut, seq, aligner)
        self.assertEqual(m1.exact_matches, 19)
        self.assertAlmostEqual(m1.identity_max_len, 0.95)
        self.assertAlmostEqual(m1.identity_max_len, m2.identity_max_len)

        shorter = seq[:15]  # 5-aa deletion -> identity_max_len = 15/20 = 0.75
        m_del = compute_pairwise_alignment_metrics(seq, shorter, aligner)
        self.assertAlmostEqual(m_del.identity_max_len, 0.75)
        self.assertAlmostEqual(m_del.identity_min_len, 1.0)
        self.assertAlmostEqual(m_del.coverage_max_len, 0.75)

        with self.assertRaises(ValueError):
            compute_pairwise_alignment_metrics("", seq, aligner)

    def test_single_linkage_transitivity_permutation_invariance_and_monotonicity(self) -> None:
        uids = ["U1", "U2", "U3", "U4"]
        # U1-U2=0.85, U2-U3=0.82, U1-U3=0.70 (transitive chain at 0.80); U4 isolated (<=0.50)
        lookup = {
            ("U1", "U2"): 0.85,
            ("U1", "U3"): 0.70,
            ("U1", "U4"): 0.40,
            ("U2", "U3"): 0.82,
            ("U2", "U4"): 0.45,
            ("U3", "U4"): 0.50,
        }
        c80_fwd = compute_connected_component_clusters(uids, lookup, 0.80)
        c80_rev = compute_connected_component_clusters(list(reversed(uids)), lookup, 0.80)
        self.assertEqual(c80_fwd, c80_rev)
        self.assertEqual(c80_fwd["U1"], c80_fwd["U2"])
        self.assertEqual(c80_fwd["U2"], c80_fwd["U3"])
        self.assertNotEqual(c80_fwd["U1"], c80_fwd["U4"])

        # At 0.90, all 4 separate; monotonicity n_clusters(0.50) <= n_clusters(0.80) <= n_clusters(0.90)
        c50 = compute_connected_component_clusters(uids, lookup, 0.50)
        c90 = compute_connected_component_clusters(uids, lookup, 0.90)
        self.assertLessEqual(len(set(c50.values())), len(set(c80_fwd.values())))
        self.assertLessEqual(len(set(c80_fwd.values())), len(set(c90.values())))
        self.assertEqual(len(set(c90.values())), 4)

    def test_cli_refuses_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            existing = tmp / "pairwise.csv"
            existing.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                similarity_main(
                    [
                        "--pairwise-out",
                        str(existing),
                        "--clusters-out",
                        str(tmp / "clusters.csv"),
                        "--summary-out",
                        str(tmp / "summary.json"),
                        "--log-file",
                        str(tmp / "run.log"),
                    ]
                )


class TestCheckpoint3_1ProcessedOutputs(unittest.TestCase):
    """Exhaustive mathematical audit of actual Checkpoint 3.1 split artifacts."""

    @classmethod
    def setUpClass(cls) -> None:
        with BENCHMARK_CSV.open("r", encoding="utf-8", newline="") as f:
            cls.bench_rows = list(csv.DictReader(f))
        with PAIRWISE_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.pw_cols = tuple(r.fieldnames or ())
            cls.pw_rows = list(r)
        with CLUSTERS_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.cl_cols = tuple(r.fieldnames or ())
            cls.cl_rows = list(r)
        cls.summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))
        cls.config = yaml.safe_load(SPLIT_CONFIG_YAML.read_text(encoding="utf-8"))

    def test_schemas_and_exact_counts(self) -> None:
        self.assertEqual(validate_columns(self.pw_cols, PAIRWISE_IDENTITY_COLUMNS), [])
        self.assertEqual(validate_columns(self.cl_cols, SIMILARITY_CLUSTERS_COLUMNS), [])
        n = len(self.bench_rows)
        self.assertEqual(n, 87)
        self.assertEqual(len(self.cl_rows), n)
        self.assertEqual(len(self.pw_rows), n * (n - 1) // 2)
        self.assertEqual(
            {r["unique_rbd_sequence_id"] for r in self.cl_rows},
            {r["unique_rbd_sequence_id"] for r in self.bench_rows},
        )

    def test_zero_inter_cluster_identity_violations_across_all_thresholds(self) -> None:
        """Exhaustively audit all 3,741 pairs x 7 thresholds: no cross-cluster pair >= T."""
        cl_by_uid = {r["unique_rbd_sequence_id"]: r for r in self.cl_rows}
        pair_ids: dict[tuple[str, str], float] = {}
        for row in self.pw_rows:
            ua, ub = row["uid_a"], row["uid_b"]
            self.assertLess(ua, ub)
            pid = float(row["identity_max_len"])
            cov = float(row["coverage_max_len"])
            self.assertGreaterEqual(pid, 0.0)
            self.assertLessEqual(pid, 1.0)
            self.assertGreaterEqual(cov, 0.0)
            self.assertLessEqual(cov, 1.0)
            self.assertLessEqual(pid, cov + 1e-6)
            pair_ids[(ua, ub)] = pid

        prev_n_clusters = 0
        for thr in SIMILARITY_THRESHOLDS:
            pct = int(round(thr * 100))
            col = f"cluster_{pct:02d}"
            n_clusters = len({r[col] for r in self.cl_rows})
            self.assertGreaterEqual(n_clusters, prev_n_clusters)
            prev_n_clusters = n_clusters

            max_inter = 0.0
            for (ua, ub), pid in pair_ids.items():
                if cl_by_uid[ua][col] != cl_by_uid[ub][col]:
                    self.assertLess(
                        pid,
                        thr,
                        f"Leakage violation at {pct}%: {ua}-{ub} pid={pid:.6f} across clusters",
                    )
                    if pid > max_inter:
                        max_inter = pid
            self.assertAlmostEqual(
                max_inter,
                self.summary["thresholds"][f"{pct:02d}%"]["max_inter_cluster_identity"],
                places=5,
            )

    def test_split_config_yaml_and_summary_sha256_match_disk(self) -> None:
        self.assertEqual(self.config["config_version"], V)
        ds = self.config["dataset"]
        self.assertEqual(
            compute_sha256(Path(ds["benchmark_csv"])), ds["benchmark_csv_sha256"]
        )
        self.assertEqual(
            compute_sha256(Path(ds["benchmark_fasta"])), ds["benchmark_fasta_sha256"]
        )
        self.assertEqual(
            compute_sha256(Path(ds["duplicate_mapping_csv"])),
            ds["duplicate_mapping_sha256"],
        )

        # Verify DEC-12 neutral terminology in split_config
        exp_cfg = self.config["exposure_proxy_audit"]
        self.assertEqual(exp_cfg["terminology_rule"], "DEC-12")
        self.assertIn("reference-database similarity", exp_cfg["allowed_labels"])
        self.assertIn("potential exposure proxy", exp_cfg["allowed_labels"])

        # Verify Checkpoint 3.1 output SHA-256 digests
        for rel_path, expected_sha in self.summary["output_artifact_sha256"].items():
            self.assertEqual(compute_sha256(Path(rel_path)), expected_sha)


if __name__ == "__main__":
    unittest.main()
