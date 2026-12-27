"""Unit and integration tests for Checkpoint 4.3 frozen pLM embeddings & probes."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from src.benchmark.evaluator import (
    OOF_SUMMARY_COLUMNS,
    PREDICTION_COLUMNS,
    RAW_FOLD_METRIC_COLUMNS,
    evaluate_model_across_folds,
    load_benchmark_config,
    load_locked_benchmark_and_folds,
    make_tabular_pipeline,
)
from src.benchmark.extract_plm_embeddings import (
    format_sequence_for_backbone,
    load_verified_embeddings_npz,
    main as extract_main,
    mean_pool_residue_tokens,
    save_embedding_npz,
    sequence_sha256,
)
from src.benchmark.run_plm_benchmark import main as plm_bench_main
from src.curation.inspect_sources import audit_against_manifest, compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns

V = PROJECT_DATASET_VERSION
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"
CONFIG_PATH = Path(f"src/benchmark/config_{V}.yaml")
EMB_DIR = Path("data/embeddings")
EMB_MANIFEST_JSON = EMB_DIR / f"embeddings_manifest_{V}.json"
PREDS_CSV = Path(f"results/benchmark_predictions_plms_{V}.csv")
RAW_METRICS_CSV = Path(f"results/benchmark_raw_metrics_plms_{V}.csv")
OOF_SUMMARY_CSV = Path(f"results/benchmark_oof_summary_plms_{V}.csv")
RUN_MANIFEST_JSON = Path(f"results/plms_run_manifest_{V}.json")


class TestPLMExtractionAndGuardsOffline(unittest.TestCase):
    """Offline unit tests for tokenizer formatting, residue pooling, NPZ verification, and CLI guards."""

    def test_format_sequence_for_esm_vs_prott5(self) -> None:
        self.assertEqual(
            format_sequence_for_backbone("acdef", "facebook/esm2_t6_8M_UR50D"),
            "ACDEF",
        )
        self.assertEqual(
            format_sequence_for_backbone("acubz", "Rostlab/prot_t5_xl_half_uniref50-enc"),
            "A C X X X",
        )
        with self.assertRaises(ValueError):
            format_sequence_for_backbone("", "facebook/esm2_t6_8M_UR50D")

    def test_mean_pool_strictly_excludes_special_tokens(self) -> None:
        # ESM: <cls> (1000) + 3 residues (1, 2, 3) + <eos> (9000) -> mean must be 2.0
        esm_hidden = np.array([[[1000.0, 1000.0], [1.0, 4.0], [2.0, 5.0], [3.0, 6.0], [9000.0, 9000.0]]])
        pooled_esm = mean_pool_residue_tokens(esm_hidden, seq_len=3, prot_t5=False)
        np.testing.assert_allclose(pooled_esm, np.array([2.0, 5.0], dtype=np.float32))

        # ProtT5: 3 residues (1, 2, 3) + </s> (9000) -> mean must be 2.0
        t5_hidden = np.array([[[1.0, 4.0], [2.0, 5.0], [3.0, 6.0], [9000.0, 9000.0]]])
        pooled_t5 = mean_pool_residue_tokens(t5_hidden, seq_len=3, prot_t5=True)
        np.testing.assert_allclose(pooled_t5, np.array([2.0, 5.0], dtype=np.float32))

        # Mismatched token count must hard-fail
        with self.assertRaises(ValueError):
            mean_pool_residue_tokens(esm_hidden, seq_len=4, prot_t5=False)
        with self.assertRaises(ValueError):
            mean_pool_residue_tokens(t5_hidden, seq_len=2, prot_t5=True)

        # NaN hidden state must hard-fail
        bad = t5_hidden.copy()
        bad[0, 1, 0] = np.nan
        with self.assertRaises(ValueError):
            mean_pool_residue_tokens(bad, seq_len=3, prot_t5=True)

    def test_npz_round_trip_and_sequence_sha_tamper_detection(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            npz_path = Path(tmpdir) / "test.npz"
            uid_to_seq = {"U1": "ACDEF", "U2": "GHIKL"}
            mat = np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float32)
            save_embedding_npz(
                npz_path,
                uids=["U1", "U2"],
                embeddings=mat,
                seq_sha256s=[sequence_sha256("ACDEF"), sequence_sha256("GHIKL")],
                backbone_id="toy",
                hf_model_id="toy/model",
                pooling="mean_non_special_tokens",
                dtype_runtime="float32",
                device_runtime="cpu",
                allow_overwrite=False,
            )
            loaded = load_verified_embeddings_npz(npz_path, uid_to_seq, expected_dim=2)
            np.testing.assert_allclose(loaded["U1"], np.array([1.0, 2.0]))
            np.testing.assert_allclose(loaded["U2"], np.array([3.0, 4.0]))

            # Mutated sequence must be rejected via SHA-256 mismatch
            with self.assertRaises(ValueError):
                load_verified_embeddings_npz(
                    npz_path, {"U1": "ACDEG", "U2": "GHIKL"}, expected_dim=2
                )

    def test_clis_refuse_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            existing_manifest = tmp / f"embeddings_manifest_{V}.json"
            existing_manifest.write_text("{}", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                extract_main(
                    [
                        "--config",
                        str(CONFIG_PATH),
                        "--embeddings-dir",
                        str(tmp),
                        "--log-file",
                        str(tmp / "extract.log"),
                    ]
                )

            existing_res = tmp / f"benchmark_oof_summary_plms_{V}.csv"
            existing_res.write_text("existing", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                plm_bench_main(
                    [
                        "--config",
                        str(CONFIG_PATH),
                        "--embeddings-dir",
                        str(EMB_DIR),
                        "--out-dir",
                        str(tmp),
                        "--log-file",
                        str(tmp / "bench.log"),
                    ]
                )


class TestCheckpoint4_3PLMArtifacts(unittest.TestCase):
    """Exhaustive audit of cached 5-pLM embeddings and 15-model benchmark outputs."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.config = load_benchmark_config(CONFIG_PATH)
        cls.bench_by_uid, cls.folds = load_locked_benchmark_and_folds(
            cls.config, verify_sha256=True
        )
        cls.emb_manifest = json.loads(EMB_MANIFEST_JSON.read_text(encoding="utf-8"))
        cls.run_manifest = json.loads(RUN_MANIFEST_JSON.read_text(encoding="utf-8"))
        with PREDS_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.pred_cols = tuple(r.fieldnames or ())
            cls.pred_rows = list(r)
        with RAW_METRICS_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.raw_cols = tuple(r.fieldnames or ())
            cls.raw_rows = list(r)
        with OOF_SUMMARY_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            cls.oof_cols = tuple(r.fieldnames or ())
            cls.oof_rows = list(r)

    def test_all_five_cached_embeddings_verified_safetensors_and_sha256(self) -> None:
        uid_to_seq = {uid: row["rbd_sequence"] for uid, row in self.bench_by_uid.items()}
        expected_backbones = {
            "esm1b_650m": 1280,
            "prott5_xl_u50": 1024,
            "esm2_8m": 320,
            "esm2_150m": 640,
            "esm2_650m": 1280,
        }
        self.assertEqual(set(self.emb_manifest["backbones"].keys()), set(expected_backbones))
        for bid, expected_dim in expected_backbones.items():
            rec = self.emb_manifest["backbones"][bid]
            self.assertEqual(rec["weights_format"], "safetensors")
            self.assertEqual(rec["embedding_dim"], expected_dim)
            self.assertEqual(rec["n_sequences"], 87)
            npz_path = Path(rec["npz_path"])
            self.assertTrue(npz_path.exists())
            self.assertEqual(compute_sha256(npz_path), rec["npz_sha256"])
            emb_map = load_verified_embeddings_npz(npz_path, uid_to_seq, expected_dim=expected_dim)
            self.assertEqual(len(emb_map), 87)

    def test_plm_benchmark_schemas_counts_and_sha256(self) -> None:
        self.assertEqual(validate_columns(self.pred_cols, PREDICTION_COLUMNS), [])
        self.assertEqual(validate_columns(self.raw_cols, RAW_FOLD_METRIC_COLUMNS), [])
        self.assertEqual(validate_columns(self.oof_cols, OOF_SUMMARY_COLUMNS), [])

        # 5 backbones x (logreg[1] + rbfsvm[1] + mlp[3]) = 25 model-seed runs x 79 folds = 1,975
        self.assertEqual(self.run_manifest["total_models"], 15)
        self.assertEqual(self.run_manifest["total_fold_runs"], 1975)
        self.assertEqual(len(self.raw_rows), 1975)
        self.assertEqual(len(self.pred_rows), 28675)
        # 15 models x 14 (protocol, variant, target_receptor) groups = 210
        self.assertEqual(len(self.oof_rows), 210)

        self.assertEqual(compute_sha256(CONFIG_PATH), self.run_manifest["config_sha256"])
        self.assertEqual(
            compute_sha256(EMB_MANIFEST_JSON),
            self.run_manifest["embeddings_manifest_sha256"],
        )
        for rel_path, expected_sha in self.run_manifest["output_artifact_sha256"].items():
            self.assertEqual(compute_sha256(Path(rel_path)), expected_sha)

        # Verify negative_only_specificity rows (15 models) leave rank metrics undefined
        spec_rows = [
            r for r in self.oof_rows if r["variant"] == "hdpp4_non_merbeco_specificity"
        ]
        self.assertEqual(len(spec_rows), 15)
        for r in spec_rows:
            self.assertEqual(r["evaluation_scope"], "negative_only_specificity")
            self.assertEqual(r["pr_auc"], "")
            self.assertEqual(r["roc_auc"], "")
            self.assertNotEqual(r["specificity"], "")

    def test_live_rerun_matches_saved_plm_esm2_8m_logreg_predictions(self) -> None:
        uid_to_seq = {uid: row["rbd_sequence"] for uid, row in self.bench_by_uid.items()}
        emb_map = load_verified_embeddings_npz(
            EMB_DIR / f"esm2_8m_rbd_{V}.npz", uid_to_seq, expected_dim=320
        )
        live_preds, live_raw = evaluate_model_across_folds(
            model_id="plm_esm2_8m_logreg",
            model_family="plm_esm2",
            feature_set="esm2_8m_mean_pool_320d",
            folds=self.folds,
            feature_getter=lambda uids: np.vstack([emb_map[u] for u in uids]),
            model_factory=lambda seed, yt: make_tabular_pipeline(
                "logreg", {"C": 0.5, "max_iter": 2000, "class_weight": "balanced"},
                y_train=yt, seed=seed,
            ),
            model_seeds=[42],
        )
        saved_preds = [r for r in self.pred_rows if r["model_id"] == "plm_esm2_8m_logreg"]
        saved_raw = [r for r in self.raw_rows if r["model_id"] == "plm_esm2_8m_logreg"]
        self.assertEqual(live_preds, saved_preds)
        self.assertEqual(live_raw, saved_raw)

    def test_raw_data_remains_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean, f"Raw data immutability violated: {audit}")


if __name__ == "__main__":
    unittest.main()
