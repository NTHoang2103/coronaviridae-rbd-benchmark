"""Unit and deliverable tests for Checkpoint 6.3 sensitivity analyses & ablations (A1-A4)."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from sklearn.linear_model import LogisticRegression

from src.ablation.sensitivity_and_ablations import (
    SENSITIVITY_ABLATION_COLUMNS,
    _InFoldOversamplingEstimator,
    _SafeInFoldPCAWrapper,
    main as sens_main,
)
from src.curation.inspect_sources import audit_against_manifest
from src.curation.schemas import PROJECT_DATASET_VERSION, validate_columns

V = PROJECT_DATASET_VERSION
CONFIG_PATH = Path(f"src/ablation/config_phase6_{V}.yaml")
ABLAT_DIR = Path("results/ablation")
SENS_CSV = ABLAT_DIR / f"sensitivity_ablations_{V}.csv"
DIAG_JSON = ABLAT_DIR / f"ablation_structural_diagnostics_{V}.json"
RAW_DIR = Path("data/raw")
MANIFEST_CSV = RAW_DIR / "source_manifest.csv"


class TestCheckpoint6_3GuardsAndLeakage(unittest.TestCase):
    """Offline tests for in-fold PCA/oversampling zero-leakage and CLI overwrite refusal."""

    def test_infold_pca_wrapper_invariant_to_other_test_rows(self) -> None:
        rng = np.random.default_rng(42)
        X_tr = rng.normal(0.0, 1.0, size=(12, 64))
        y_tr = np.array([1] * 4 + [0] * 8, dtype=np.int64)
        X_te_a = rng.normal(0.0, 1.0, size=(4, 64))
        X_te_b = X_te_a.copy()
        X_te_b[1:] += 1e6

        w = _SafeInFoldPCAWrapper(16, LogisticRegression(C=0.5, random_state=42)).fit(X_tr, y_tr)
        # Capped cleanly to n_train - 1 = 11 when 16 > 11
        self.assertEqual(w.pca_.n_components_, 11)
        pa = w.predict_proba(X_te_a)
        pb = w.predict_proba(X_te_b)
        self.assertAlmostEqual(float(pa[0, 1]), float(pb[0, 1]), places=12)

    def test_infold_oversampling_deterministic_and_balanced(self) -> None:
        rng = np.random.default_rng(5)
        X_tr = rng.normal(0.0, 1.0, size=(20, 8))
        y_tr = np.array([1] * 3 + [0] * 17, dtype=np.int64)
        X_te = rng.normal(0.0, 1.0, size=(5, 8))

        def fac(s: int, y_: list[int]):
            self.assertEqual(sum(y_), len(y_) - sum(y_))
            return LogisticRegression(C=0.5, random_state=s)

        e1 = _InFoldOversamplingEstimator(fac, seed=42).fit(X_tr, y_tr)
        e2 = _InFoldOversamplingEstimator(fac, seed=42).fit(X_tr, y_tr)
        np.testing.assert_allclose(e1.predict_proba(X_te), e2.predict_proba(X_te))

    def test_cli_refuses_overwrite_without_flag(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            (p / f"sensitivity_ablations_{V}.csv").write_text("x", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                sens_main(["--config", str(CONFIG_PATH), "--out-dir", str(p), "--log-file", str(p / "s.log")])


class TestCheckpoint6_3Deliverables(unittest.TestCase):
    """Audit Checkpoint 6.3 sensitivity & ablation CSV and structural diagnostics JSON."""

    def test_sensitivity_csv_schema_groups_and_invariants(self) -> None:
        self.assertTrue(SENS_CSV.exists(), f"Missing {SENS_CSV}")
        self.assertTrue(DIAG_JSON.exists(), f"Missing {DIAG_JSON}")

        with SENS_CSV.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            self.assertEqual(validate_columns(r.fieldnames or [], SENSITIVITY_ABLATION_COLUMNS), [])
            rows = list(r)

        groups = {row["ablation_group"] for row in rows}
        self.assertEqual(
            groups,
            {
                "A1_identity_and_linkage",
                "A2_qc_and_label_policy",
                "A3_duplicate_handling",
                "A4a_class_imbalance",
                "A4b_high_dim_pca",
                "A4c_logreg_l2_sweep",
            },
        )

        # Verify hDPP4 infeasible single-linkage 50% & 60% are transparently recorded as FALSE
        infeasible_a1 = [
            row
            for row in rows
            if row["ablation_group"] == "A1_identity_and_linkage" and row["feasible"] == "FALSE"
        ]
        self.assertGreaterEqual(len(infeasible_a1), 20)  # 10 models x 2 thresholds (50%, 60%)

        # Verify A2 NA->0 violation audit stays strictly evaluated on verified hDPP4 records (DEC-02)
        na_audit_rows = [
            row
            for row in rows
            if row["ablation_variant"] == "hdpp4_na_imputed_zero_violation_audit"
        ]
        self.assertGreater(len(na_audit_rows), 0)
        for row in na_audit_rows:
            self.assertEqual(row["target_receptor"], "hDPP4")
            expected_n = 43 if row["protocol_variant"] == "hdpp4_merbeco_subclade" else 76
            self.assertEqual(int(row["n_eval_samples"]), expected_n)

        # Verify A3 deduplicated has 0% exact duplicate leakage while naive has >0%
        diag = json.loads(DIAG_JSON.read_text(encoding="utf-8"))
        self.assertEqual(
            diag["A2_qc_and_label_policy"]["hDPP4_hdpp4_na_imputed_zero_violation_audit"]["n_extra_train_na_injected"],
            9,
        )
        for tgt in ("hACE2", "hDPP4"):
            self.assertEqual(diag["A3_duplicate_handling"][tgt]["dedup_exact_dup_leak_rate"], 0.0)
            self.assertGreater(diag["A3_duplicate_handling"][tgt]["naive_exact_dup_leak_rate"], 0.30)

        # Verify A1 explicitly detects the hACE2 single_linkage_70 clade label reversal
        self.assertTrue(
            diag["A1_identity_and_linkage"]["hACE2_single_linkage_70"]["clade_label_reversal"]["has_reversal"]
        )

    def test_raw_data_immutable(self) -> None:
        _, audit = audit_against_manifest(RAW_DIR, MANIFEST_CSV)
        self.assertTrue(audit.is_clean)


if __name__ == "__main__":
    unittest.main()
