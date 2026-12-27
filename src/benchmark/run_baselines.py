"""Run Checkpoint 4.2 classical & homology baselines across all 79 locked v1.1 folds.

Evaluates 7 pre-registered baselines strictly inside each fold (zero preprocessing
leakage, zero test-set tuning, deterministic seeds):
  1. homology_blosum62_knn3      (BLOSUM62 k=3 similarity-weighted k-NN)
  2. homology_blosum62_simkernel (BLOSUM62 exponential kernel tau=0.05)
  3. seq_physchem_logreg         (430-D AAC+DPC+PhysChem + StandardScaler + L2 LogReg)
  4. seq_physchem_rf             (430-D AAC+DPC+PhysChem + RandomForest, 3 seeds)
  5. seq_physchem_xgb            (430-D AAC+DPC+PhysChem + XGBoost, 3 seeds)
  6. seq_physchem_rbfsvm         (430-D AAC+DPC+PhysChem + SafeRBFSVM)
  7. seq_kmer3_tfidf_logreg      (train-fit char 3-mer TF-IDF + L2 LogReg)

Outputs:
  - results/benchmark_predictions_baselines_v1.1.csv
  - results/benchmark_raw_metrics_baselines_v1.1.csv
  - results/benchmark_oof_summary_baselines_v1.1.csv
  - results/baselines_run_manifest_v1.1.json
  - logs/checkpoint4_2_baselines.log
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
import platform
import sys
import time
from typing import Any, Callable, Mapping, Sequence

import Bio
import numpy as np
import sklearn
import xgboost as xgb

from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import PROJECT_DATASET_VERSION
from .evaluator import (
    FoldSpec,
    OOF_SUMMARY_COLUMNS,
    PREDICTION_COLUMNS,
    RAW_FOLD_METRIC_COLUMNS,
    evaluate_model_across_folds,
    load_benchmark_config,
    load_locked_benchmark_and_folds,
    make_tabular_pipeline,
    summarize_oof_predictions,
    write_csv_atomic,
)
from .features import (
    HomologyBLOSUM62KNN,
    HomologyBLOSUM62SimKernel,
    build_aac_dpc_physchem_matrix,
    build_kmer_tfidf_logreg_pipeline,
    load_pairwise_identity_lookup,
)


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("benchmark.run_baselines")
    logger.setLevel(logging.INFO)
    for handler in list(logger.handlers):
        handler.close()
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")

    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(formatter)
    logger.addHandler(sh)

    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(log_file, encoding="utf-8")
        fh.setFormatter(formatter)
        logger.addHandler(fh)
    return logger


def _close_file_handlers(logger: logging.Logger) -> None:
    for handler in list(logger.handlers):
        if isinstance(handler, logging.FileHandler):
            handler.close()
            logger.removeHandler(handler)


def build_baseline_runner_specs(
    config: Mapping[str, Any],
    bench_by_uid: Mapping[str, Mapping[str, str]],
    pairwise_lookup: Mapping[tuple[str, str], float],
) -> list[dict[str, Any]]:
    """Build deterministic (feature_getter, model_factory, seeds) specs for all 7 baselines."""
    uid_to_seq = {uid: row["rbd_sequence"] for uid, row in bench_by_uid.items()}
    physchem_map = build_aac_dpc_physchem_matrix(uid_to_seq)

    def get_uids(uids: Sequence[str]) -> list[str]:
        return list(uids)

    def get_seqs(uids: Sequence[str]) -> list[str]:
        return [uid_to_seq[u] for u in uids]

    def get_physchem(uids: Sequence[str]) -> np.ndarray:
        return np.vstack([physchem_map[u] for u in uids])

    eval_cfg = config["evaluation"]
    det_seeds = [int(s) for s in eval_cfg["deterministic_model_seeds"]]
    sto_seeds = [int(s) for s in eval_cfg["stochastic_model_seeds"]]

    specs: list[dict[str, Any]] = []
    for mcfg in config["models"]["checkpoint4_2_baselines"]:
        mid = str(mcfg["model_id"])
        mfam = str(mcfg["family"])
        fset = str(mcfg["feature_set"])
        params = dict(mcfg.get("params", {}))
        seeds = sto_seeds if bool(mcfg["stochastic"]) else det_seeds

        feature_getter: Callable[[Sequence[str]], Any]
        model_factory: Callable[[int, Sequence[int]], Any]

        if mid == "homology_blosum62_knn3":
            feature_getter = get_uids
            k = int(params.get("n_neighbors", 3))
            model_factory = lambda seed, yt, k=k: HomologyBLOSUM62KNN(
                pairwise_lookup=pairwise_lookup, n_neighbors=k
            )
        elif mid == "homology_blosum62_simkernel":
            feature_getter = get_uids
            tau = float(params.get("temperature", 0.05))
            model_factory = lambda seed, yt, tau=tau: HomologyBLOSUM62SimKernel(
                pairwise_lookup=pairwise_lookup, temperature=tau
            )
        elif mid == "seq_physchem_logreg":
            feature_getter = get_physchem
            model_factory = lambda seed, yt, p=params: make_tabular_pipeline(
                "logreg", p, y_train=yt, seed=seed
            )
        elif mid == "seq_physchem_rf":
            feature_getter = get_physchem
            model_factory = lambda seed, yt, p=params: make_tabular_pipeline(
                "rf", p, y_train=yt, seed=seed
            )
        elif mid == "seq_physchem_xgb":
            feature_getter = get_physchem
            model_factory = lambda seed, yt, p=params: make_tabular_pipeline(
                "xgb", p, y_train=yt, seed=seed
            )
        elif mid == "seq_physchem_rbfsvm":
            feature_getter = get_physchem
            model_factory = lambda seed, yt, p=params: make_tabular_pipeline(
                "rbfsvm", p, y_train=yt, seed=seed
            )
        elif mid == "seq_kmer3_tfidf_logreg":
            feature_getter = get_seqs
            ng = tuple(int(x) for x in params.get("ngram_range", [3, 3]))
            min_df = int(params.get("min_df", 2))
            c_val = float(params.get("C", 1.0))
            cw = str(params.get("class_weight", "balanced"))
            model_factory = (
                lambda seed, yt, ng=ng, min_df=min_df, c_val=c_val, cw=cw: build_kmer_tfidf_logreg_pipeline(
                    ngram_range=ng,
                    min_df=min_df,
                    C=c_val,
                    class_weight=cw,
                    random_state=seed,
                )
            )
        else:
            raise ValueError(f"Unknown Checkpoint 4.2 baseline model_id: {mid!r}")

        specs.append(
            {
                "model_id": mid,
                "model_family": mfam,
                "feature_set": fset,
                "params": params,
                "seeds": seeds,
                "feature_getter": feature_getter,
                "model_factory": model_factory,
            }
        )
    return specs


def run_all_baselines(
    config: Mapping[str, Any],
    bench_by_uid: Mapping[str, Mapping[str, str]],
    folds: Sequence[FoldSpec],
    pairwise_lookup: Mapping[tuple[str, str], float],
    logger: logging.Logger,
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], dict[str, Any]]:
    """Run all 7 baselines across all locked folds and compute OOF + 95% CI summary."""
    eval_cfg = config["evaluation"]
    threshold = float(eval_cfg["decision_threshold"])
    boot_cfg = eval_cfg["bootstrap"]

    specs = build_baseline_runner_specs(config, bench_by_uid, pairwise_lookup)
    all_preds: list[dict[str, str]] = []
    all_fold_metrics: list[dict[str, str]] = []
    per_model_timings: dict[str, dict[str, Any]] = {}

    for spec in specs:
        mid = spec["model_id"]
        t0 = time.perf_counter()
        preds, fmetrics = evaluate_model_across_folds(
            model_id=mid,
            model_family=spec["model_family"],
            feature_set=spec["feature_set"],
            folds=folds,
            feature_getter=spec["feature_getter"],
            model_factory=spec["model_factory"],
            model_seeds=spec["seeds"],
            decision_threshold=threshold,
        )
        elapsed = time.perf_counter() - t0
        all_preds.extend(preds)
        all_fold_metrics.extend(fmetrics)
        per_model_timings[mid] = {
            "model_family": spec["model_family"],
            "feature_set": spec["feature_set"],
            "seeds": spec["seeds"],
            "n_fold_runs": len(fmetrics),
            "n_prediction_rows": len(preds),
            "elapsed_sec": round(elapsed, 3),
        }
        logger.info(
            "Baseline %-28s | seeds=%s | folds=%3d | preds=%4d | %.2fs",
            mid,
            spec["seeds"],
            len(fmetrics),
            len(preds),
            elapsed,
        )

    t_boot = time.perf_counter()
    oof_summary = summarize_oof_predictions(
        all_preds,
        all_fold_metrics,
        decision_threshold=threshold,
        n_bootstrap=int(boot_cfg["n_resamples"]),
        confidence_level=float(boot_cfg["confidence_level"]),
        bootstrap_seed=int(boot_cfg["seed"]),
    )
    boot_sec = time.perf_counter() - t_boot
    logger.info(
        "Computed pooled OOF + stratified bootstrap (%d resamples) summary (%d rows) in %.2fs.",
        int(boot_cfg["n_resamples"]),
        len(oof_summary),
        boot_sec,
    )

    run_meta = {
        "dataset_version": str(config["inputs"]["dataset_version"]),
        "checkpoint": "4.2_classical_and_homology_baselines",
        "executed_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scikit_learn": sklearn.__version__,
            "xgboost": xgb.__version__,
            "biopython": Bio.__version__,
        },
        "total_models": len(specs),
        "total_folds_per_seed": len(folds),
        "total_fold_runs": len(all_fold_metrics),
        "total_prediction_rows": len(all_preds),
        "total_oof_summary_rows": len(oof_summary),
        "bootstrap_elapsed_sec": round(boot_sec, 3),
        "models": per_model_timings,
    }
    return all_preds, all_fold_metrics, oof_summary, run_meta


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run Checkpoint 4.2 classical & homology baselines across all 79 locked folds."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path(f"src/benchmark/config_{PROJECT_DATASET_VERSION}.yaml"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint4_2_baselines.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    try:
        config = load_benchmark_config(args.config)
        v = str(config["inputs"]["dataset_version"])

        preds_path = args.out_dir / f"benchmark_predictions_baselines_{v}.csv"
        raw_path = args.out_dir / f"benchmark_raw_metrics_baselines_{v}.csv"
        oof_path = args.out_dir / f"benchmark_oof_summary_baselines_{v}.csv"
        manifest_path = args.out_dir / f"baselines_run_manifest_{v}.json"

        all_outputs = (preds_path, raw_path, oof_path, manifest_path)
        if not args.allow_overwrite:
            existing = [p for p in all_outputs if p.exists()]
            if existing:
                raise FileExistsError(
                    "Refusing to overwrite existing Checkpoint 4.2 output(s) without --allow-overwrite: "
                    + ", ".join(str(p) for p in existing)
                )

        bench_by_uid, folds = load_locked_benchmark_and_folds(config, verify_sha256=True)
        pw_path = Path(config["inputs"]["pairwise_identity_csv"])
        actual_pw_sha = compute_sha256(pw_path)
        if actual_pw_sha != str(config["inputs"]["pairwise_identity_sha256"]):
            raise ValueError(
                f"Pairwise identity SHA-256 mismatch: disk={actual_pw_sha} vs config={config['inputs']['pairwise_identity_sha256']}"
            )
        pairwise_lookup = load_pairwise_identity_lookup(pw_path)

        logger.info(
            "Loaded %d locked RBDs and %d verified folds (%s); starting 7 baselines...",
            len(bench_by_uid),
            len(folds),
            v,
        )
        preds, raw_metrics, oof_summary, run_meta = run_all_baselines(
            config, bench_by_uid, folds, pairwise_lookup, logger
        )

        write_csv_atomic(preds, PREDICTION_COLUMNS, preds_path, args.allow_overwrite)
        write_csv_atomic(raw_metrics, RAW_FOLD_METRIC_COLUMNS, raw_path, args.allow_overwrite)
        write_csv_atomic(oof_summary, OOF_SUMMARY_COLUMNS, oof_path, args.allow_overwrite)

        run_meta["config_path"] = args.config.as_posix()
        run_meta["config_sha256"] = compute_sha256(args.config)
        run_meta["output_artifact_sha256"] = {
            p.as_posix(): compute_sha256(p) for p in (preds_path, raw_path, oof_path)
        }
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(
            json.dumps(run_meta, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        logger.info(
            "Checkpoint 4.2 complete: %d fold runs, %d OOF summary rows written to %s.",
            len(raw_metrics),
            len(oof_summary),
            args.out_dir,
        )
        return 0
    finally:
        _close_file_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
