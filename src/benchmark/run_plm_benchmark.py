"""Run Checkpoint 4.3 frozen pLM probe benchmarks across all 79 locked v1.1 folds.

Evaluates 5 pre-registered frozen pLM backbones x 3 fold-safe probes = 15 models:
  Backbones:
    - esm1b_650m    (facebook/esm1b_t33_650M_UR50S,       2018-03-31, 1280-D)
    - prott5_xl_u50 (Rostlab/prot_t5_xl_half_uniref50-enc,2019-07-31, 1024-D)
    - esm2_8m       (facebook/esm2_t6_8M_UR50D,           2021-04-30,  320-D)
    - esm2_150m     (facebook/esm2_t30_150M_UR50D,        2021-04-30,  640-D)
    - esm2_650m     (facebook/esm2_t33_650M_UR50D,        2021-04-30, 1280-D)
  Probes (StandardScaler fit strictly inside train_fold):
    - logreg (L2 LogisticRegression, balanced, deterministic seed [42])
    - rbfsvm (SafeRBFSVMClassifier, balanced, deterministic seed [42])
    - mlp    (64-unit L2-regularized MLP, stochastic seeds [42, 43, 44])

Outputs:
  - results/benchmark_predictions_plms_v1.1.csv
  - results/benchmark_raw_metrics_plms_v1.1.csv
  - results/benchmark_oof_summary_plms_v1.1.csv
  - results/plms_run_manifest_v1.1.json
  - logs/checkpoint4_3_plm_benchmark.log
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
from typing import Any, Mapping, Sequence

import numpy as np
import sklearn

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
from .extract_plm_embeddings import load_verified_embeddings_npz


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("benchmark.run_plm_benchmark")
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


def run_all_plm_probes(
    config: Mapping[str, Any],
    bench_by_uid: Mapping[str, Mapping[str, str]],
    folds: Sequence[FoldSpec],
    embeddings_dir: Path,
    embeddings_manifest: Mapping[str, Any],
    logger: logging.Logger,
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], dict[str, Any]]:
    """Run all 5 pLM backbones x 3 probes across all locked folds and compute OOF + 95% CI."""
    v = str(config["inputs"]["dataset_version"])
    eval_cfg = config["evaluation"]
    threshold = float(eval_cfg["decision_threshold"])
    boot_cfg = eval_cfg["bootstrap"]
    det_seeds = [int(s) for s in eval_cfg["deterministic_model_seeds"]]
    sto_seeds = [int(s) for s in eval_cfg["stochastic_model_seeds"]]

    uid_to_seq = {uid: row["rbd_sequence"] for uid, row in bench_by_uid.items()}
    plm_cfg = config["models"]["checkpoint4_3_plms"]

    all_preds: list[dict[str, str]] = []
    all_fold_metrics: list[dict[str, str]] = []
    per_model_timings: dict[str, dict[str, Any]] = {}

    for bcfg in plm_cfg["backbones"]:
        bid = str(bcfg["backbone_id"])
        dim = int(bcfg["embedding_dim"])
        npz_path = embeddings_dir / f"{bid}_rbd_{v}.npz"

        expected_sha = embeddings_manifest["backbones"][bid]["npz_sha256"]
        actual_sha = compute_sha256(npz_path)
        if actual_sha != expected_sha:
            raise ValueError(
                f"Embedding NPZ SHA-256 drift for {npz_path}: disk={actual_sha} != manifest={expected_sha}"
            )
        emb_map = load_verified_embeddings_npz(npz_path, uid_to_seq, expected_dim=dim)

        def _make_getter(emap: Mapping[str, np.ndarray]):
            return lambda uids: np.vstack([emap[u] for u in uids])

        getter = _make_getter(emb_map)

        for pcfg in plm_cfg["probes"]:
            pid = str(pcfg["probe_id"])
            params = dict(pcfg.get("params", {}))
            seeds = sto_seeds if bool(pcfg["stochastic"]) else det_seeds
            mid = f"plm_{bid}_{pid}"
            mfam = f"plm_{bcfg['cutoff_group']}"
            fset = f"{bid}_mean_pool_{dim}d"

            t0 = time.perf_counter()
            preds, fmetrics = evaluate_model_across_folds(
                model_id=mid,
                model_family=mfam,
                feature_set=fset,
                folds=folds,
                feature_getter=getter,
                model_factory=lambda seed, yt, pt=pid, prm=params: make_tabular_pipeline(
                    pt, prm, y_train=yt, seed=seed
                ),
                model_seeds=seeds,
                decision_threshold=threshold,
            )
            elapsed = time.perf_counter() - t0
            all_preds.extend(preds)
            all_fold_metrics.extend(fmetrics)
            per_model_timings[mid] = {
                "backbone_id": bid,
                "hf_model_id": str(bcfg["hf_model_id"]),
                "published_cutoff": str(bcfg["published_cutoff"]),
                "probe_id": pid,
                "model_family": mfam,
                "feature_set": fset,
                "embedding_npz_sha256": actual_sha,
                "seeds": seeds,
                "n_fold_runs": len(fmetrics),
                "n_prediction_rows": len(preds),
                "elapsed_sec": round(elapsed, 3),
            }
            logger.info(
                "pLM %-28s | seeds=%s | folds=%3d | preds=%4d | %.2fs",
                mid,
                seeds,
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
        "dataset_version": v,
        "checkpoint": "4.3_plm_frozen_probes",
        "executed_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scikit_learn": sklearn.__version__,
        },
        "total_models": len(per_model_timings),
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
        description="Run Checkpoint 4.3 frozen pLM probes across all 79 locked folds."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path(f"src/benchmark/config_{PROJECT_DATASET_VERSION}.yaml"),
    )
    parser.add_argument(
        "--embeddings-dir",
        type=Path,
        default=Path("data/embeddings"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint4_3_plm_benchmark.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    try:
        config = load_benchmark_config(args.config)
        v = str(config["inputs"]["dataset_version"])

        preds_path = args.out_dir / f"benchmark_predictions_plms_{v}.csv"
        raw_path = args.out_dir / f"benchmark_raw_metrics_plms_{v}.csv"
        oof_path = args.out_dir / f"benchmark_oof_summary_plms_{v}.csv"
        manifest_path = args.out_dir / f"plms_run_manifest_{v}.json"

        all_outputs = (preds_path, raw_path, oof_path, manifest_path)
        if not args.allow_overwrite:
            existing = [p for p in all_outputs if p.exists()]
            if existing:
                raise FileExistsError(
                    "Refusing to overwrite existing Checkpoint 4.3 output(s) without --allow-overwrite: "
                    + ", ".join(str(p) for p in existing)
                )

        emb_manifest_path = args.embeddings_dir / f"embeddings_manifest_{v}.json"
        if not emb_manifest_path.exists():
            raise FileNotFoundError(
                f"Embeddings manifest missing (run extract_plm_embeddings first): {emb_manifest_path}"
            )
        emb_manifest = json.loads(emb_manifest_path.read_text(encoding="utf-8"))

        bench_by_uid, folds = load_locked_benchmark_and_folds(config, verify_sha256=True)
        logger.info(
            "Loaded %d locked RBDs and %d verified folds (%s); starting 15 pLM probe models...",
            len(bench_by_uid),
            len(folds),
            v,
        )
        preds, raw_metrics, oof_summary, run_meta = run_all_plm_probes(
            config, bench_by_uid, folds, args.embeddings_dir, emb_manifest, logger
        )

        write_csv_atomic(preds, PREDICTION_COLUMNS, preds_path, args.allow_overwrite)
        write_csv_atomic(raw_metrics, RAW_FOLD_METRIC_COLUMNS, raw_path, args.allow_overwrite)
        write_csv_atomic(oof_summary, OOF_SUMMARY_COLUMNS, oof_path, args.allow_overwrite)

        run_meta["config_path"] = args.config.as_posix()
        run_meta["config_sha256"] = compute_sha256(args.config)
        run_meta["embeddings_manifest_path"] = emb_manifest_path.as_posix()
        run_meta["embeddings_manifest_sha256"] = compute_sha256(emb_manifest_path)
        run_meta["output_artifact_sha256"] = {
            p.as_posix(): compute_sha256(p) for p in (preds_path, raw_path, oof_path)
        }
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(
            json.dumps(run_meta, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        logger.info(
            "Checkpoint 4.3 pLM benchmark complete: %d fold runs, %d OOF summary rows written to %s.",
            len(raw_metrics),
            len(oof_summary),
            args.out_dir,
        )
        return 0
    finally:
        _close_file_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
