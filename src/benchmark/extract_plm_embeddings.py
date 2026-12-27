"""Extract and cache frozen protein language model (pLM) RBD embeddings (Checkpoint 4.3).

Strictly retrospective feature extraction over the 87 locked v1.1 natural RBD sequences
(DEC-02, DEC-11, DEC-12). Processes sequences one by one (`batch_size=1`, zero padding
tokens) inside `torch.inference_mode()` and mean-pools strictly over amino-acid residue
positions (excluding <cls>, <eos>, and </s> special tokens):
  - ESM-1b / ESM-2: raw uppercase sequence; residue slice hidden[0, 1 : 1 + L, :]
  - ProtT5-XL-U50:  space-separated amino acids (" ".join(seq)); residue slice hidden[0, :L, :]

Saves deterministic float32 matrices to:
  - data/embeddings/<backbone_id>_rbd_v1.1.npz
  - data/embeddings/embeddings_manifest_v1.1.json
  - logs/checkpoint4_3_extract_embeddings.log
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import gc
import hashlib
import json
import logging
from pathlib import Path
import platform
import re
import sys
import time
from typing import Any, Mapping, Sequence

import numpy as np
import torch
import transformers
from transformers import AutoModel, AutoTokenizer, T5EncoderModel, T5Tokenizer

from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import BENCHMARK_DATASET_COLUMNS, PROJECT_DATASET_VERSION, validate_columns
from .evaluator import load_benchmark_config


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("benchmark.extract_plm_embeddings")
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


def is_prot_t5_model(hf_model_id: str) -> bool:
    """Return True if the HuggingFace checkpoint belongs to the Rostlab ProtT5 family."""
    return "prot_t5" in hf_model_id.lower()


def format_sequence_for_backbone(sequence: str, hf_model_id: str) -> str:
    """Format an amino-acid RBD sequence for ESM vs ProtT5 tokenizers."""
    seq = sequence.strip().upper()
    if not seq:
        raise ValueError("Empty amino-acid sequence cannot be embedded.")
    if is_prot_t5_model(hf_model_id):
        # Rostlab ProtT5 protocol: map rare U/Z/O/B -> X and space-separate residues
        mapped = re.sub(r"[UZOB]", "X", seq)
        return " ".join(list(mapped))
    return seq


def mean_pool_residue_tokens(
    hidden_state: np.ndarray,
    seq_len: int,
    *,
    prot_t5: bool,
) -> np.ndarray:
    """Mean-pool strictly over amino-acid residue positions (excluding special tokens).

    Args:
      hidden_state: array of shape (1, T, D) or (T, D) from batch_size=1 forward pass.
      seq_len: exact amino-acid length L of the RBD sequence.
      prot_t5: True for ProtT5 (trailing </s> only -> T == L + 1);
               False for ESM-1b/ESM-2 (<cls> + residues + <eos> -> T == L + 2).
    """
    arr = np.asarray(hidden_state, dtype=np.float64)
    if arr.ndim == 3:
        if arr.shape[0] != 1:
            raise ValueError(f"Expected batch size 1, got shape {arr.shape}")
        arr = arr[0]
    if arr.ndim != 2:
        raise ValueError(f"Expected 2-D or 3-D hidden state, got shape {arr.shape}")

    total_tokens = arr.shape[0]
    if prot_t5:
        expected_tokens = seq_len + 1
        if total_tokens != expected_tokens:
            raise ValueError(
                f"ProtT5 token length mismatch: got {total_tokens}, expected {expected_tokens} (L={seq_len} + </s>)."
            )
        residue_reps = arr[:seq_len, :]
    else:
        expected_tokens = seq_len + 2
        if total_tokens != expected_tokens:
            raise ValueError(
                f"ESM token length mismatch: got {total_tokens}, expected {expected_tokens} (<cls> + L={seq_len} + <eos>)."
            )
        residue_reps = arr[1 : 1 + seq_len, :]

    pooled = np.mean(residue_reps, axis=0).astype(np.float32)
    if np.any(np.isnan(pooled)) or np.any(np.isinf(pooled)):
        raise ValueError("Pooled embedding contains NaN or Inf values.")
    return pooled


def sequence_sha256(seq: str) -> str:
    return hashlib.sha256(seq.strip().upper().encode("utf-8")).hexdigest()


def save_embedding_npz(
    output_path: Path,
    *,
    uids: Sequence[str],
    embeddings: np.ndarray,
    seq_sha256s: Sequence[str],
    backbone_id: str,
    hf_model_id: str,
    pooling: str,
    dtype_runtime: str,
    device_runtime: str,
    allow_overwrite: bool,
) -> None:
    """Save frozen embeddings atomically as compressed float32 NPZ."""
    if output_path.exists() and not allow_overwrite:
        raise FileExistsError(
            f"Refusing to overwrite existing embedding archive without --allow-overwrite: {output_path}"
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        output_path,
        uids=np.asarray(list(uids), dtype="U64"),
        embeddings=np.asarray(embeddings, dtype=np.float32),
        seq_sha256s=np.asarray(list(seq_sha256s), dtype="U64"),
        backbone_id=np.asarray(backbone_id),
        hf_model_id=np.asarray(hf_model_id),
        pooling=np.asarray(pooling),
        dtype_runtime=np.asarray(dtype_runtime),
        device_runtime=np.asarray(device_runtime),
        transformers_version=np.asarray(transformers.__version__),
        torch_version=np.asarray(torch.__version__),
    )


def load_verified_embeddings_npz(
    npz_path: Path,
    expected_uid_to_seq: Mapping[str, str],
    expected_dim: int | None = None,
) -> dict[str, np.ndarray]:
    """Load cached NPZ embeddings and verify exact UID & sequence SHA-256 integrity."""
    with np.load(npz_path, allow_pickle=False) as data:
        uids = [str(u) for u in data["uids"].tolist()]
        emb = np.asarray(data["embeddings"], dtype=np.float32)
        shas = [str(s) for s in data["seq_sha256s"].tolist()]

    if len(uids) != len(expected_uid_to_seq):
        raise ValueError(
            f"Embedding row count mismatch in {npz_path}: {len(uids)} != {len(expected_uid_to_seq)}"
        )
    if emb.ndim != 2 or emb.shape[0] != len(uids):
        raise ValueError(f"Malformed embedding matrix shape {emb.shape} in {npz_path}")
    if expected_dim is not None and emb.shape[1] != expected_dim:
        raise ValueError(
            f"Embedding dim mismatch in {npz_path}: got {emb.shape[1]}, expected {expected_dim}"
        )
    if np.any(np.isnan(emb)) or np.any(np.isinf(emb)):
        raise ValueError(f"NaN/Inf values detected in {npz_path}")

    out: dict[str, np.ndarray] = {}
    for uid, vec, sha in zip(uids, emb, shas):
        if uid not in expected_uid_to_seq:
            raise ValueError(f"Unexpected UID {uid!r} in {npz_path}")
        actual_sha = sequence_sha256(expected_uid_to_seq[uid])
        if sha != actual_sha:
            raise ValueError(
                f"Sequence SHA-256 mismatch for {uid} in {npz_path}: {sha} != {actual_sha}"
            )
        out[uid] = vec.astype(np.float64)
    return out


def _extract_single_backbone_on_device(
    *,
    hf_model_id: str,
    hf_revision: str,
    uids: Sequence[str],
    seqs: Sequence[str],
    expected_dim: int,
    device: str,
    torch_dtype: torch.dtype,
    logger: logging.Logger,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Load tokenizer + safetensors model on target device/dtype and extract RBD vectors."""
    prot_t5 = is_prot_t5_model(hf_model_id)
    t0 = time.perf_counter()

    if prot_t5:
        tokenizer = T5Tokenizer.from_pretrained(
            hf_model_id, revision=hf_revision, do_lower_case=False
        )
        model = T5EncoderModel.from_pretrained(
            hf_model_id, revision=hf_revision, dtype=torch_dtype, use_safetensors=True
        )
    else:
        tokenizer = AutoTokenizer.from_pretrained(hf_model_id, revision=hf_revision)
        model = AutoModel.from_pretrained(
            hf_model_id, revision=hf_revision, dtype=torch_dtype, use_safetensors=True
        )

    model.eval()
    model.to(device)
    load_sec = time.perf_counter() - t0

    t1 = time.perf_counter()
    vectors: list[np.ndarray] = []
    with torch.inference_mode():
        for uid, seq in zip(uids, seqs):
            formatted = format_sequence_for_backbone(seq, hf_model_id)
            encoded = tokenizer(
                formatted,
                return_tensors="pt",
                add_special_tokens=True,
                padding=False,
                truncation=False,
            )
            encoded = {k: v.to(device) for k, v in encoded.items()}
            outputs = model(**encoded)
            hidden = outputs.last_hidden_state.detach().float().cpu().numpy()
            vec = mean_pool_residue_tokens(hidden, len(seq), prot_t5=prot_t5)
            if vec.shape != (expected_dim,):
                raise ValueError(
                    f"Backbone {hf_model_id} produced dim {vec.shape} != ({expected_dim},) for {uid}"
                )
            vectors.append(vec)
    infer_sec = time.perf_counter() - t1

    mat = np.vstack(vectors).astype(np.float32)
    norms = np.linalg.norm(mat, axis=1)
    if np.any(norms <= 0.0):
        raise ValueError(f"Zero-norm embedding produced by {hf_model_id}")

    commit_hash = getattr(model.config, "_commit_hash", "") or ""
    meta = {
        "hf_model_id": hf_model_id,
        "hf_revision": hf_revision,
        "hf_commit_hash": str(commit_hash),
        "weights_format": "safetensors",
        "model_class": model.__class__.__name__,
        "tokenizer_class": tokenizer.__class__.__name__,
        "device_runtime": device,
        "dtype_runtime": str(torch_dtype).replace("torch.", ""),
        "n_sequences": len(uids),
        "embedding_dim": int(mat.shape[1]),
        "load_elapsed_sec": round(load_sec, 3),
        "inference_elapsed_sec": round(infer_sec, 3),
        "l2_norm_min": round(float(np.min(norms)), 6),
        "l2_norm_mean": round(float(np.mean(norms)), 6),
        "l2_norm_max": round(float(np.max(norms)), 6),
    }

    del model
    del tokenizer
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()

    logger.info(
        "Extracted %-38s | %s (%s) | shape=%s | load=%.1fs infer=%.1fs | norm=[%.2f, %.2f]",
        hf_model_id,
        device,
        meta["dtype_runtime"],
        tuple(mat.shape),
        load_sec,
        infer_sec,
        meta["l2_norm_min"],
        meta["l2_norm_max"],
    )
    return mat, meta


def extract_backbone_with_safe_fallback(
    *,
    backbone_cfg: Mapping[str, Any],
    uids: Sequence[str],
    seqs: Sequence[str],
    logger: logging.Logger,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Run extraction on CUDA (FP16/FP32 per config) with automatic CPU FP32 fallback."""
    hf_id = str(backbone_cfg["hf_model_id"])
    hf_rev = str(backbone_cfg.get("hf_revision", "main"))
    expected_dim = int(backbone_cfg["embedding_dim"])
    dtype_pref = str(backbone_cfg.get("dtype", "float16_cuda_or_float32_cpu"))

    use_cuda = torch.cuda.is_available()
    if use_cuda:
        cuda_dtype = torch.float32 if dtype_pref == "float32" else torch.float16
        try:
            return _extract_single_backbone_on_device(
                hf_model_id=hf_id,
                hf_revision=hf_rev,
                uids=uids,
                seqs=seqs,
                expected_dim=expected_dim,
                device="cuda",
                torch_dtype=cuda_dtype,
                logger=logger,
            )
        except (torch.cuda.OutOfMemoryError, RuntimeError, ValueError) as exc:
            logger.warning(
                "CUDA extraction fallback to CPU float32 for %s due to: %s", hf_id, exc
            )
            gc.collect()
            if torch.cuda.is_available():
                torch.cuda.empty_cache()

    return _extract_single_backbone_on_device(
        hf_model_id=hf_id,
        hf_revision=hf_rev,
        uids=uids,
        seqs=seqs,
        expected_dim=expected_dim,
        device="cpu",
        torch_dtype=torch.float32,
        logger=logger,
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Extract & cache frozen pLM RBD embeddings for Checkpoint 4.3."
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
        "--backbones",
        nargs="*",
        default=None,
        help="Optional subset of backbone_ids to extract (default: all 5 in config).",
    )
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Reuse already extracted and verified NPZ files if present.",
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint4_3_extract_embeddings.log"),
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    try:
        config = load_benchmark_config(args.config)
        v = str(config["inputs"]["dataset_version"])
        bench_path = Path(config["inputs"]["benchmark_csv"])
        actual_bench_sha = compute_sha256(bench_path)
        if actual_bench_sha != str(config["inputs"]["benchmark_csv_sha256"]):
            raise ValueError(
                f"Benchmark CSV SHA-256 mismatch: disk={actual_bench_sha} vs config={config['inputs']['benchmark_csv_sha256']}"
            )

        with bench_path.open("r", encoding="utf-8", newline="") as f:
            r = csv.DictReader(f)
            if r.fieldnames is None or validate_columns(r.fieldnames, BENCHMARK_DATASET_COLUMNS):
                raise ValueError(f"Invalid benchmark CSV schema: {bench_path}")
            bench_rows = sorted(
                list(r), key=lambda row: str(row["unique_rbd_sequence_id"]).strip()
            )

        uids = [str(row["unique_rbd_sequence_id"]).strip() for row in bench_rows]
        seqs = [str(row["rbd_sequence"]).strip().upper() for row in bench_rows]
        shas = [sequence_sha256(s) for s in seqs]
        uid_to_seq = dict(zip(uids, seqs))

        plm_cfg = config["models"]["checkpoint4_3_plms"]
        pooling = str(plm_cfg["pooling"])
        backbones = list(plm_cfg["backbones"])
        if args.backbones:
            wanted = set(args.backbones)
            backbones = [b for b in backbones if b["backbone_id"] in wanted]
            if len(backbones) != len(wanted):
                raise ValueError(f"Unknown backbone_id(s) requested: {sorted(wanted)}")

        manifest_path = args.embeddings_dir / f"embeddings_manifest_{v}.json"
        if manifest_path.exists() and not args.allow_overwrite and not args.skip_existing:
            raise FileExistsError(
                f"Refusing to overwrite existing manifest without --allow-overwrite: {manifest_path}"
            )

        existing_manifest: dict[str, Any] = {}
        if manifest_path.exists():
            existing_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

        backbone_records: dict[str, Any] = dict(existing_manifest.get("backbones", {}))
        logger.info(
            "Starting Checkpoint 4.3 frozen pLM extraction for %d backbones across %d RBDs "
            "(CUDA=%s, GPU=%s).",
            len(backbones),
            len(uids),
            torch.cuda.is_available(),
            torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU-only",
        )

        for bcfg in backbones:
            bid = str(bcfg["backbone_id"])
            hf_id = str(bcfg["hf_model_id"])
            dim = int(bcfg["embedding_dim"])
            npz_path = args.embeddings_dir / f"{bid}_rbd_{v}.npz"

            if args.skip_existing and npz_path.exists():
                load_verified_embeddings_npz(npz_path, uid_to_seq, expected_dim=dim)
                logger.info("Reused verified existing archive: %s", npz_path)
                if bid in backbone_records:
                    backbone_records[bid]["npz_sha256"] = compute_sha256(npz_path)
                    continue

            mat, meta = extract_backbone_with_safe_fallback(
                backbone_cfg=bcfg,
                uids=uids,
                seqs=seqs,
                logger=logger,
            )
            save_embedding_npz(
                npz_path,
                uids=uids,
                embeddings=mat,
                seq_sha256s=shas,
                backbone_id=bid,
                hf_model_id=hf_id,
                pooling=pooling,
                dtype_runtime=meta["dtype_runtime"],
                device_runtime=meta["device_runtime"],
                allow_overwrite=(args.allow_overwrite or args.skip_existing),
            )
            # Round-trip verification from disk
            load_verified_embeddings_npz(npz_path, uid_to_seq, expected_dim=dim)
            meta["backbone_id"] = bid
            meta["cutoff_group"] = str(bcfg["cutoff_group"])
            meta["published_cutoff"] = str(bcfg["published_cutoff"])
            meta["pooling"] = pooling
            meta["npz_path"] = npz_path.as_posix()
            meta["npz_sha256"] = compute_sha256(npz_path)
            backbone_records[bid] = meta

        manifest = {
            "dataset_version": v,
            "checkpoint": "4.3_plm_embedding_extraction",
            "executed_utc": datetime.now(timezone.utc).isoformat(),
            "benchmark_csv_sha256": actual_bench_sha,
            "config_sha256": compute_sha256(args.config),
            "environment": {
                "python": platform.python_version(),
                "platform": platform.platform(),
                "torch": torch.__version__,
                "transformers": transformers.__version__,
                "cuda_available": torch.cuda.is_available(),
                "gpu_name": torch.cuda.get_device_name(0) if torch.cuda.is_available() else "none",
            },
            "pooling": pooling,
            "n_unique_rbds": len(uids),
            "backbones": dict(sorted(backbone_records.items())),
        }
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        logger.info(
            "Checkpoint 4.3 embedding extraction complete (%d backbones archived in %s).",
            len(backbone_records),
            args.embeddings_dir,
        )
        return 0
    finally:
        _close_file_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
