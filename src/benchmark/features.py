"""Leakage-free sequence feature extractors and homology baseline models (Phase 4).

Design guarantees:
  1. Per-sequence deterministic descriptors (`compute_aac_dpc_physchem_features`):
     Each row depends ONLY on its own amino-acid sequence (AAC [20] + DPC [400] +
     Biopython ProtParam physicochemical descriptors [10] = 430 features). No corpus
     statistics are ever computed across samples here; scaling occurs strictly inside
     each fold's sklearn Pipeline on `train` indices only.
  2. Fold-safe n-gram vectorizer (`build_kmer_tfidf_pipeline`):
     `TfidfVectorizer(analyzer='char', ngram_range=(3, 3), min_df=2)` is embedded inside
     an sklearn `Pipeline`, guaranteeing vocabulary and IDF weights are learned strictly
     from `X_train` of each fold.
  3. Homology BLOSUM62 baselines (`HomologyBLOSUM62KNN`, `HomologyBLOSUM62SimKernel`):
     Accept ONLY `train_uids` and `y_train` in `fit()`, and query strictly
     `test_uid -> train_uids` global BLOSUM62 identity from `pairwise_identity_v1.1.csv`
     during `predict_proba()`. Zero access to test labels or test-test similarities.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Mapping, Sequence

from Bio.SeqUtils.ProtParam import ProteinAnalysis
import numpy as np
from sklearn.base import BaseEstimator, ClassifierMixin
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline

STANDARD_AA: tuple[str, ...] = tuple("ACDEFGHIKLMNPQRSTVWY")
DIPEPTIDES: tuple[str, ...] = tuple(a + b for a in STANDARD_AA for b in STANDARD_AA)
PHYSCHEM_FEATURE_NAMES: tuple[str, ...] = (
    "seq_length",
    "molecular_weight",
    "aromaticity",
    "instability_index",
    "isoelectric_point",
    "gravy",
    "charge_at_ph7",
    "helix_fraction",
    "turn_fraction",
    "sheet_fraction",
)
AAC_DPC_PHYSCHEM_FEATURE_NAMES: tuple[str, ...] = (
    tuple(f"aac_{a}" for a in STANDARD_AA)
    + tuple(f"dpc_{dp}" for dp in DIPEPTIDES)
    + PHYSCHEM_FEATURE_NAMES
)


def compute_single_sequence_aac_dpc_physchem(sequence: str) -> np.ndarray:
    """Compute 430 strictly per-sequence descriptors (20 AAC + 400 DPC + 10 PhysChem)."""
    seq = sequence.strip().upper()
    if not seq:
        raise ValueError("Cannot compute sequence features on empty sequence.")
    invalid = set(seq) - set(STANDARD_AA)
    if invalid:
        raise ValueError(f"Non-standard amino acid(s) in accepted RBD sequence: {sorted(invalid)}")

    n = float(len(seq))
    # 20 amino-acid composition frequencies
    aac = [seq.count(aa) / n for aa in STANDARD_AA]

    # 400 dipeptide composition frequencies
    n_di = max(len(seq) - 1, 1)
    di_counts: dict[str, int] = {}
    for i in range(len(seq) - 1):
        dp = seq[i : i + 2]
        di_counts[dp] = di_counts.get(dp, 0) + 1
    dpc = [di_counts.get(dp, 0) / float(n_di) for dp in DIPEPTIDES]

    # 10 physicochemical descriptors from Biopython ProtParam
    pa = ProteinAnalysis(seq)
    helix, turn, sheet = pa.secondary_structure_fraction()
    physchem = [
        n,
        float(pa.molecular_weight()),
        float(pa.aromaticity()),
        float(pa.instability_index()),
        float(pa.isoelectric_point()),
        float(pa.gravy()),
        float(pa.charge_at_pH(7.0)),
        float(helix),
        float(turn),
        float(sheet),
    ]
    return np.asarray(aac + dpc + physchem, dtype=np.float64)


def build_aac_dpc_physchem_matrix(
    uid_to_sequence: Mapping[str, str],
) -> dict[str, np.ndarray]:
    """Compute per-sequence 430-D feature vector independently for every UID."""
    return {
        uid: compute_single_sequence_aac_dpc_physchem(seq)
        for uid, seq in sorted(uid_to_sequence.items())
    }


def load_pairwise_identity_lookup(pairwise_csv: Path) -> dict[tuple[str, str], float]:
    """Load symmetric global BLOSUM62 identity lookup from Phase 3 pairwise_identity CSV."""
    lookup: dict[tuple[str, str], float] = {}
    with pairwise_csv.open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            ua = str(row["uid_a"]).strip()
            ub = str(row["uid_b"]).strip()
            pid = float(row["identity_max_len"])
            key = (ua, ub) if ua < ub else (ub, ua)
            lookup[key] = pid
    return lookup


def _lookup_identity(
    lookup: Mapping[tuple[str, str], float], ua: str, ub: str
) -> float:
    if ua == ub:
        return 1.0
    key = (ua, ub) if ua < ub else (ub, ua)
    if key not in lookup:
        raise KeyError(f"Pairwise BLOSUM62 identity missing for pair {key}")
    return float(lookup[key])


class HomologyBLOSUM62KNN(ClassifierMixin, BaseEstimator):
    """Similarity-weighted k-NN baseline operating strictly on test->train BLOSUM62 identity."""

    def __init__(
        self,
        pairwise_lookup: Mapping[tuple[str, str], float],
        n_neighbors: int = 3,
    ) -> None:
        self.pairwise_lookup = pairwise_lookup
        self.n_neighbors = n_neighbors

    def fit(self, X_uids: Sequence[str], y: Sequence[int]) -> "HomologyBLOSUM62KNN":
        uids = [str(u).strip() for u in X_uids]
        yt = np.asarray(y, dtype=np.int64)
        if len(uids) != len(yt) or len(uids) == 0:
            raise ValueError("X_uids and y must be non-empty and of identical length.")
        self.train_uids_ = tuple(uids)
        self.train_y_ = yt.copy()
        self.classes_ = np.array([0, 1], dtype=np.int64)
        return self

    def predict_proba(self, X_uids: Sequence[str]) -> np.ndarray:
        k = min(int(self.n_neighbors), len(self.train_uids_))
        probs = np.zeros((len(X_uids), 2), dtype=np.float64)
        for i, raw_u in enumerate(X_uids):
            u = str(raw_u).strip()
            # Deterministic ranking: highest identity first, tie-break by train UID ascending
            scored = [
                (_lookup_identity(self.pairwise_lookup, u, tu), tu, int(ty))
                for tu, ty in zip(self.train_uids_, self.train_y_)
            ]
            scored.sort(key=lambda item: (-item[0], item[1]))
            top_k = scored[:k]
            weights = np.asarray([max(s, 1e-6) for s, _, _ in top_k], dtype=np.float64)
            labels = np.asarray([lbl for _, _, lbl in top_k], dtype=np.float64)
            p1 = float(np.sum(weights * labels) / np.sum(weights))
            p1 = min(max(p1, 0.0), 1.0)
            probs[i, 1] = p1
            probs[i, 0] = 1.0 - p1
        return probs

    def predict(self, X_uids: Sequence[str]) -> np.ndarray:
        return (self.predict_proba(X_uids)[:, 1] >= 0.5).astype(np.int64)


class HomologyBLOSUM62SimKernel(ClassifierMixin, BaseEstimator):
    """Smooth exponential similarity-kernel transfer baseline over test->train BLOSUM62 identity.

    Computes P(y=1 | u) = sum_{v in train} exp((s(u,v) - s_max) / tau) * y_v / Z,
    producing continuous, tie-free homology transfer probabilities strictly from train_uids_.
    """

    def __init__(
        self,
        pairwise_lookup: Mapping[tuple[str, str], float],
        temperature: float = 0.05,
    ) -> None:
        self.pairwise_lookup = pairwise_lookup
        self.temperature = temperature

    def fit(self, X_uids: Sequence[str], y: Sequence[int]) -> "HomologyBLOSUM62SimKernel":
        uids = [str(u).strip() for u in X_uids]
        yt = np.asarray(y, dtype=np.int64)
        if len(uids) != len(yt) or len(uids) == 0:
            raise ValueError("X_uids and y must be non-empty and of identical length.")
        self.train_uids_ = tuple(uids)
        self.train_y_ = yt.copy()
        self.classes_ = np.array([0, 1], dtype=np.int64)
        return self

    def predict_proba(self, X_uids: Sequence[str]) -> np.ndarray:
        tau = float(self.temperature)
        if tau <= 0.0:
            raise ValueError("temperature must be positive.")
        probs = np.zeros((len(X_uids), 2), dtype=np.float64)
        for i, raw_u in enumerate(X_uids):
            u = str(raw_u).strip()
            sims = np.asarray(
                [_lookup_identity(self.pairwise_lookup, u, tu) for tu in self.train_uids_],
                dtype=np.float64,
            )
            # Numerically stable softmax kernel over train similarities
            shifted = (sims - float(np.max(sims))) / tau
            w = np.exp(shifted)
            p1 = float(np.sum(w * self.train_y_) / np.sum(w))
            p1 = min(max(p1, 0.0), 1.0)
            probs[i, 1] = p1
            probs[i, 0] = 1.0 - p1
        return probs

    def predict(self, X_uids: Sequence[str]) -> np.ndarray:
        return (self.predict_proba(X_uids)[:, 1] >= 0.5).astype(np.int64)


def build_kmer_tfidf_logreg_pipeline(
    *,
    ngram_range: tuple[int, int] = (3, 3),
    min_df: int = 2,
    C: float = 1.0,
    class_weight: str = "balanced",
    random_state: int = 42,
) -> Pipeline:
    """Build a strictly fold-safe character k-mer TF-IDF + L2 LogisticRegression pipeline."""
    return Pipeline(
        steps=[
            (
                "tfidf",
                TfidfVectorizer(
                    analyzer="char",
                    ngram_range=ngram_range,
                    lowercase=False,
                    min_df=min_df,
                    sublinear_tf=True,
                ),
            ),
            (
                "clf",
                LogisticRegression(
                    C=C,
                    class_weight=class_weight,
                    max_iter=2000,
                    solver="lbfgs",
                    random_state=random_state,
                ),
            ),
        ]
    )
