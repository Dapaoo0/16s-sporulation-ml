"""Deterministic, alignment-free k-mer feature construction."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from typing import Sequence

import numpy as np


@dataclass(frozen=True)
class FeatureMatrix:
    sample_ids: np.ndarray
    feature_names: np.ndarray
    values: np.ndarray


@lru_cache(maxsize=None)
def all_kmers(k: int) -> tuple[str, ...]:
    """Enumerate A/C/G/T k-mers in stable lexicographic order."""
    if k <= 0:
        raise ValueError("k must be positive")
    return tuple("".join(symbols) for symbols in product("ACGT", repeat=k))


def kmer_counts(sequence: str, k: int) -> np.ndarray:
    """Count only windows composed entirely of A/C/G/T."""
    names = all_kmers(k)
    positions = {name: index for index, name in enumerate(names)}
    counts = np.zeros(len(names), dtype=np.int32)
    normalized = str(sequence).upper()
    for start in range(max(0, len(normalized) - k + 1)):
        window = normalized[start : start + k]
        index = positions.get(window)
        if index is not None:
            counts[index] += 1
    return counts


def kmer_frequencies(sequence: str, k: int) -> np.ndarray:
    """Normalize k-mer counts by the number of valid windows."""
    counts = kmer_counts(sequence, k)
    valid_windows = int(counts.sum())
    if valid_windows == 0:
        return np.zeros(len(counts), dtype=np.float32)
    return (counts / valid_windows).astype(np.float32)


def build_kmer_matrix(
    sample_ids: Sequence[str],
    sequences: Sequence[str],
    *,
    k: int,
) -> FeatureMatrix:
    """Build a row-aligned normalized k-mer matrix."""
    if len(sample_ids) != len(sequences):
        raise ValueError("sample_ids and sequences must have the same number of rows")
    names = np.asarray(all_kmers(k), dtype=f"U{k}")
    values = np.empty((len(sequences), len(names)), dtype=np.float32)
    for row, sequence in enumerate(sequences):
        values[row] = kmer_frequencies(sequence, k)
    return FeatureMatrix(
        sample_ids=np.asarray(sample_ids, dtype=str),
        feature_names=names,
        values=values,
    )
