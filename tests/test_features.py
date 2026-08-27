import numpy as np
import pytest

from src.features import (
    all_kmers,
    build_kmer_matrix,
    kmer_counts,
    kmer_frequencies,
)


def test_all_kmers_k4_has_deterministic_256_feature_order():
    """Feature columns must not change order across runs or samples."""
    kmers = all_kmers(4)

    assert len(kmers) == 256
    assert kmers[:4] == ("AAAA", "AAAC", "AAAG", "AAAT")
    assert kmers[-1] == "TTTT"


@pytest.mark.parametrize("k", [0, -1])
def test_all_kmers_rejects_nonpositive_k(k):
    with pytest.raises(ValueError, match="positive"):
        all_kmers(k)


def test_kmer_counts_matches_hand_derived_windows():
    names = all_kmers(2)
    counts = dict(zip(names, kmer_counts("ACGTA", 2), strict=True))

    assert counts["AC"] == 1
    assert counts["CG"] == 1
    assert counts["GT"] == 1
    assert counts["TA"] == 1
    assert sum(counts.values()) == 4


def test_kmer_frequencies_use_only_valid_windows():
    names = all_kmers(2)
    frequencies = kmer_frequencies("AACNAA", 2)
    values = dict(zip(names, frequencies, strict=True))

    assert frequencies.sum() == pytest.approx(1.0)
    assert values["AA"] == pytest.approx(2 / 3)
    assert values["AC"] == pytest.approx(1 / 3)


def test_kmer_frequencies_returns_zero_when_no_window_is_valid():
    frequencies = kmer_frequencies("NNN", 2)

    assert np.array_equal(frequencies, np.zeros(16))


def test_build_kmer_matrix_preserves_sample_alignment():
    matrix = build_kmer_matrix(["s2", "s1"], ["AAAA", "TTTT"], k=4)

    assert matrix.sample_ids.tolist() == ["s2", "s1"]
    assert matrix.feature_names.tolist()[:2] == ["AAAA", "AAAC"]
    assert matrix.values.shape == (2, 256)
    assert matrix.values[0, 0] == pytest.approx(1.0)
    assert matrix.values[1, -1] == pytest.approx(1.0)


def test_build_kmer_matrix_rejects_misaligned_inputs():
    with pytest.raises(ValueError, match="same number"):
        build_kmer_matrix(["s1"], ["AAAA", "TTTT"], k=4)
