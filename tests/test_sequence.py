from hashlib import sha256

import pytest

from src.sequence import (
    extract_primary_accession,
    normalize_sequence,
    sequence_qc,
    sequence_sha256,
)


@pytest.mark.parametrize(
    ("sequence_id", "expected"),
    [
        ("AB001777.1.1508", "AB001777"),
        ("ET632854.1.1312", "ET632854"),
    ],
)
def test_extract_primary_accession_matches_observed_ids(sequence_id, expected):
    """Coordinate/version suffixes must not leak into taxonomy join keys."""
    assert extract_primary_accession(sequence_id) == expected


@pytest.mark.parametrize("sequence_id", ["", "AB001777", "AB001777.x.1508"])
def test_extract_primary_accession_rejects_unobserved_shape(sequence_id):
    with pytest.raises(ValueError, match="identifier"):
        extract_primary_accession(sequence_id)


def test_normalize_sequence_uppercases_without_discarding_characters():
    assert normalize_sequence("acgtn-") == "ACGTN-"


def test_sequence_qc_counts_ambiguity_and_unexpected_characters():
    qc = sequence_qc("acgtn-")

    assert qc.sequence == "ACGTN-"
    assert qc.length == 6
    assert qc.base_counts == {"A": 1, "C": 1, "G": 1, "T": 1}
    assert qc.ambiguous_count == 2
    assert qc.ambiguous_fraction == pytest.approx(2 / 6)
    assert qc.other_counts == {"-": 1, "N": 1}


def test_sequence_qc_handles_empty_sequence_without_division_error():
    qc = sequence_qc("")

    assert qc.length == 0
    assert qc.ambiguous_fraction == 0.0


def test_sequence_sha256_hashes_normalized_sequence():
    expected = sha256(b"ACGT").hexdigest()

    assert sequence_sha256("acgt") == expected
