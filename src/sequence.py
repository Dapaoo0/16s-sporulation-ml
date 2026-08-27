"""Sequence identifier normalization and quality-control measurements."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
import re


ACCESSION_PATTERN = re.compile(r"^([A-Za-z0-9_]+)\.(\d+)\.(\d+)$")
DNA_BASES = ("A", "C", "G", "T")


@dataclass(frozen=True)
class SequenceQC:
    sequence: str
    length: int
    base_counts: dict[str, int]
    ambiguous_count: int
    ambiguous_fraction: float
    other_counts: dict[str, int]


def extract_primary_accession(sequence_id: str) -> str:
    """Extract the accession from the observed accession.version.stop ID."""
    match = ACCESSION_PATTERN.fullmatch(sequence_id)
    if match is None:
        raise ValueError(f"Unexpected sequence identifier format: {sequence_id!r}")
    return match.group(1)


def normalize_sequence(sequence: str) -> str:
    """Uppercase a sequence without hiding ambiguous or unexpected symbols."""
    return str(sequence).upper()


def sequence_qc(sequence: str) -> SequenceQC:
    """Measure canonical bases and all non-ACGT characters."""
    normalized = normalize_sequence(sequence)
    counts = Counter(normalized)
    base_counts = {base: counts.get(base, 0) for base in DNA_BASES}
    other_counts = {
        symbol: count
        for symbol, count in sorted(counts.items())
        if symbol not in DNA_BASES
    }
    ambiguous_count = sum(other_counts.values())
    length = len(normalized)
    ambiguous_fraction = ambiguous_count / length if length else 0.0
    return SequenceQC(
        sequence=normalized,
        length=length,
        base_counts=base_counts,
        ambiguous_count=ambiguous_count,
        ambiguous_fraction=ambiguous_fraction,
        other_counts=other_counts,
    )


def sequence_sha256(sequence: str) -> str:
    """Hash the normalized sequence used by downstream duplicate detection."""
    return sha256(normalize_sequence(sequence).encode("ascii")).hexdigest()
