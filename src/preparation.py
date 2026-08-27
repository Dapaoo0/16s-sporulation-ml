"""Label normalization and exact-sequence duplicate policies."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

import pandas as pd

from src.io import read_trait_fasta
from src.sequence import extract_primary_accession, sequence_qc, sequence_sha256
from src.taxonomy import load_taxonomy_mapping


@dataclass(frozen=True)
class DuplicateAudit:
    duplicate_groups: int
    conflicting_label_groups: int
    conflicting_genus_groups: int
    removed_conflicting_records: int
    collapsed_records: int


def normalize_labels(
    frame: pd.DataFrame,
    label_map: Mapping[str, int],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Keep only explicitly mapped labels and return an action/count audit."""
    counts = frame["raw_label"].value_counts(dropna=False)
    audit_rows = []
    for raw_label, count in counts.items():
        normalized = label_map.get(raw_label)
        audit_rows.append(
            {
                "raw_label": raw_label,
                "normalized_label": normalized,
                "action": "keep" if normalized is not None else "drop",
                "count": int(count),
            }
        )
    kept = frame[frame["raw_label"].isin(label_map)].copy()
    kept["label"] = kept["raw_label"].map(label_map).astype(int)
    return kept, pd.DataFrame(audit_rows)


def deduplicate_sequences(
    frame: pd.DataFrame,
) -> tuple[pd.DataFrame, DuplicateAudit]:
    """Collapse unambiguous exact sequences and remove conflicting groups."""
    retained_rows = []
    duplicate_groups = 0
    label_conflicts = 0
    genus_conflicts = 0
    removed_conflicting_records = 0
    collapsed_records = 0

    for _, group in frame.groupby("sequence_hash", sort=True):
        ordered = group.sort_values("sequence_id")
        size = len(ordered)
        if size > 1:
            duplicate_groups += 1
        has_label_conflict = ordered["label"].nunique(dropna=False) > 1
        has_genus_conflict = ordered["genus"].nunique(dropna=False) > 1
        if has_label_conflict:
            label_conflicts += 1
        if has_genus_conflict:
            genus_conflicts += 1
        if has_label_conflict or has_genus_conflict:
            removed_conflicting_records += size
            continue

        representative = ordered.iloc[0].copy()
        representative["n_original_records"] = size
        representative["original_sequence_ids"] = "|".join(
            ordered["sequence_id"].astype(str)
        )
        retained_rows.append(representative)
        collapsed_records += size - 1

    clean = pd.DataFrame(retained_rows)
    if not clean.empty:
        clean = clean.sort_values("sequence_hash").reset_index(drop=True)
    audit = DuplicateAudit(
        duplicate_groups=duplicate_groups,
        conflicting_label_groups=label_conflicts,
        conflicting_genus_groups=genus_conflicts,
        removed_conflicting_records=removed_conflicting_records,
        collapsed_records=collapsed_records,
    )
    return clean, audit


def prepare_dataset(
    *,
    fasta_path: Path,
    taxonomy_path: Path,
    label_map: Mapping[str, int],
    min_length: int,
    max_length: int,
    max_ambiguous_fraction: float,
) -> tuple[pd.DataFrame, dict[str, object]]:
    """Build the cleaned modeling table and a reconciled filtering audit."""
    raw = read_trait_fasta(fasta_path)
    raw["primary_accession"] = raw["sequence_id"].map(
        extract_primary_accession
    )
    labeled, label_audit = normalize_labels(raw, label_map)

    required = set(labeled["primary_accession"])
    taxonomy = load_taxonomy_mapping(
        taxonomy_path,
        required_accessions=required,
    ).rename(columns={"primaryAccession": "primary_accession"})
    mapped_accessions = set(taxonomy["primary_accession"])
    labeled_mapped_count = int(
        labeled["primary_accession"].isin(mapped_accessions).sum()
    )
    merged = labeled.merge(taxonomy, on="primary_accession", how="left")
    qc_values = merged["sequence"].map(sequence_qc)
    merged["sequence"] = qc_values.map(lambda value: value.sequence)
    merged["sequence_length"] = qc_values.map(lambda value: value.length)
    merged["ambiguous_fraction"] = qc_values.map(
        lambda value: value.ambiguous_fraction
    )
    merged["unexpected_characters"] = qc_values.map(
        lambda value: "".join(value.other_counts)
    )
    merged["sequence_hash"] = merged["sequence"].map(sequence_sha256)
    genus_resolved = merged[merged["genus"].notna()].copy()

    quality_mask = (
        genus_resolved["sequence_length"].between(min_length, max_length)
        & (
            genus_resolved["ambiguous_fraction"]
            <= max_ambiguous_fraction
        )
    )
    quality = genus_resolved[quality_mask].copy()
    clean, duplicate_audit = deduplicate_sequences(quality)
    if clean.empty:
        raise ValueError("No records remain after preparation")
    if clean["label"].nunique() != 2:
        raise ValueError("Prepared dataset must contain both binary classes")

    clean["sample_id"] = "seq_" + clean["sequence_hash"].str[:16]
    if not clean["sample_id"].is_unique:
        raise ValueError("Truncated sequence hashes produced duplicate sample IDs")
    clean = clean.rename(columns={"submitted_name": "species_or_name"})
    columns = [
        "sample_id",
        "sequence_id",
        "primary_accession",
        "genus",
        "species_or_name",
        "sequence",
        "label",
        "raw_label",
        "sequence_length",
        "ambiguous_fraction",
        "unexpected_characters",
        "sequence_hash",
        "n_original_records",
        "original_sequence_ids",
    ]
    clean = clean[columns].sort_values("sample_id").reset_index(drop=True)

    lengths = merged["sequence_length"]
    ambiguous = merged["ambiguous_fraction"]
    character_counts: Counter[str] = Counter()
    for qc in qc_values:
        character_counts.update(qc.sequence)

    audit: dict[str, object] = {
        "raw_records": int(len(raw)),
        "raw_unique_accessions": int(raw["primary_accession"].nunique()),
        "raw_labels": label_audit.to_dict(orient="records"),
        "binary_label_records": int(len(labeled)),
        "taxonomy_accession_mapped_records": labeled_mapped_count,
        "taxonomy_accession_mapping_rate": (
            labeled_mapped_count / len(labeled) if len(labeled) else 0.0
        ),
        "genus_resolved_records": int(len(genus_resolved)),
        "taxonomy_mapping_rows": int(len(taxonomy)),
        "sequence_length_summary": {
            "minimum": int(lengths.min()),
            "q1": float(lengths.quantile(0.25)),
            "median": float(lengths.median()),
            "mean": float(lengths.mean()),
            "q3": float(lengths.quantile(0.75)),
            "maximum": int(lengths.max()),
        },
        "ambiguous_fraction_summary": {
            "minimum": float(ambiguous.min()),
            "median": float(ambiguous.median()),
            "q95": float(ambiguous.quantile(0.95)),
            "q99": float(ambiguous.quantile(0.99)),
            "maximum": float(ambiguous.max()),
        },
        "character_counts": dict(sorted(character_counts.items())),
        "records_outside_length_range": int(
            (~genus_resolved["sequence_length"].between(min_length, max_length)).sum()
        ),
        "records_above_ambiguous_threshold": int(
            (
                genus_resolved["ambiguous_fraction"]
                > max_ambiguous_fraction
            ).sum()
        ),
        "sequence_qc_records": int(len(quality)),
        "sequence_length_minimum": min_length,
        "sequence_length_maximum": max_length,
        "max_ambiguous_fraction": max_ambiguous_fraction,
        "duplicate_groups": duplicate_audit.duplicate_groups,
        "conflicting_label_groups": duplicate_audit.conflicting_label_groups,
        "conflicting_genus_groups": duplicate_audit.conflicting_genus_groups,
        "removed_conflicting_records": (
            duplicate_audit.removed_conflicting_records
        ),
        "collapsed_duplicate_records": duplicate_audit.collapsed_records,
        "final_records": int(len(clean)),
        "final_unique_genera": int(clean["genus"].nunique()),
        "final_class_counts": {
            str(label): int(count)
            for label, count in clean["label"].value_counts().sort_index().items()
        },
    }
    return clean, audit
