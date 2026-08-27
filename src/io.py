"""Input/output primitives for trait FASTA files."""

from __future__ import annotations

from pathlib import Path

from Bio import SeqIO
import pandas as pd


def parse_trait_description(description: str) -> tuple[str, str]:
    """Parse the observed `sequence_id;sporulation=value` header format."""
    try:
        sequence_id, annotation = description.split(";", maxsplit=1)
        trait, raw_label = annotation.split("=", maxsplit=1)
    except ValueError as exc:
        raise ValueError(f"Invalid trait FASTA header: {description}") from exc
    if not sequence_id or trait != "sporulation" or not raw_label:
        raise ValueError(
            "Expected a nonempty sequence identifier and sporulation label in "
            f"header: {description}"
        )
    return sequence_id, raw_label


def read_trait_fasta(path: Path) -> pd.DataFrame:
    """Read an ampliconTraits FASTA into an explicit record table."""
    rows = []
    for record in SeqIO.parse(Path(path), "fasta"):
        sequence_id, raw_label = parse_trait_description(record.description)
        rows.append(
            {
                "sequence_id": sequence_id,
                "description": record.description,
                "sequence": str(record.seq),
                "raw_label": raw_label,
            }
        )
    return pd.DataFrame(
        rows,
        columns=["sequence_id", "description", "sequence", "raw_label"],
    )

