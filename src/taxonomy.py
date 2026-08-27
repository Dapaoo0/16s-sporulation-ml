"""Taxonomy mapping and conservative genus extraction."""

from __future__ import annotations

from pathlib import Path
from typing import AbstractSet

import pandas as pd


TAXONOMY_COLUMNS = [
    "primaryAccession",
    "submitted_path",
    "submitted_name",
    "ncbi_taxonid",
]
INVALID_TAXON_TERMS = (
    "environmental",
    "uncultured",
    "unclassified",
    "unidentified",
    "unknown",
    "metagenome",
    "candidate division",
)


def extract_genus(taxonomy_path: str | None) -> str | None:
    """Return a high-confidence bacterial genus from an unranked SILVA path."""
    if not taxonomy_path or not isinstance(taxonomy_path, str):
        return None
    parts = [part.strip() for part in taxonomy_path.split(";") if part.strip()]
    if len(parts) < 4 or parts[0] != "Bacteria":
        return None
    candidate = parts[-1]
    lowered = candidate.lower()
    if any(term in lowered for term in INVALID_TAXON_TERMS):
        return None
    if lowered.endswith("ales") or lowered.endswith("aceae"):
        return None
    return candidate


def load_taxonomy_mapping(
    path: Path,
    *,
    required_accessions: AbstractSet[str] | None = None,
) -> pd.DataFrame:
    """Load and validate one taxonomy row per required primary accession."""
    mapping = pd.read_csv(
        Path(path),
        sep="\t",
        usecols=TAXONOMY_COLUMNS,
        dtype=str,
    )
    if required_accessions is not None:
        mapping = mapping[mapping["primaryAccession"].isin(required_accessions)]
    mapping = mapping.drop_duplicates(TAXONOMY_COLUMNS)

    conflicts = mapping[mapping.duplicated("primaryAccession", keep=False)]
    if not conflicts.empty:
        accessions = sorted(conflicts["primaryAccession"].unique())
        raise ValueError(
            "Required accessions have conflicting taxonomy mappings: "
            f"{accessions[:10]}"
        )

    mapping = mapping.sort_values("primaryAccession").reset_index(drop=True)
    mapping["genus"] = mapping["submitted_path"].map(extract_genus)
    return mapping

