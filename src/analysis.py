"""Dataset and genus-level descriptive summaries."""

from __future__ import annotations

import pandas as pd


def genus_summary(frame: pd.DataFrame) -> pd.DataFrame:
    """Summarize sample counts and phenotype composition by genus."""
    grouped = (
        frame.groupby("genus", sort=True)["label"]
        .agg(n_samples="size", n_positive="sum")
        .reset_index()
    )
    grouped["n_negative"] = grouped["n_samples"] - grouped["n_positive"]
    grouped["sporulation_rate"] = (
        grouped["n_positive"] / grouped["n_samples"]
    )
    grouped["phenotype_purity"] = "mixed"
    grouped.loc[grouped["n_positive"] == 0, "phenotype_purity"] = "all_negative"
    grouped.loc[
        grouped["n_positive"] == grouped["n_samples"], "phenotype_purity"
    ] = "all_positive"
    return grouped[
        [
            "genus",
            "n_samples",
            "n_positive",
            "n_negative",
            "sporulation_rate",
            "phenotype_purity",
        ]
    ]


def dataset_summary(frame: pd.DataFrame) -> pd.DataFrame:
    """Return a machine-readable one-value-per-row dataset summary."""
    genus_counts = frame["genus"].value_counts()
    values = [
        ("n_samples", int(len(frame))),
        ("n_positive", int((frame["label"] == 1).sum())),
        ("n_negative", int((frame["label"] == 0).sum())),
        ("positive_fraction", float(frame["label"].mean())),
        ("n_genera", int(frame["genus"].nunique())),
        ("median_samples_per_genus", float(genus_counts.median())),
        ("largest_genus", str(genus_counts.index[0])),
        ("largest_genus_samples", int(genus_counts.iloc[0])),
        ("minimum_sequence_length", int(frame["sequence_length"].min())),
        ("median_sequence_length", float(frame["sequence_length"].median())),
        ("mean_sequence_length", float(frame["sequence_length"].mean())),
        ("maximum_sequence_length", int(frame["sequence_length"].max())),
    ]
    return pd.DataFrame(values, columns=["metric", "value"])

