import pandas as pd
import pytest

from src.analysis import dataset_summary, genus_summary


def test_genus_summary_reports_counts_rate_and_purity():
    """A broken grouping must not misstate genus phenotype structure."""
    frame = pd.DataFrame(
        {
            "genus": ["A", "A", "B"],
            "label": [1, 0, 0],
            "sequence_length": [420, 430, 440],
        }
    )

    result = genus_summary(frame).set_index("genus")

    assert result.loc["A", "n_samples"] == 2
    assert result.loc["A", "n_positive"] == 1
    assert result.loc["A", "n_negative"] == 1
    assert result.loc["A", "sporulation_rate"] == pytest.approx(0.5)
    assert result.loc["A", "phenotype_purity"] == "mixed"
    assert result.loc["B", "phenotype_purity"] == "all_negative"


def test_dataset_summary_reconciles_core_counts():
    frame = pd.DataFrame(
        {
            "genus": ["A", "A", "B"],
            "label": [1, 0, 0],
            "sequence_length": [420, 430, 440],
        }
    )

    result = dataset_summary(frame).set_index("metric")["value"]

    assert result["n_samples"] == 3
    assert result["n_positive"] == 1
    assert result["n_negative"] == 2
    assert result["n_genera"] == 2
    assert result["median_sequence_length"] == 430
    assert result["median_samples_per_genus"] == pytest.approx(1.5)
