import numpy as np
import pytest

from src.evaluation import classification_metrics, summarize_fold_metrics


def test_classification_metrics_matches_known_binary_case():
    metrics = classification_metrics(
        np.array([0, 0, 1, 1]),
        np.array([0.1, 0.8, 0.7, 0.9]),
    )

    assert metrics["accuracy"] == pytest.approx(0.75)
    assert metrics["balanced_accuracy"] == pytest.approx(0.75)
    assert metrics["precision"] == pytest.approx(2 / 3)
    assert metrics["recall"] == pytest.approx(1.0)
    assert metrics["f1"] == pytest.approx(0.8)
    assert metrics["roc_auc"] == pytest.approx(0.75)
    assert metrics["tn"] == 1
    assert metrics["fp"] == 1
    assert metrics["fn"] == 0
    assert metrics["tp"] == 2


def test_classification_metrics_rejects_single_class_truth():
    with pytest.raises(ValueError, match="both classes"):
        classification_metrics(np.array([1, 1]), np.array([0.6, 0.8]))


def test_classification_metrics_rejects_invalid_probability():
    with pytest.raises(ValueError, match="between zero and one"):
        classification_metrics(np.array([0, 1]), np.array([0.2, 1.1]))


def test_summarize_fold_metrics_uses_sample_standard_deviation():
    rows = [
        {"strategy": "random_cv", "fold": 1, "roc_auc": 0.8, "f1": 0.6},
        {"strategy": "random_cv", "fold": 2, "roc_auc": 1.0, "f1": 0.8},
    ]

    summary = summarize_fold_metrics(rows, metric_names=["roc_auc", "f1"])

    assert summary.loc[0, "strategy"] == "random_cv"
    assert summary.loc[0, "n_folds"] == 2
    assert summary.loc[0, "roc_auc_mean"] == pytest.approx(0.9)
    assert summary.loc[0, "roc_auc_sd"] == pytest.approx(2**0.5 / 10)
    assert summary.loc[0, "f1_mean"] == pytest.approx(0.7)
