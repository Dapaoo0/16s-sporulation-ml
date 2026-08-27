import json

import pandas as pd
import pytest

from src.reporting import (
    load_report_evidence,
    render_readme,
    render_results_markdown,
    validation_delta,
)


CENTRAL_METRICS = [
    "accuracy",
    "balanced_accuracy",
    "precision",
    "recall",
    "f1",
    "roc_auc",
    "average_precision",
]


def write_minimal_result_fixtures(path, omit=None):
    audit = {
        "raw_records": 100,
        "final_records": 80,
        "final_unique_genera": 12,
        "final_class_counts": {"0": 60, "1": 20},
    }
    (path / "data_audit.json").write_text(json.dumps(audit), encoding="utf-8")
    pd.DataFrame(
        {
            "metric": ["n_samples", "n_genera", "positive_fraction"],
            "value": [80, 12, 0.25],
        }
    ).to_csv(path / "dataset_summary.csv", index=False)
    rows = []
    for strategy, base in (("random_cv", 0.80), ("genus_aware_cv", 0.65)):
        for metric in CENTRAL_METRICS:
            if metric == omit:
                continue
            rows.append(
                {
                    "strategy": strategy,
                    "metric": metric,
                    "mean": base,
                    "sd": 0.02,
                    "n_folds": 5,
                }
            )
    pd.DataFrame(rows).to_csv(path / "performance_summary.csv", index=False)
    pd.DataFrame(
        {
            "strategy": ["random_cv", "genus_aware_cv"],
            "fold": [1, 1],
            "roc_auc": [0.80, 0.65],
        }
    ).to_csv(path / "cv_metrics.csv", index=False)
    pd.DataFrame(
        {
            "feature": ["AAAA", "TTTT"],
            "coefficient": [1.2, -0.8],
            "absolute_coefficient": [1.2, 0.8],
            "direction": ["sporulating", "non-sporulating"],
        }
    ).to_csv(path / "model_coefficients.csv", index=False)


def test_validation_delta_is_random_minus_grouped():
    summary = pd.DataFrame(
        {
            "strategy": ["random_cv", "genus_aware_cv"],
            "metric": ["roc_auc", "roc_auc"],
            "mean": [0.80, 0.65],
        }
    )

    assert validation_delta(summary, "roc_auc") == pytest.approx(0.15)


def test_report_evidence_rejects_missing_required_metric(tmp_path):
    write_minimal_result_fixtures(tmp_path, omit="balanced_accuracy")

    with pytest.raises(ValueError, match="balanced_accuracy"):
        load_report_evidence(tmp_path, dataset_summary_path=tmp_path / "dataset_summary.csv")


def test_rendered_values_come_from_evidence(tmp_path):
    write_minimal_result_fixtures(tmp_path)
    evidence = load_report_evidence(
        tmp_path,
        dataset_summary_path=tmp_path / "dataset_summary.csv",
    )

    rendered = render_results_markdown(evidence)
    readme = render_readme(evidence)

    assert "80 retained sequences" in rendered
    assert "12 resolved genera" in rendered
    assert "0.800" in rendered
    assert "0.650" in rendered
    assert "0.150" in rendered
    assert "AAAA" in rendered
    assert "0.800" in readme
    assert "0.650" in readme
    assert "80 sequences" in readme
