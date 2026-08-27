"""Train the fixed classifier and compare random with genus-aware validation."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split
import yaml

from _bootstrap import ROOT
from src.evaluation import METRIC_NAMES, classification_metrics, evaluate_cv
from src.modeling import build_model
from src.visualization import (
    plot_random_holdout_roc,
    plot_top_kmer_coefficients,
    plot_validation_comparison,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "config/config.yaml")
    return parser.parse_args()


def metric_rows(
    strategy: str,
    metrics: dict[str, float | int],
    *,
    n_folds: int = 1,
) -> list[dict[str, float | int | str]]:
    return [
        {
            "strategy": strategy,
            "metric": metric,
            "mean": float(metrics[metric]),
            "sd": np.nan,
            "n_folds": n_folds,
        }
        for metric in METRIC_NAMES
    ]


def cv_summary_rows(metrics: pd.DataFrame) -> list[dict[str, float | int | str]]:
    records: list[dict[str, float | int | str]] = []
    for strategy, subset in metrics.groupby("strategy", sort=False):
        for metric in METRIC_NAMES:
            records.append(
                {
                    "strategy": strategy,
                    "metric": metric,
                    "mean": float(subset[metric].mean()),
                    "sd": float(subset[metric].std(ddof=1)),
                    "n_folds": int(len(subset)),
                }
            )
    return records


def main() -> None:
    args = parse_args()
    config = yaml.safe_load(args.config.read_text(encoding="utf-8"))
    paths = config["paths"]
    random_state = int(config["project"]["random_state"])
    processed_dir = ROOT / paths["processed_dir"]
    interim_dir = ROOT / paths["interim_dir"]
    results_dir = ROOT / paths["results_dir"]
    figures_dir = ROOT / paths["figures_dir"]

    frame = pd.read_csv(processed_dir / "clean_sequences.csv.gz")
    k = int(config["sequence"]["primary_k"])
    archive = np.load(interim_dir / f"kmer{k}_features.npz")
    X = archive["values"]
    sample_ids = archive["sample_ids"].astype(str)
    feature_names = archive["feature_names"].astype(str)
    expected_ids = frame["sample_id"].astype(str).to_numpy()
    if not np.array_equal(sample_ids, expected_ids):
        raise RuntimeError("Feature sample IDs do not match the cleaned data order")
    if X.shape != (len(frame), len(feature_names)) or not np.isfinite(X).all():
        raise RuntimeError("Feature matrix shape or values are invalid")

    y = frame["label"].to_numpy(dtype=int)
    groups = frame["genus"].astype(str).to_numpy()
    model_config = config["model"]
    model_args = {
        "C": float(model_config["C"]),
        "max_iter": int(model_config["max_iter"]),
        "random_state": random_state,
        "class_weight": model_config.get("class_weight"),
    }

    train, holdout = train_test_split(
        np.arange(len(y)),
        test_size=0.20,
        stratify=y,
        random_state=random_state,
    )
    holdout_model = build_model(**model_args)
    holdout_model.fit(X[train], y[train])
    holdout_probability = holdout_model.predict_proba(X[holdout])[:, 1]
    holdout_metrics = classification_metrics(y[holdout], holdout_probability)
    holdout_predictions = pd.DataFrame(
        {
            "sample_id": sample_ids[holdout],
            "genus": groups[holdout],
            "label": y[holdout],
            "probability": holdout_probability,
            "prediction": (holdout_probability >= 0.5).astype(int),
        }
    ).sort_values("sample_id")
    holdout_predictions.to_csv(
        results_dir / "predictions_random_holdout.csv",
        index=False,
        float_format="%.8f",
    )

    random_cv = evaluate_cv(
        X, y, sample_ids, groups, strategy="random_cv", config=config
    )
    genus_cv = evaluate_cv(
        X, y, sample_ids, groups, strategy="genus_aware_cv", config=config
    )
    fold_assignments = pd.concat(
        [random_cv.assignments, genus_cv.assignments], ignore_index=True
    )
    fold_assignments.to_csv(results_dir / "fold_assignments.csv", index=False)
    random_cv.predictions.to_csv(
        results_dir / "oof_predictions_random_cv.csv",
        index=False,
        float_format="%.8f",
    )
    genus_cv.predictions.to_csv(
        results_dir / "oof_predictions_group_cv.csv",
        index=False,
        float_format="%.8f",
    )
    cv_metrics = pd.concat([random_cv.metrics, genus_cv.metrics], ignore_index=True)
    cv_metrics.to_csv(
        results_dir / "cv_metrics.csv", index=False, float_format="%.12g"
    )

    majority_probability = np.zeros(len(holdout), dtype=float)
    baseline_metrics = classification_metrics(y[holdout], majority_probability)
    summary = pd.DataFrame(
        metric_rows("majority_baseline", baseline_metrics)
        + metric_rows("random_holdout", holdout_metrics)
        + cv_summary_rows(cv_metrics)
    )
    summary.to_csv(
        results_dir / "performance_summary.csv", index=False, float_format="%.12g"
    )

    final_model = build_model(**model_args)
    final_model.fit(X, y)
    coefficient_values = final_model.named_steps["classifier"].coef_[0]
    coefficients = pd.DataFrame(
        {
            "feature": feature_names,
            "coefficient": coefficient_values,
            "absolute_coefficient": np.abs(coefficient_values),
            "direction": np.where(
                coefficient_values >= 0,
                "sporulating",
                "non-sporulating",
            ),
        }
    ).sort_values("coefficient")
    coefficients.to_csv(
        results_dir / "model_coefficients.csv", index=False, float_format="%.10g"
    )

    plot_random_holdout_roc(
        y[holdout],
        holdout_probability,
        float(holdout_metrics["roc_auc"]),
        figures_dir / "07_roc_random.png",
    )
    plot_validation_comparison(summary, figures_dir / "08_validation_comparison.png")
    plot_top_kmer_coefficients(
        coefficients,
        figures_dir / "09_top_kmers.png",
    )

    print(f"Random CV folds: {random_cv.n_splits}")
    print(f"Genus-aware CV folds: {genus_cv.n_splits}")
    for strategy in ("random_cv", "genus_aware_cv"):
        row = summary[
            (summary["strategy"] == strategy) & (summary["metric"] == "roc_auc")
        ].iloc[0]
        print(f"{strategy} ROC-AUC: {row['mean']:.3f} +/- {row['sd']:.3f}")


if __name__ == "__main__":
    main()
