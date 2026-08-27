"""Prediction metrics and fold-level evaluation artifacts."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import StratifiedKFold

from src.modeling import build_model, choose_grouped_splits


METRIC_NAMES = (
    "accuracy",
    "balanced_accuracy",
    "precision",
    "recall",
    "f1",
    "roc_auc",
    "average_precision",
)


@dataclass(frozen=True)
class EvaluationResult:
    strategy: str
    n_splits: int
    metrics: pd.DataFrame
    predictions: pd.DataFrame
    assignments: pd.DataFrame


def classification_metrics(
    y_true: Sequence[int],
    y_probability: Sequence[float],
    threshold: float = 0.5,
) -> dict[str, float | int]:
    """Calculate binary metrics and confusion-matrix counts."""
    y_true = np.asarray(y_true, dtype=int)
    probability = np.asarray(y_probability, dtype=float)
    if y_true.shape != probability.shape:
        raise ValueError("Labels and probabilities must have the same shape")
    if set(y_true.tolist()) != {0, 1}:
        raise ValueError("Metric evaluation requires both classes")
    if not np.isfinite(probability).all() or np.any(
        (probability < 0) | (probability > 1)
    ):
        raise ValueError("Probabilities must be finite and between zero and one")
    prediction = (probability >= threshold).astype(int)
    tn, fp, fn, tp = confusion_matrix(y_true, prediction, labels=[0, 1]).ravel()
    return {
        "accuracy": float(accuracy_score(y_true, prediction)),
        "balanced_accuracy": float(balanced_accuracy_score(y_true, prediction)),
        "precision": float(precision_score(y_true, prediction, zero_division=0)),
        "recall": float(recall_score(y_true, prediction, zero_division=0)),
        "f1": float(f1_score(y_true, prediction, zero_division=0)),
        "roc_auc": float(roc_auc_score(y_true, probability)),
        "average_precision": float(average_precision_score(y_true, probability)),
        "tn": int(tn),
        "fp": int(fp),
        "fn": int(fn),
        "tp": int(tp),
    }


def summarize_fold_metrics(
    rows: pd.DataFrame | Sequence[Mapping[str, Any]],
    *,
    metric_names: Sequence[str] = METRIC_NAMES,
) -> pd.DataFrame:
    """Aggregate fold metrics with arithmetic means and sample SDs."""
    frame = pd.DataFrame(rows)
    records: list[dict[str, Any]] = []
    for strategy, subset in frame.groupby("strategy", sort=False):
        record: dict[str, Any] = {
            "strategy": strategy,
            "n_folds": int(len(subset)),
        }
        for metric in metric_names:
            record[f"{metric}_mean"] = float(subset[metric].mean())
            record[f"{metric}_sd"] = float(subset[metric].std(ddof=1))
        records.append(record)
    return pd.DataFrame(records)


def evaluate_cv(
    X: np.ndarray,
    y: np.ndarray,
    sample_ids: np.ndarray,
    groups: np.ndarray,
    strategy: str,
    config: Mapping[str, Any],
) -> EvaluationResult:
    """Generate out-of-fold predictions with a fixed estimator pipeline."""
    X = np.asarray(X)
    y = np.asarray(y, dtype=int)
    sample_ids = np.asarray(sample_ids, dtype=str)
    groups = np.asarray(groups, dtype=str)
    if not (len(X) == len(y) == len(sample_ids) == len(groups)):
        raise ValueError("Evaluation inputs must contain the same number of rows")

    random_state = int(config["project"]["random_state"])
    validation = config["validation"]
    preferred = int(validation["preferred_n_splits"])
    if strategy == "random_cv":
        n_splits = preferred
        splitter = StratifiedKFold(
            n_splits=n_splits,
            shuffle=True,
            random_state=random_state,
        )
        folds = list(splitter.split(X, y))
    elif strategy == "genus_aware_cv":
        n_splits, folds = choose_grouped_splits(
            y,
            groups,
            preferred=preferred,
            minimum=int(validation["minimum_n_splits"]),
            random_state=random_state,
        )
    else:
        raise ValueError(f"Unknown validation strategy: {strategy}")

    metric_rows: list[dict[str, Any]] = []
    prediction_rows: list[pd.DataFrame] = []
    assignment_rows: list[pd.DataFrame] = []
    model_config = config["model"]
    for fold_number, (train, valid) in enumerate(folds, start=1):
        model = build_model(
            C=float(model_config["C"]),
            max_iter=int(model_config["max_iter"]),
            random_state=random_state,
            class_weight=model_config.get("class_weight"),
        )
        model.fit(X[train], y[train])
        probability = model.predict_proba(X[valid])[:, 1]
        metrics = classification_metrics(y[valid], probability)
        metric_rows.append(
            {
                "strategy": strategy,
                "fold": fold_number,
                "n_train": int(len(train)),
                "n_valid": int(len(valid)),
                "n_train_genera": int(len(np.unique(groups[train]))),
                "n_valid_genera": int(len(np.unique(groups[valid]))),
                **metrics,
            }
        )
        prediction_rows.append(
            pd.DataFrame(
                {
                    "strategy": strategy,
                    "fold": fold_number,
                    "sample_id": sample_ids[valid],
                    "genus": groups[valid],
                    "label": y[valid],
                    "probability": probability,
                    "prediction": (probability >= 0.5).astype(int),
                }
            )
        )
        assignment_rows.append(
            pd.DataFrame(
                {
                    "strategy": strategy,
                    "fold": fold_number,
                    "sample_id": sample_ids[valid],
                    "genus": groups[valid],
                    "label": y[valid],
                    "role": "validation",
                }
            )
        )

    predictions = pd.concat(prediction_rows, ignore_index=True)
    if len(predictions) != len(y) or predictions["sample_id"].duplicated().any():
        raise RuntimeError(f"{strategy} did not predict every sample exactly once")
    return EvaluationResult(
        strategy=strategy,
        n_splits=n_splits,
        metrics=pd.DataFrame(metric_rows),
        predictions=predictions,
        assignments=pd.concat(assignment_rows, ignore_index=True),
    )
