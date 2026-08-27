"""Leakage-controlled model construction and validation splits."""

from __future__ import annotations

from typing import Sequence

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


def build_model(
    C: float,
    max_iter: int,
    random_state: int,
    class_weight: str | None,
) -> Pipeline:
    """Return the fixed scaler and L2 logistic-regression pipeline."""
    return Pipeline(
        steps=[
            ("scaler", StandardScaler()),
            (
                "classifier",
                LogisticRegression(
                    C=C,
                    solver="lbfgs",
                    max_iter=max_iter,
                    random_state=random_state,
                    class_weight=class_weight,
                ),
            ),
        ]
    )


def assert_valid_group_fold(
    y_train: Sequence[int],
    y_valid: Sequence[int],
    groups_train: Sequence[str],
    groups_valid: Sequence[str],
) -> None:
    """Reject grouped folds with taxonomy overlap or a missing class."""
    overlap = set(groups_train).intersection(groups_valid)
    if overlap:
        preview = ", ".join(sorted(str(value) for value in overlap)[:5])
        raise ValueError(f"Grouped fold has genus overlap: {preview}")
    if set(np.asarray(y_train).tolist()) != {0, 1}:
        raise ValueError("Grouped training fold must contain both classes")
    if set(np.asarray(y_valid).tolist()) != {0, 1}:
        raise ValueError("Grouped validation fold must contain both classes")


def choose_grouped_splits(
    y: np.ndarray,
    groups: np.ndarray,
    preferred: int,
    minimum: int,
    random_state: int,
) -> tuple[int, list[tuple[np.ndarray, np.ndarray]]]:
    """Choose the largest feasible stratified genus-disjoint split layout."""
    y = np.asarray(y)
    groups = np.asarray(groups)
    if len(y) != len(groups):
        raise ValueError("y and groups must contain the same number of rows")
    if preferred < minimum or minimum < 2:
        raise ValueError("Split bounds must satisfy preferred >= minimum >= 2")

    failures: list[str] = []
    for n_splits in range(preferred, minimum - 1, -1):
        if len(np.unique(groups)) < n_splits:
            failures.append(f"{n_splits} folds: fewer groups than folds")
            continue
        splitter = StratifiedGroupKFold(
            n_splits=n_splits,
            shuffle=True,
            random_state=random_state,
        )
        try:
            folds = list(splitter.split(np.zeros(len(y)), y, groups))
            for train, valid in folds:
                assert_valid_group_fold(
                    y[train],
                    y[valid],
                    groups[train],
                    groups[valid],
                )
        except ValueError as exc:
            failures.append(f"{n_splits} folds: {exc}")
            continue
        return n_splits, folds

    detail = "; ".join(failures)
    raise ValueError(f"No valid grouped split from {preferred} to {minimum}: {detail}")
