import numpy as np
import pytest
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

from src.modeling import (
    assert_valid_group_fold,
    build_model,
    choose_grouped_splits,
)


def test_build_model_keeps_scaling_inside_pipeline():
    model = build_model(C=1.0, max_iter=5000, random_state=42, class_weight=None)

    assert list(model.named_steps) == ["scaler", "classifier"]
    assert isinstance(model.named_steps["scaler"], StandardScaler)
    assert isinstance(model.named_steps["classifier"], LogisticRegression)
    assert model.named_steps["classifier"].C == 1.0
    assert model.named_steps["classifier"].class_weight is None


def test_assert_valid_group_fold_rejects_genus_overlap():
    with pytest.raises(ValueError, match="genus overlap"):
        assert_valid_group_fold(
            y_train=np.array([0, 1]),
            y_valid=np.array([0, 1]),
            groups_train=np.array(["A", "B"]),
            groups_valid=np.array(["B", "C"]),
        )


def test_assert_valid_group_fold_rejects_single_class_validation():
    with pytest.raises(ValueError, match="both classes"):
        assert_valid_group_fold(
            y_train=np.array([0, 1]),
            y_valid=np.array([1, 1]),
            groups_train=np.array(["A", "B"]),
            groups_valid=np.array(["C", "D"]),
        )


def test_assert_valid_group_fold_rejects_single_class_training():
    with pytest.raises(ValueError, match="both classes"):
        assert_valid_group_fold(
            y_train=np.array([0, 0]),
            y_valid=np.array([0, 1]),
            groups_train=np.array(["A", "B"]),
            groups_valid=np.array(["C", "D"]),
        )


def test_choose_grouped_splits_returns_disjoint_valid_folds():
    y = np.array([0, 0, 1, 1] * 5)
    groups = np.repeat(np.array(["A", "B", "C", "D", "E"]), 4)

    n_splits, folds = choose_grouped_splits(
        y,
        groups,
        preferred=5,
        minimum=3,
        random_state=42,
    )

    assert n_splits == 5
    assert len(folds) == 5
    for train, valid in folds:
        assert set(groups[train]).isdisjoint(groups[valid])
        assert set(y[train]) == {0, 1}
        assert set(y[valid]) == {0, 1}


def test_choose_grouped_splits_rejects_infeasible_layout():
    y = np.array([0, 0, 1, 1])
    groups = np.array(["A", "A", "B", "B"])

    with pytest.raises(ValueError, match="No valid grouped split"):
        choose_grouped_splits(
            y,
            groups,
            preferred=5,
            minimum=3,
            random_state=42,
        )
