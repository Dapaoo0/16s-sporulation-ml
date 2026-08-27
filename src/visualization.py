"""Consistent static figures for the project report."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_curve


COLORS = {0: "#4C78A8", 1: "#E45756"}


def _save(fig: plt.Figure, output: Path) -> None:
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(output, dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_class_distribution(frame: pd.DataFrame, output: Path) -> None:
    counts = frame["label"].value_counts().reindex([0, 1], fill_value=0)
    fig, ax = plt.subplots(figsize=(6.4, 4.5))
    bars = ax.bar(
        ["Non-sporulating", "Sporulating"],
        counts.values,
        color=[COLORS[0], COLORS[1]],
    )
    ax.bar_label(bars, labels=[f"{value:,}" for value in counts.values])
    ax.set_title("Class Distribution After Cleaning")
    ax.set_ylabel("Sequences")
    ax.set_ylim(0, counts.max() * 1.13)
    _save(fig, output)


def plot_sequence_lengths(frame: pd.DataFrame, output: Path) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    ax.hist(frame["sequence_length"], bins=50, color="#59A14F", edgecolor="white")
    ax.axvline(
        frame["sequence_length"].median(),
        color="#333333",
        linestyle="--",
        label=f"Median = {frame['sequence_length'].median():.0f}",
    )
    ax.set_title("16S V3-V4 Sequence Length Distribution")
    ax.set_xlabel("Sequence length (bases)")
    ax.set_ylabel("Sequences")
    ax.legend(frameon=False)
    _save(fig, output)


def plot_top_genera(
    frame: pd.DataFrame,
    output: Path,
    *,
    top_n: int = 20,
) -> None:
    counts = frame["genus"].value_counts().head(top_n).sort_values()
    fig, ax = plt.subplots(figsize=(8.0, 7.0))
    ax.barh(counts.index, counts.values, color="#4C78A8")
    ax.set_title(f"Top {len(counts)} Genera by Retained Sequence Count")
    ax.set_xlabel("Sequences")
    ax.set_ylabel("Genus")
    _save(fig, output)


def plot_sporulation_rate_by_genus(
    genera: pd.DataFrame,
    output: Path,
    *,
    minimum_samples: int = 10,
    top_n: int = 25,
) -> None:
    eligible = genera[genera["n_samples"] >= minimum_samples]
    displayed = (
        eligible.nlargest(top_n, "n_samples")
        .sort_values("sporulation_rate")
        .copy()
    )
    fig, ax = plt.subplots(figsize=(8.0, 8.0))
    colors = [
        COLORS[1] if rate >= 0.5 else COLORS[0]
        for rate in displayed["sporulation_rate"]
    ]
    ax.barh(displayed["genus"], displayed["sporulation_rate"], color=colors)
    ax.set_title(
        "Sporulation Rate Among Highly Represented Genera\n"
        f"(top {len(displayed)} by sample count; n >= {minimum_samples})"
    )
    ax.set_xlabel("Sporulating fraction")
    ax.set_ylabel("Genus")
    ax.set_xlim(0, 1)
    _save(fig, output)


def plot_pca_by_phenotype(
    coordinates: np.ndarray,
    labels: np.ndarray,
    explained_variance: np.ndarray,
    output: Path,
) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 5.5))
    names = {0: "Non-sporulating", 1: "Sporulating"}
    for label in (0, 1):
        mask = labels == label
        ax.scatter(
            coordinates[mask, 0],
            coordinates[mask, 1],
            s=8,
            alpha=0.25,
            color=COLORS[label],
            label=names[label],
            rasterized=True,
        )
    ax.set_title("PCA of Normalized 4-mer Composition by Phenotype")
    ax.set_xlabel(f"PC1 ({explained_variance[0]:.1%} variance)")
    ax.set_ylabel(f"PC2 ({explained_variance[1]:.1%} variance)")
    ax.legend(frameon=False, markerscale=2)
    _save(fig, output)


def plot_pca_by_genus(
    coordinates: np.ndarray,
    genera: np.ndarray,
    explained_variance: np.ndarray,
    output: Path,
    *,
    top_n: int = 10,
) -> None:
    counts = pd.Series(genera).value_counts()
    top = counts.head(top_n).index.tolist()
    fig, ax = plt.subplots(figsize=(8.0, 6.2))
    other = ~np.isin(genera, top)
    ax.scatter(
        coordinates[other, 0],
        coordinates[other, 1],
        s=7,
        alpha=0.10,
        color="#B8B8B8",
        label="Other genera",
        rasterized=True,
    )
    palette = plt.get_cmap("tab10")
    for index, genus in enumerate(top):
        mask = genera == genus
        ax.scatter(
            coordinates[mask, 0],
            coordinates[mask, 1],
            s=9,
            alpha=0.35,
            color=palette(index),
            label=genus,
            rasterized=True,
        )
    ax.set_title("PCA of Normalized 4-mer Composition by Genus")
    ax.set_xlabel(f"PC1 ({explained_variance[0]:.1%} variance)")
    ax.set_ylabel(f"PC2 ({explained_variance[1]:.1%} variance)")
    ax.legend(
        frameon=False,
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        markerscale=2,
    )
    _save(fig, output)


def plot_random_holdout_roc(
    labels: np.ndarray,
    probabilities: np.ndarray,
    roc_auc: float,
    output: Path,
) -> None:
    false_positive_rate, true_positive_rate, _ = roc_curve(labels, probabilities)
    fig, ax = plt.subplots(figsize=(6.0, 5.2))
    ax.plot(
        false_positive_rate,
        true_positive_rate,
        color="#4C78A8",
        linewidth=2.2,
        label=f"Logistic regression (AUC = {roc_auc:.3f})",
    )
    ax.plot([0, 1], [0, 1], color="#777777", linestyle="--", label="Chance")
    ax.set_title("ROC Curve on the Random 20% Holdout")
    ax.set_xlabel("False-positive rate")
    ax.set_ylabel("True-positive rate")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.01)
    ax.legend(frameon=False, loc="lower right")
    _save(fig, output)


def plot_validation_comparison(summary: pd.DataFrame, output: Path) -> None:
    metrics = ["balanced_accuracy", "f1", "roc_auc", "average_precision"]
    labels = ["Balanced\naccuracy", "F1", "ROC-AUC", "Average\nprecision"]
    strategies = [
        ("random_cv", "Random CV", "#4C78A8"),
        ("genus_aware_cv", "Genus-aware CV", "#E45756"),
    ]
    x = np.arange(len(metrics))
    width = 0.36
    fig, ax = plt.subplots(figsize=(8.0, 5.2))
    for offset, (strategy, name, color) in zip((-0.5, 0.5), strategies):
        subset = summary[summary["strategy"] == strategy].set_index("metric")
        means = [subset.loc[metric, "mean"] for metric in metrics]
        errors = [subset.loc[metric, "sd"] for metric in metrics]
        bars = ax.bar(
            x + offset * width,
            means,
            width,
            yerr=errors,
            capsize=4,
            color=color,
            label=name,
        )
        ax.bar_label(bars, labels=[f"{value:.3f}" for value in means], padding=5)
    ax.set_title("Validation Performance Depends on Taxonomic Separation")
    ax.set_ylabel("Mean fold score")
    ax.set_xticks(x, labels)
    ax.set_ylim(0, 1.08)
    ax.legend(
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.14),
        ncol=2,
    )
    _save(fig, output)


def plot_top_kmer_coefficients(
    coefficients: pd.DataFrame,
    output: Path,
    *,
    top_each_direction: int = 12,
) -> None:
    negative = coefficients.nsmallest(top_each_direction, "coefficient")
    positive = coefficients.nlargest(top_each_direction, "coefficient")
    displayed = pd.concat([negative, positive]).sort_values("coefficient")
    colors = ["#4C78A8" if value < 0 else "#E45756" for value in displayed["coefficient"]]
    fig, ax = plt.subplots(figsize=(7.2, 7.5))
    ax.barh(displayed["feature"], displayed["coefficient"], color=colors)
    ax.axvline(0, color="#555555", linewidth=0.8)
    ax.set_title("Largest Standardized 4-mer Coefficients")
    ax.set_xlabel("Logistic-regression coefficient")
    ax.set_ylabel("4-mer")
    _save(fig, output)
