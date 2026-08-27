"""Build normalized 4-mer features and descriptive PCA figures."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
import yaml

from _bootstrap import ROOT
from src.features import build_kmer_matrix
from src.visualization import plot_pca_by_genus, plot_pca_by_phenotype


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "config/config.yaml")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    config = yaml.safe_load(args.config.read_text(encoding="utf-8"))
    paths = config["paths"]
    random_state = config["project"]["random_state"]
    k = config["sequence"]["primary_k"]
    frame = pd.read_csv(
        ROOT / paths["processed_dir"] / "clean_sequences.csv.gz"
    )

    matrix = build_kmer_matrix(
        frame["sample_id"].astype(str).tolist(),
        frame["sequence"].astype(str).tolist(),
        k=k,
    )
    expected_features = 4**k
    if matrix.values.shape != (len(frame), expected_features):
        raise RuntimeError(
            f"Unexpected feature shape: {matrix.values.shape}; expected "
            f"({len(frame)}, {expected_features})"
        )
    if not np.isfinite(matrix.values).all():
        raise RuntimeError("Feature matrix contains NaN or infinite values")
    row_sums = matrix.values.sum(axis=1)
    if np.any(row_sums == 0):
        bad = matrix.sample_ids[row_sums == 0][:10].tolist()
        raise RuntimeError(f"Samples have no valid k-mer windows: {bad}")
    if not np.allclose(row_sums, 1.0, atol=1e-6):
        raise RuntimeError("Normalized k-mer rows do not sum to one")

    interim_dir = ROOT / paths["interim_dir"]
    results_dir = ROOT / paths["results_dir"]
    figures_dir = ROOT / paths["figures_dir"]
    np.savez_compressed(
        interim_dir / f"kmer{k}_features.npz",
        values=matrix.values,
        sample_ids=matrix.sample_ids,
        feature_names=matrix.feature_names,
    )

    pca_pipeline = make_pipeline(
        StandardScaler(),
        PCA(n_components=2, svd_solver="randomized", random_state=random_state),
    )
    coordinates = pca_pipeline.fit_transform(matrix.values)
    pca = pca_pipeline.named_steps["pca"]
    explained = pca.explained_variance_ratio_
    plot_pca_by_phenotype(
        coordinates,
        frame["label"].to_numpy(),
        explained,
        figures_dir / "05_pca_by_phenotype.png",
    )
    plot_pca_by_genus(
        coordinates,
        frame["genus"].astype(str).to_numpy(),
        explained,
        figures_dir / "06_pca_by_genus.png",
        top_n=10,
    )

    summary = {
        "n_samples": int(matrix.values.shape[0]),
        "k": k,
        "n_features": int(matrix.values.shape[1]),
        "feature_order": "lexicographic A,C,G,T",
        "ambiguous_window_policy": "skip windows containing non-ACGT symbols",
        "strand_policy": "plus-orientation k-mers from upstream aligned amplicons",
        "matrix_dtype": str(matrix.values.dtype),
        "row_sum_minimum": float(row_sums.min()),
        "row_sum_maximum": float(row_sums.max()),
        "pca_explained_variance_ratio": [float(value) for value in explained],
    }
    (results_dir / "feature_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"Feature matrix: {matrix.values.shape}")
    print(f"PCA explained variance: PC1={explained[0]:.2%}, PC2={explained[1]:.2%}")
    print(f"Features: {(interim_dir / f'kmer{k}_features.npz').relative_to(ROOT)}")


if __name__ == "__main__":
    main()
