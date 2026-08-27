"""Generate cleaned-dataset summaries and core exploratory figures."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import yaml

from _bootstrap import ROOT
from src.analysis import dataset_summary, genus_summary
from src.visualization import (
    plot_class_distribution,
    plot_sequence_lengths,
    plot_sporulation_rate_by_genus,
    plot_top_genera,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "config/config.yaml")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    config = yaml.safe_load(args.config.read_text(encoding="utf-8"))
    paths = config["paths"]
    processed_dir = ROOT / paths["processed_dir"]
    results_dir = ROOT / paths["results_dir"]
    figures_dir = ROOT / paths["figures_dir"]
    frame = pd.read_csv(processed_dir / "clean_sequences.csv.gz")

    summary = dataset_summary(frame)
    genera = genus_summary(frame)
    summary.to_csv(processed_dir / "dataset_summary.csv", index=False)
    genera.to_csv(results_dir / "genus_summary.csv", index=False)

    plot_class_distribution(frame, figures_dir / "01_class_distribution.png")
    plot_sequence_lengths(
        frame,
        figures_dir / "02_sequence_length_distribution.png",
    )
    plot_top_genera(frame, figures_dir / "03_top_genera.png", top_n=20)
    plot_sporulation_rate_by_genus(
        genera,
        figures_dir / "04_sporulation_rate_by_genus.png",
        minimum_samples=10,
        top_n=25,
    )

    values = summary.set_index("metric")["value"]
    print(f"Clean samples: {int(values['n_samples']):,}")
    print(f"Unique genera: {int(values['n_genera']):,}")
    print(f"Positive fraction: {float(values['positive_fraction']):.2%}")
    print(f"Summary: {(processed_dir / 'dataset_summary.csv').relative_to(ROOT)}")
    print(f"Figures: {figures_dir.relative_to(ROOT)} / 01-04")


if __name__ == "__main__":
    main()
