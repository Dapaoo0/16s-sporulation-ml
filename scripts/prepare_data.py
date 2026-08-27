"""Prepare taxonomy-mapped, quality-controlled, deduplicated sequences."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import yaml

from _bootstrap import ROOT
from src.preparation import prepare_dataset


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "config/config.yaml")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    config = yaml.safe_load(args.config.read_text(encoding="utf-8"))
    sequence_config = config["sequence"]
    paths = config["paths"]

    clean, audit = prepare_dataset(
        fasta_path=ROOT / paths["interim_dir"] / "sporulation.fasta",
        taxonomy_path=(
            ROOT
            / paths["raw_dir"]
            / config["sources"]["silva_taxonomy_mapping"]["filename"]
        ),
        label_map=config["labels"]["sporulation"],
        min_length=sequence_config["min_length"],
        max_length=sequence_config["max_length"],
        max_ambiguous_fraction=sequence_config["max_ambiguous_fraction"],
    )
    if audit["taxonomy_accession_mapping_rate"] < 0.8:
        raise RuntimeError(
            "Taxonomy accession mapping rate is below the 80% investigation "
            f"trigger: {audit['taxonomy_accession_mapping_rate']:.2%}"
        )

    processed_dir = ROOT / paths["processed_dir"]
    results_dir = ROOT / paths["results_dir"]
    processed_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    clean_path = processed_dir / "clean_sequences.csv.gz"
    audit_path = results_dir / "data_audit.json"
    clean.to_csv(clean_path, index=False, compression="gzip")
    audit_path.write_text(
        json.dumps(audit, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    print(f"Raw records: {audit['raw_records']:,}")
    print(
        "Accession mapping rate: "
        f"{audit['taxonomy_accession_mapping_rate']:.2%}"
    )
    print(f"Genus-resolved records: {audit['genus_resolved_records']:,}")
    print(f"Final records: {audit['final_records']:,}")
    print(f"Final genera: {audit['final_unique_genera']:,}")
    print(f"Clean dataset: {clean_path.relative_to(ROOT)}")
    print(f"Audit: {audit_path.relative_to(ROOT)}")


if __name__ == "__main__":
    main()

