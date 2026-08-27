"""Download verified ampliconTraits inputs and inspect the trait archive."""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
import shutil
import tarfile

import yaml

from _bootstrap import ROOT
from src.provenance import (
    download_file,
    find_sporulation_member,
    validate_archive_member,
    write_manifest,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "config/config.yaml")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    config = yaml.safe_load(args.config.read_text(encoding="utf-8"))
    raw_dir = ROOT / config["paths"]["raw_dir"]
    interim_dir = ROOT / config["paths"]["interim_dir"]
    records = []
    downloaded: dict[str, Path] = {}

    for source_name, source in config["sources"].items():
        destination = raw_dir / source["filename"]
        print(f"Acquiring {source_name}: {destination}")
        records.append(
            download_file(
                source["url"],
                destination,
                name=source_name,
                manifest_path=destination.relative_to(ROOT).as_posix(),
                force=args.force,
            )
        )
        downloaded[source_name] = destination

    archive = downloaded["trait_databases"]
    with tarfile.open(archive, mode="r") as handle:
        members = [member for member in handle.getmembers() if member.isfile()]
        for member in members:
            validate_archive_member(member.name, interim_dir)
        selected_name = find_sporulation_member([member.name for member in members])
        selected = next(member for member in members if member.name == selected_name)
        output = interim_dir / "sporulation.fasta"
        output.parent.mkdir(parents=True, exist_ok=True)
        extracted = handle.extractfile(selected)
        if extracted is None:
            raise RuntimeError(f"Could not read archive member {selected.name}")
        with extracted, output.open("wb") as destination:
            if selected.name.lower().endswith(".gz"):
                with gzip.GzipFile(fileobj=extracted) as decompressed:
                    shutil.copyfileobj(decompressed, destination, 1024 * 1024)
            else:
                shutil.copyfileobj(extracted, destination, 1024 * 1024)

    write_manifest(records, raw_dir / "manifest.json")
    print(f"Sporulation FASTA member: {selected.name}")
    print(f"Extracted to: {output.relative_to(ROOT)}")
    print(f"Manifest: {(raw_dir / 'manifest.json').relative_to(ROOT)}")


if __name__ == "__main__":
    main()
