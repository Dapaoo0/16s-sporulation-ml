import json
from pathlib import Path
import subprocess
import sys

import pytest

from src.provenance import (
    DownloadRecord,
    download_file,
    find_sporulation_member,
    sha256_file,
    validate_archive_member,
    write_manifest,
)


def test_sha256_file_matches_known_digest(tmp_path):
    """A changed hashing implementation must not accept a wrong digest."""
    path = tmp_path / "example.bin"
    path.write_bytes(b"abc")

    assert sha256_file(path) == (
        "ba7816bf8f01cfea414140de5dae2223"
        "b00361a396177a9cb410ff61f20015ad"
    )


def test_validate_archive_member_rejects_parent_escape(tmp_path):
    """Archive members must not be able to write outside the destination."""
    with pytest.raises(ValueError, match="escapes destination"):
        validate_archive_member("../outside.txt", tmp_path)


def test_validate_archive_member_accepts_nested_relative_path(tmp_path):
    target = validate_archive_member("sporulation/trait.fasta", tmp_path)

    assert target == (tmp_path / "sporulation" / "trait.fasta").resolve()


def test_find_sporulation_member_accepts_gzipped_fasta():
    members = ["motility.fasta.gz", "sporulation.fasta.gz"]

    assert find_sporulation_member(members) == "sporulation.fasta.gz"


def test_manifest_contains_size_hash_url_and_date(tmp_path):
    record = DownloadRecord(
        name="fixture",
        url="https://example.invalid/fixture.bin",
        local_path="data/raw/fixture.bin",
        bytes=3,
        sha256="abc123",
    )
    output = tmp_path / "manifest.json"

    write_manifest([record], output, download_date="2026-08-27")

    manifest = json.loads(output.read_text(encoding="utf-8"))
    assert manifest == {
        "download_date": "2026-08-27",
        "sources": [
            {
                "name": "fixture",
                "url": "https://example.invalid/fixture.bin",
                "local_path": "data/raw/fixture.bin",
                "bytes": 3,
                "sha256": "abc123",
            }
        ],
    }


def test_download_record_can_use_repository_relative_manifest_path(tmp_path):
    destination = tmp_path / "raw" / "source.bin"
    destination.parent.mkdir()
    destination.write_bytes(b"abc")

    record = download_file(
        "https://example.invalid/source.bin",
        destination,
        manifest_path="data/raw/source.bin",
    )

    assert record.local_path == "data/raw/source.bin"


def test_download_script_can_run_from_repository_root():
    """Direct public CLI invocation must resolve the local src package."""
    root = Path(__file__).resolve().parents[1]

    completed = subprocess.run(
        [sys.executable, "scripts/download_data.py", "--help"],
        cwd=root,
        capture_output=True,
        text=True,
        check=False,
    )

    assert completed.returncode == 0, completed.stderr
