"""Download and provenance utilities for immutable upstream artifacts."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from datetime import date
from hashlib import sha256
import json
from pathlib import Path
from pathlib import PurePosixPath
from typing import Sequence

import requests


@dataclass(frozen=True)
class DownloadRecord:
    """Auditable metadata for one downloaded source file."""

    name: str
    url: str
    local_path: str
    bytes: int
    sha256: str


def sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    """Return the lowercase SHA-256 digest of a file without loading it fully."""
    digest = sha256()
    with Path(path).open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def validate_archive_member(name: str, destination: Path) -> Path:
    """Resolve an archive member and reject absolute or escaping paths."""
    root = Path(destination).resolve()
    member = (root / name).resolve()
    try:
        member.relative_to(root)
    except ValueError as exc:
        raise ValueError(f"Archive member escapes destination: {name}") from exc
    return member


def find_sporulation_member(names: Sequence[str]) -> str:
    """Return the unique sporulation FASTA member, compressed or plain."""
    candidates = []
    for name in names:
        filename = PurePosixPath(name).name.lower()
        if filename in {
            "sporulation.fasta",
            "sporulation.fa",
            "sporulation.fna",
            "sporulation.fasta.gz",
            "sporulation.fa.gz",
            "sporulation.fna.gz",
        }:
            candidates.append(name)
    if len(candidates) != 1:
        raise ValueError(
            "Expected exactly one sporulation FASTA member; "
            f"found {len(candidates)}: {candidates}"
        )
    return candidates[0]


def download_file(
    url: str,
    destination: Path,
    *,
    name: str | None = None,
    manifest_path: str | None = None,
    force: bool = False,
    timeout: tuple[int, int] = (30, 300),
) -> DownloadRecord:
    """Download a URL atomically and return its measured provenance record."""
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and not force:
        return _record_for_file(
            name or destination.name,
            url,
            destination,
            manifest_path=manifest_path,
        )

    temporary = destination.with_name(f"{destination.name}.part")
    temporary.unlink(missing_ok=True)
    try:
        with requests.get(url, stream=True, timeout=timeout) as response:
            response.raise_for_status()
            with temporary.open("wb") as handle:
                for chunk in response.iter_content(chunk_size=1024 * 1024):
                    if chunk:
                        handle.write(chunk)
        temporary.replace(destination)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise
    return _record_for_file(
        name or destination.name,
        url,
        destination,
        manifest_path=manifest_path,
    )


def _record_for_file(
    name: str,
    url: str,
    path: Path,
    *,
    manifest_path: str | None = None,
) -> DownloadRecord:
    return DownloadRecord(
        name=name,
        url=url,
        local_path=manifest_path or path.as_posix(),
        bytes=path.stat().st_size,
        sha256=sha256_file(path),
    )


def write_manifest(
    records: Sequence[DownloadRecord],
    path: Path,
    *,
    download_date: str | None = None,
) -> None:
    """Write deterministic, UTF-8 JSON provenance metadata."""
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "download_date": download_date or date.today().isoformat(),
        "sources": [asdict(record) for record in records],
    }
    output.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
