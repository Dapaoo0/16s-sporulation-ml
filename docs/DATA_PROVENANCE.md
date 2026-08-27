# Data Provenance

## Acquisition record

- Download date: 2026-08-27
- Upstream repository: https://github.com/jdonhauser/ampliconTraits
- Upstream commit checked: `973806368a647d64949eeb5352e78b1978757735`
- Machine-readable local manifest: `data/raw/manifest.json` (generated and
  gitignored with the raw data)

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `traitDatabases.tar` | 85,299,200 | `7d878dfeb89698a64da88f66836bc114e9e490f3a8d1a5b2403b419ee2adf5d2` |
| `taxmap_embl-ebi_ena_ssu_ref_138.txt.gz` | 23,073,659 | `ad518cc4206dfef650b61175b67e155a6a809bd23f560e442ab113bc0dd9240d` |
| `taxmap_embl-ebi_ena_ssu_ref_138.txt.gz.md5` | 73 | `2abe8485003d979536f12ad251cba272b58068d0cf202b73c9613e2e0375a1f9` |

The downloaded taxonomy mapping also matches the upstream MD5 value
`abbf9c22e1b718044c49747cb1dead32`.

## Exact URLs

```text
https://erda.ku.dk/archives/f5d4b1d41f74ba3d6f73b212dbb11591/traitDatabases.tar
https://erda.ku.dk/archives/f5d4b1d41f74ba3d6f73b212dbb11591/ampliconTraits/taxmap_embl-ebi_ena_ssu_ref_138.txt.gz
https://erda.ku.dk/archives/f5d4b1d41f74ba3d6f73b212dbb11591/ampliconTraits/taxmap_embl-ebi_ena_ssu_ref_138.txt.gz.md5
```

## Archive inspection

The verified trait archive contains a single member named
`sporulation.fasta.gz`. The downloader validates every archive path, extracts
that member through a gzip stream, and writes the reproducible interim file
`data/interim/sporulation.fasta`. It does not extract arbitrary archive members.

## Licensing

The archive's included `LICENSE.txt` states that its trait sequence databases
are distributed under the Creative Commons Attribution 4.0 license. The
ampliconTraits README states that the supplied taxonomy mapping is also
published under CC BY 4.0. These upstream data are not relicensed under this
repository's MIT code license.

Users of the generated dataset must retain attribution to ampliconTraits,
Madin et al. (2020), and SILVA, link to the applicable license, and indicate
that the data were transformed through parsing, taxonomy mapping, quality
control, and deduplication.

## Reproduction

From the repository root:

```powershell
python scripts/download_data.py
```

Existing files are measured and reused by default. Use `--force` only to
explicitly replace them. The script records byte sizes and SHA-256 hashes after
download and fails if the archive does not contain exactly one recognized
sporulation FASTA member.

