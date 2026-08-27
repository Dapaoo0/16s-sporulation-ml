# Project Log

## 2026-08-27 — Repository initialization

### What I did

- Defined the core scientific and implementation design.
- Added the reproducible repository layout, dependencies, configuration, and
  root commands.

### What I found

- The repository began empty on the `master` branch.
- Python 3.14.5 is the default interpreter on the development machine.

### Decisions

- Use random seed 42 throughout the analysis.
- Keep raw and large interim biological data out of Git.
- Perform all core analysis through scripts; notebooks are narrative artifacts.

### Outputs

- Project specification and implementation plan.
- Initial directory structure and configuration.

### Next step

- Verify the current upstream ampliconTraits data artifacts and licensing.

## 2026-08-27 — Data acquisition and provenance

### What I did

- Verified the official ampliconTraits repository, current upstream commit,
  ERDA download URLs, archive structure, and included licenses.
- Implemented streamed downloads, SHA-256 manifests, safe archive-member
  validation, and deterministic extraction of the compressed sporulation FASTA.
- Verified the upstream MD5 checksum for the SILVA/ENA taxonomy mapping.

### What I found

- The trait archive uses `sporulation.fasta.gz`, not an uncompressed FASTA.
- The raw FASTA contains 46,490 records with two observed annotations:
  35,401 `no` and 11,089 `yes`.
- Raw sequence lengths range from 59 to 1,886 bases, so length quality control
  must be based on the observed distribution rather than an assumed hard range.

### Decisions

- Select the archive member by its exact recognized filename and stream gzip
  decompression to `data/interim/sporulation.fasta`.
- Use the official accession-to-taxonomy mapping rather than per-record network
  queries.
- Keep manifest paths repository-relative so public artifacts contain no local
  machine paths.

### Outputs

- `scripts/download_data.py`
- `src/provenance.py`
- `data/raw/manifest.json` (generated, gitignored)
- `data/interim/sporulation.fasta` (generated, gitignored)
- `docs/01_DATA_SOURCE.md`
- `docs/DATA_PROVENANCE.md`

### Next step

- Parse the observed FASTA header format and implement tested accession and
  sequence-QC functions.
