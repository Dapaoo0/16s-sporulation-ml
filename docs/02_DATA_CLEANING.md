# Data Cleaning

## Overview

The preparation pipeline converts the downloaded sporulation FASTA into a
binary, taxonomy-mapped, quality-controlled table suitable for genus-aware
evaluation. Every transformation is implemented in `src/` and orchestrated by
`scripts/prepare_data.py`; no generated table was edited manually.

## FASTA identifiers and labels

All 46,490 observed sequence identifiers matched the single format
`accession.version.stop`, for example `AB001777.1.1508`. The taxonomy join key
is the accession prefix before the first period (`AB001777`).

Only two raw trait values occurred:

| Raw label | Normalized label | Action | Count |
|---|---:|---|---:|
| `no` | 0 | Keep | 35,401 |
| `yes` | 1 | Keep | 11,089 |

No unknown or ambiguous phenotype token was present in this archive.

## Taxonomy mapping

The 46,490 FASTA records contain 45,895 unique primary accessions. Every record
matched the official SILVA/ENA mapping file, giving a 100% accession mapping
rate.

Some accessions occur more than once in the mapping because multiple
coordinate rows point to the same submitted taxonomy. After coordinate columns
were excluded, all required accessions had one unambiguous combination of
taxonomy path, submitted name, and NCBI taxon ID.

SILVA paths do not provide explicit rank labels at every level. The pipeline
therefore uses a conservative high-confidence genus rule:

- the path must begin with `Bacteria`;
- at least four nonempty path components must be present;
- when a family ending in `-aceae` is present, genus is taken from the next
  component rather than from any later species or species-group component;
- the final component must not be an environmental, uncultured, unclassified,
  unidentified, unknown, metagenome, or candidate-division placeholder;
- group labels and slash-combined taxa are excluded because they are not one
  genus;
- a fallback final component must not have the common order suffix `-ales` or
  family suffix `-aceae`.

This rule retained 42,277 records with a usable bacterial genus and excluded
4,213 records whose deepest path was archaeal, unresolved, or not safely
interpretable as genus. This intentionally favors reliable grouping over
maximal sample retention.

## Sequence quality audit

The audit was computed before sequence filtering.

| Statistic | Length (bases) |
|---|---:|
| Minimum | 59 |
| First quartile | 424 |
| Median | 429 |
| Mean | 424.75 |
| Third quartile | 430 |
| Maximum | 1,886 |

The central distribution is tightly concentrated around 429 bases, while a
small number of sequences are implausibly short or long relative to the
targeted V3-V4 amplicon. The inclusive range 300-600 bases removes only the
clear tails: 101 of the 42,277 genus-resolved records (0.24%). This threshold
was chosen from the observed distribution without using phenotype labels.

Ambiguous symbols were rare. Median ambiguity was zero, the 99th percentile
was 0.00466, and the maximum was 0.01028. The predeclared candidate threshold
of 0.05 therefore removed no record. Ambiguous bases remain visible in the
clean table and their overlapping k-mer windows will be excluded during
feature construction.

Observed non-ACGT IUPAC symbols were `B`, `D`, `H`, `K`, `M`, `N`, `R`, `S`,
`V`, `W`, and `Y`; no gap or unexpected punctuation symbol occurred in the
downloaded FASTA.

## Exact duplicate policy

Sequences were uppercased and grouped by SHA-256 hash.

- An exact sequence with one label and one genus was collapsed to one modeling
  row. The row retains `n_original_records` and the complete list of original
  sequence identifiers.
- A sequence group with conflicting phenotype labels was removed.
- A sequence group mapped to more than one genus was removed because choosing
  one genus would invalidate grouped evaluation.

There were 2,071 duplicate groups. Among them, 156 groups had label conflicts
and 504 had genus conflicts; these categories can overlap. Together the
conflicting groups accounted for 2,191 removed records. Collapsing the
remaining unambiguous groups removed 2,174 redundant records.

## Ordered cleaning flow

| Stage | Records remaining | Removed | Reason |
|---|---:|---:|---|
| Raw sporulation FASTA | 46,490 | - | Starting data |
| Explicit binary labels | 46,490 | 0 | Both observed labels were unambiguous |
| Accession mapped | 46,490 | 0 | All accessions matched official taxonomy |
| High-confidence bacterial genus | 42,277 | 4,213 | Archaeal or unresolved/non-genus taxonomy |
| Sequence QC | 42,176 | 101 | Length outside 300-600 bases |
| Remove conflicting exact-sequence groups | 39,985 | 2,191 | Label or genus conflict |
| Collapse unambiguous duplicates | 37,811 | 2,174 | One observation per exact sequence |

The reconciliation is exact:

```text
42,176 - 2,191 - 2,174 = 37,811
```

## Final cleaned dataset

The generated file is `data/processed/clean_sequences.csv.gz` and is excluded
from Git because it is reproducible from upstream data. It contains 37,811
unique sequence hashes across 1,618 genera:

| Label | Meaning | Records |
|---:|---|---:|
| 0 | Non-sporulating | 28,077 |
| 1 | Sporulating | 9,734 |

Machine-readable filtering evidence is committed as
`results/data_audit.json`.
