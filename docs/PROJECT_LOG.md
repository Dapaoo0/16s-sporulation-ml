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

## 2026-08-28 — Taxonomy mapping and sequence cleaning

### What I did

- Parsed all FASTA records with the observed `accession.version.stop` format.
- Joined accessions to the official SILVA/ENA taxonomy mapping and audited
  duplicate mapping keys.
- Applied conservative bacterial-genus resolution, sequence QC, and explicit
  exact-duplicate policies.
- Generated the cleaned sequence table and machine-readable audit.

### What I found

- All 46,490 sequence records mapped to an official taxonomy accession.
- 42,277 records had a high-confidence bacterial genus under the documented
  conservative rule.
- Raw lengths were centered at 429 bases but ranged from 59 to 1,886 bases.
- Ambiguous symbols were rare and no record exceeded the 0.05 threshold.
- Exact sequences sometimes appeared under conflicting labels or genera, so
  those complete groups could not be used safely for genus-aware modeling.

### Decisions

- Exclude archaeal and unresolved/non-genus taxonomy paths rather than infer a
  genus from submitted species text.
- Retain lengths from 300 through 600 bases, removing 101 clear tail records
  without consulting phenotype labels.
- Remove exact-sequence groups with any label or genus conflict; collapse only
  unambiguous groups while preserving source identifiers.

### Outputs

- `data/processed/clean_sequences.csv.gz` (generated, gitignored)
- `results/data_audit.json`
- `docs/02_DATA_CLEANING.md`

### Next step

- Summarize class, length, and genus structure and generate the four core EDA
  figures that motivate genus-aware validation.

## 2026-08-28 — Exploratory data analysis

### What I did

- Generated machine-readable dataset and genus summaries.
- Created and visually inspected class, sequence-length, top-genus, and
  genus-level sporulation figures.
- Corrected genus extraction after EDA exposed SILVA species-group components
  below the genus level, then regenerated all dependent outputs.

### What I found

- The final dataset contains 37,811 sequences, 1,618 genera, and a 25.74%
  positive-class fraction.
- `Bacillus` contributes 6,037 sequences; the median genus contributes three.
- Only 47 genera contain both phenotypes. The remaining 1,571 genera are
  phenotype-pure in the cleaned data.

### Decisions

- Resolve genus from the component immediately after a `-aceae` family when
  available, preventing species-group labels from being treated as genera.
- Exclude slash-combined and group-level taxonomy labels from grouped modeling.
- Display the 25 largest genera among those with at least ten sequences in the
  sporulation-rate figure; this is a visualization rule only.

### Outputs

- `data/processed/dataset_summary.csv`
- `results/genus_summary.csv`
- `figures/01_class_distribution.png` through
  `figures/04_sporulation_rate_by_genus.png`
- `docs/03_EDA.md`
- Narrative notebooks 01 and 02

### Next step

- Build and validate the deterministic normalized 4-mer matrix and descriptive
  PCA views.

## 2026-08-28 — Feature engineering and descriptive PCA

### What I did

- Built normalized frequencies for all 256 possible DNA 4-mers.
- Verified sample alignment, matrix shape, finite values, and normalized rows.
- Generated phenotype- and genus-colored PCA views of standardized features.

### What I found

- The reproducible feature matrix contains 37,811 rows and 256 `float32`
  columns.
- PC1 and PC2 explain 14.46% and 7.45% of standardized 4-mer variance.
- Several abundant genera form visually compact clusters, whereas the two
  phenotype classes retain substantial overlap in the first two components.

### Decisions

- Count the supplied plus orientation without reverse-complement
  canonicalization because upstream amplicons have a consistent orientation.
- Skip ambiguous windows and normalize by the remaining valid windows.
- Treat PCA as descriptive only; do not use the full-data projection for model
  selection or performance estimation.

### Outputs

- `data/interim/kmer4_features.npz` (generated, gitignored)
- `results/feature_summary.json`
- `figures/05_pca_by_phenotype.png`
- `figures/06_pca_by_genus.png`
- `docs/04_FEATURE_ENGINEERING.md`
- Narrative notebook 03

### Next step

- Compare the same fixed classifier under random and genus-aware validation.

## 2026-08-28 — Model evaluation

### What I did

- Fit a fixed standardized L2 logistic-regression pipeline without tuning.
- Evaluated a stratified random holdout, random five-fold CV, and genus-aware
  five-fold CV.
- Saved fold assignments, out-of-fold probabilities, fold metrics, aggregate
  summaries, full-data coefficients, and three modeling figures.

### What I found

- Random CV achieved ROC-AUC 0.989 ± 0.002 and F1 0.949 ± 0.003.
- Genus-aware CV achieved ROC-AUC 0.941 ± 0.025 and F1 0.760 ± 0.055.
- Five grouped folds were feasible with zero genus overlap and both classes in
  every training and validation partition.
- Whole-genus assignment created meaningful fold size and class-prevalence
  variation, reflected in the grouped fold standard deviations.

### Decisions

- Leave class weights unset because both classes have thousands of samples;
  report balanced accuracy and ranking metrics alongside ordinary metrics.
- Keep identical estimator settings for both cross-validation strategies.
- Fit the full-data model only after evaluation and use it only for descriptive
  coefficient ranking.

### Outputs

- Fold metrics, predictions, assignments, and performance summary under
  `results/`
- `results/model_coefficients.csv`
- `figures/07_roc_random.png` through `figures/09_top_kmers.png`
- `docs/05_MODELING.md`
- Narrative notebooks 04 and 05

### Next step

- Generate the final results narrative, limitations, README, and citation
  metadata directly from saved evidence.

## 2026-08-28 — Public results and repository narrative

### What I did

- Added tested evidence loaders and deterministic Markdown rendering.
- Generated the public results chapter and README from saved audit and model
  tables.
- Documented biological, validation, feature, coverage, and interpretation
  limitations.
- Added citation metadata and separated the MIT code license from upstream data
  terms.

### What I found

- The central ROC-AUC decrease is 0.048 when moving from random to genus-aware
  five-fold CV.
- The F1 decrease is larger at 0.189, showing that fixed-threshold behavior is
  more sensitive to taxonomic separation than rank discrimination.

### Decisions

- Generate numerical README claims from result files and provide a `--check`
  mode that fails if public text becomes stale.
- State conclusions narrowly and describe coefficient rankings as predictive
  associations rather than biological motifs.
- Keep all public repository content in English.

### Outputs

- `docs/06_RESULTS.md`
- `docs/07_LIMITATIONS.md`
- Generated `README.md`
- `CITATION.cff`
- Tested reporting module and command

### Next step

- Run release verification and a clean-environment end-to-end reproduction.

## 2026-08-28 — Release verification and clean reproduction

### What I did

- Added a tested release gate for required artifacts, result schemas, finite
  metrics, grouped-fold integrity, prediction ranges, source hashes, figure
  readability, notebooks, citation metadata, and generated-report consistency.
- Installed all declared dependencies into a new temporary Python 3.14 virtual
  environment outside the repository.
- Re-ran acquisition, preparation, EDA, features, modeling, reporting, tests,
  and release verification in pipeline order.
- Standardized numeric CSV serialization and compared generated table hashes
  between the development and fresh environments.

### Verification evidence

- `python -m pytest -q`: 61 passed.
- `python scripts/verify_release.py`: 8 checks passed.
- The fresh-environment pipeline completed without manual edits.
- All generated result CSV SHA-256 hashes matched exactly between environments.
- All nine figures were visually inspected; labels and legends were readable.
- All five notebooks parsed without error outputs or absolute local paths.
- `git diff --check` reported no whitespace errors.

### Decisions

- Serialize prediction probabilities to eight decimal places so insignificant
  numerical differences between compatible scientific-library builds do not
  create false artifact drift.
- Keep full-precision calculations in memory and use the rounded files only as
  auditable exported predictions.

### Outputs

- `scripts/verify_release.py`
- `tests/test_release_verification.py`
- Reproducible, cross-environment-stable result tables

### Next step

- Publish the reviewed `master` branch and use an English GitHub repository
  description.
