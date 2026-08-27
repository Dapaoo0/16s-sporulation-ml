# 16S Sporulation Core Project Design

## Purpose

Build a reproducible bioinformatics and machine-learning portfolio project that tests whether normalized 16S rRNA V3-V4 sequence composition predicts bacterial sporulation, and how conventional random validation differs from validation that holds out entire genera.

The core deliverable is a local Git repository ready to publish after review. It must contain executable data and analysis scripts, reusable source modules, automated tests, generated metrics and figures, chronological documentation, and a README populated only with computed results.

All public-facing GitHub content must be written in English, including the README, documentation, notebook narrative, figure labels, citation metadata, and repository description.

## Scientific Question

Can 16S rRNA sequence composition predict bacterial sporulation capability, and how much does estimated performance change when bacterial genera are kept separate between training and validation data?

The project must distinguish three claims:

1. Random validation estimates prediction when related taxa may occur in both training and validation data.
2. Genus-aware validation estimates generalization to genera absent from training.
3. Neither experiment identifies causal sporulation genes or motifs because 16S is a taxonomic marker rather than the sporulation machinery.

Genus-aware validation is a taxonomy-aware proxy for reducing phylogenetic leakage. It must not be described as a full phylogenetic-tree benchmark.

## Scope

The core version includes:

- verified public ampliconTraits sporulation sequences and official taxonomy mapping artifacts;
- machine-readable provenance with URLs, download date, byte sizes, and SHA-256 checksums;
- deterministic FASTA parsing, label normalization, accession normalization, taxonomy mapping, sequence QC, and duplicate handling;
- dataset audit and biologically motivated EDA;
- normalized 4-mer frequency features with a fixed 256-column order;
- descriptive PCA plots;
- a majority-class baseline and Logistic Regression classifier;
- an explanatory random holdout, ordinary stratified cross-validation, and genus-aware stratified group cross-validation;
- auditable fold assignments, predictions, metrics, figures, and model coefficients;
- sequential notebooks and documentation;
- unit tests for critical sequence, taxonomy, feature, and split behavior;
- reproduction commands that do not require manually running notebooks.

The core version excludes deep learning, transformers, tree reconstruction, taxonomy-only modeling, k-mer sensitivity experiments, dashboards, deployment, and large multi-model comparisons.

## Data Source and Provenance

The primary source is the prebuilt ampliconTraits trait-sequence database. The implementation must verify the current upstream repository, archive URLs, file names, format, license, required citations, and repository revision before encoding them in the project.

The acquisition workflow will:

1. download only verified upstream artifacts;
2. avoid re-downloading existing files unless explicitly forced;
3. stream downloads to disk rather than loading large archives into memory;
4. record the final URL, local path, byte size, SHA-256 checksum, and acquisition date in `data/raw/manifest.json`;
5. inspect archive members safely and reject paths that escape the intended extraction directory;
6. record the exact sporulation FASTA member and the taxonomy mapping artifact used.

Raw and large interim data will be gitignored. Upstream biological data will retain its original licensing terms and will not be relicensed under the repository's code license.

## Repository Architecture

The repository will use the following boundaries:

- `config/config.yaml`: reproducibility parameters and declared input locations.
- `scripts/`: thin command-line entry points for download, preparation, feature construction, evaluation, and report generation.
- `src/io.py`: FASTA and tabular input/output primitives.
- `src/provenance.py`: streaming downloads, hashing, manifests, and safe archive inspection.
- `src/sequence.py`: sequence normalization, QC statistics, hashing, and accession parsing.
- `src/taxonomy.py`: mapping-file schema resolution, taxonomy-path parsing, and genus extraction.
- `src/features.py`: deterministic k-mer enumeration and frequency matrices.
- `src/modeling.py`: model pipeline construction and validation orchestration.
- `src/evaluation.py`: metrics, fold audits, predictions, and aggregate summaries.
- `src/visualization.py`: consistent, file-based figures.
- `notebooks/`: narrative analyses that call reusable source functions rather than redefining them.
- `tests/`: behavior-focused automated tests.
- `results/`, `figures/`, and `docs/`: generated evidence and human-readable interpretation.

Scripts must be runnable from the repository root. Sample identifiers must remain explicit whenever arrays or matrices are saved so row order cannot silently diverge from labels or genera.

## Configuration

The default configuration will use:

- Python 3.11 or newer;
- random seed `42`;
- primary k-mer size `4`;
- Logistic Regression with L2 regularization, `C=1.0`, and `max_iter=5000`;
- five cross-validation folds when biologically and statistically feasible;
- `genus` as the grouped-validation column;
- an initial ambiguous-base threshold candidate of `0.05`, finalized only after inspecting the observed distribution.

Data-dependent thresholds, label mappings, taxonomy columns, and identifier formats must be derived from inspected files rather than assumed from examples in the project guide.

## Data Flow

### Acquisition

`scripts/download_data.py` creates required directories, fetches verified artifacts, records checksums and sizes, and supports an explicit `--force` option. It must never silently overwrite a valid existing download.

### Parsing and normalization

The sporulation FASTA is parsed into records containing the original sequence identifier, primary accession, raw label, and sequence. Before normalization, the pipeline records all observed raw labels and representative identifiers. A documented explicit mapping retains only clearly positive and clearly negative labels.

### Taxonomy mapping

The pipeline inspects the official mapping-file schema and joins using a deterministic accession rule validated against representative real identifiers. It reports total records, successful mappings, mapping rate, missing genera, duplicate mapping keys, and ambiguous mappings. A mapping rate below 80 percent is an investigation trigger, not an automatic filtering rule.

Genus extraction treats blank levels and clear placeholders such as uncultured or unidentified consistently. It does not invent a genus from uncertain species text.

### Quality control and duplicates

The pipeline records an audit before filtering, including sequence lengths, base characters, ambiguous fractions, gaps, and unexpected symbols. Length and ambiguity distributions are inspected before final thresholds are applied.

Exact sequences are grouped by SHA-256 hash:

- identical sequence and identical label records collapse to one modeling observation while retaining source identifiers and source-record count;
- identical sequence groups with conflicting labels are excluded from modeling and counted;
- identical sequences mapped to different genera trigger investigation and a documented resolution.

The cleaned output is `data/processed/clean_sequences.csv.gz`, and every filtering stage is recorded in `results/data_audit.json`.

### EDA

EDA reports class balance, sequence length distribution, genus representation, sporulation rate by sufficiently represented genus, and genus phenotype purity. Charts must answer specific biological or modeling questions and be generated by code.

### Feature engineering

The primary representation is normalized 4-mer frequency over the alphabet A, C, G, and T. Windows containing other symbols are skipped. Frequencies are divided by the number of valid windows, and all samples use the same lexicographically ordered 256-feature schema.

The implementation must verify sequence orientation from upstream documentation or observed metadata. Ordinary k-mers are used when orientation is consistent; canonical reverse-complement k-mers are introduced only if evidence shows orientation is mixed.

### Modeling and evaluation

The primary estimator is an sklearn pipeline:

`StandardScaler -> LogisticRegression`

Scaling is fit only inside each training split. Class weighting is used only if observed imbalance justifies it, and the same estimator settings must be used in both main cross-validation strategies.

Evaluation consists of:

1. majority-class baseline;
2. stratified 80/20 random holdout for an intuitive example;
3. five-fold `StratifiedKFold` with shuffle and seed 42;
4. five-fold `StratifiedGroupKFold` with genus groups, shuffle, and seed 42.

Before fitting every grouped fold, runtime assertions confirm zero genus overlap and both classes in training and validation. If five grouped folds are infeasible, the pipeline tries four and then three, recording the selected count and reason. It must not accept a single-class validation fold.

Metrics include accuracy, balanced accuracy, precision, recall, F1, ROC-AUC, average precision when meaningful, and confusion-matrix counts. Fold-level results and out-of-fold predictions are saved before aggregate summaries are generated.

After evaluation is finalized, the agreed model may be fit to the full cleaned dataset solely to rank standardized 4-mer coefficients. Coefficients are predictive associations, not causal motifs.

## Outputs

The core run produces at least:

- `results/data_audit.json`;
- `results/cv_metrics.csv`;
- `results/performance_summary.csv`;
- `results/fold_assignments.csv`;
- `results/model_coefficients.csv`;
- holdout and cross-validation prediction files;
- `data/processed/dataset_summary.csv`;
- nine core figures covering distributions, PCA, random ROC, validation comparison, and top coefficients;
- `docs/01_DATA_SOURCE.md` through `docs/07_LIMITATIONS.md`;
- `docs/DATA_PROVENANCE.md` and `docs/PROJECT_LOG.md`;
- five sequential narrative notebooks;
- a README whose numerical statements are generated from actual outputs.

## Error Handling and Stop Conditions

Commands fail with a nonzero exit status and an actionable message when inputs are absent, schemas are incompatible, labels cannot be parsed, or feature/sample alignment fails.

The workflow stops for investigation when:

- sporulation labels cannot be resolved reliably;
- taxonomy mapping is unexpectedly poor;
- duplicate conflicts are extensive or unexplained;
- only one modeling class remains;
- too few genera remain for a valid grouped evaluation;
- no three-to-five-fold grouped split contains both classes in every fold;
- a feature matrix contains NaN or infinite values;
- any grouped fold contains overlapping genera;
- documentation metrics disagree with generated result tables.

Each stop condition and resolution is recorded in `docs/PROJECT_LOG.md` before work continues.

## Testing Strategy

Behavioral code is developed test-first. The test suite covers:

- representative real accession formats and malformed inputs;
- uppercase conversion, character counts, ambiguity fractions, and sequence hashing;
- taxonomy-path parsing, placeholder handling, and missing genus behavior;
- complete deterministic k-mer enumeration;
- known k-mer counts and normalized frequencies;
- exclusion of ambiguous windows and zero-valid-window behavior;
- 256-feature output for k=4 and explicit sample alignment;
- duplicate conflict policy;
- grouped-fold zero-overlap assertions and invalid single-class fold rejection;
- manifest checksums and safe archive-member validation.

Integration checks run the pipeline against small committed fixtures. Full biological downloads are not required for the unit-test suite.

## Documentation and Reproducibility

The executable scripts are the authoritative workflow; notebooks explain and visualize the same generated artifacts. A user must not need to edit a CSV or execute notebook cells manually to reproduce the core results.

Documentation is updated in execution order. Numerical conclusions are written only after their corresponding result files exist. The final reproduction check uses a fresh virtual environment or clean clone to install dependencies, run tests, acquire data, prepare records, build features, evaluate models, regenerate outputs, and confirm README values match result tables.

## Delivery Checkpoints

Implementation proceeds through independently verifiable checkpoints:

1. repository foundation and provenance design;
2. verified data acquisition and archive inspection;
3. parsing, taxonomy mapping, QC, and deduplication;
4. EDA and cleaned-dataset audit;
5. tested 4-mer features and PCA;
6. baselines and random evaluation;
7. genus-aware evaluation and split audit;
8. coefficient interpretation, figures, and sequential docs;
9. fresh-environment reproduction and README finalization.

No later checkpoint may conceal a failed earlier quality gate.
