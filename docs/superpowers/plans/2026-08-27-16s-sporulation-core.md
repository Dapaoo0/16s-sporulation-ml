# 16S Sporulation Core Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build and execute a reproducible pipeline that acquires public ampliconTraits sporulation data, cleans and maps the sequences to genera, extracts normalized 4-mer features, and compares ordinary with genus-aware Logistic Regression validation.

**Architecture:** Thin command-line scripts orchestrate small, tested modules under `src/`. Raw and interim biological data remain reproducible and gitignored; audit tables, model metrics, figures, and chronological documentation carry the evidence used by the README.

**Tech Stack:** Python 3.11+, pandas, NumPy, Biopython, scikit-learn, SciPy, matplotlib, PyYAML, requests, tqdm, joblib, pytest, Jupyter.

**Spec:** `docs/superpowers/specs/2026-08-27-16s-sporulation-core-design.md`

## Global Constraints

- Use the verified prebuilt ampliconTraits sporulation database and its official SILVA/ENA taxonomy mapping artifacts.
- Use random seed `42` for every stochastic operation.
- Use normalized 4-mer frequencies in a deterministic 256-column order.
- Use the same `StandardScaler -> LogisticRegression` pipeline for both main cross-validation strategies.
- Fit model-dependent preprocessing inside training folds only.
- Assert zero genus overlap in every grouped fold and reject validation folds containing only one class.
- Treat genus-aware splitting as a taxonomy-aware proxy, not a full phylogenetic-tree benchmark.
- Never write results or biological conclusions before they are computed from downloaded data.
- Do not commit raw or large interim biological data.
- Do not manually edit generated CSV, JSON, figure, or notebook outputs.
- Stop and document any failed data, feature, validation, or reproducibility quality gate before continuing.
- Write all public-facing GitHub content in English, including README text, documentation, notebook narrative, figure labels, citation metadata, and repository description.

---

### Task 1: Repository Foundation and Configuration

**Files:**
- Create: `.gitignore`
- Create: `LICENSE`
- Create: `requirements.txt`
- Create: `Makefile`
- Create: `config/config.yaml`
- Create: `src/__init__.py`
- Create: `data/README.md`
- Create: `data/raw/.gitkeep`
- Create: `data/interim/.gitkeep`
- Create: `data/processed/.gitkeep`
- Create: `results/.gitkeep`
- Create: `figures/.gitkeep`
- Create: `notebooks/.gitkeep`
- Create: `docs/PROJECT_LOG.md`
- Create: `README.md`

**Interfaces:**
- Produces: repository layout, central configuration, declared dependencies, and root-level reproduction commands used by every later task.

- [ ] **Step 1: Add repository safety rules**

Create `.gitignore` with generated Python state, virtual environments, raw/interim data, large processed sequence/feature files, and local notebook state excluded while preserving `.gitkeep` files:

```gitignore
.venv/
__pycache__/
*.py[cod]
.pytest_cache/
.ipynb_checkpoints/
.coverage
htmlcov/
.DS_Store

data/raw/*
!data/raw/.gitkeep
data/interim/*
!data/interim/.gitkeep
data/processed/*.csv.gz
data/processed/*.parquet
data/processed/*.npz
!data/processed/.gitkeep
```

- [ ] **Step 2: Declare the environment and deterministic configuration**

Create `requirements.txt` with compatible lower bounds and `config/config.yaml` containing:

```yaml
project:
  random_state: 42
sequence:
  primary_k: 4
  max_ambiguous_fraction_candidate: 0.05
model:
  C: 1.0
  max_iter: 5000
validation:
  preferred_n_splits: 5
  minimum_n_splits: 3
  group_column: genus
```

- [ ] **Step 3: Add root commands and skeleton documentation**

Create Make targets `setup`, `download`, `prepare`, `features`, `evaluate`, `report`, `test`, and `all`. Add direct Windows PowerShell equivalents to the README because `make` may not be installed on Windows.

- [ ] **Step 4: Verify the initial repository**

Run:

```powershell
python --version
git diff --check
git status --short
```

Expected: Python is at least 3.11, no whitespace errors, and only intended foundation files are uncommitted.

- [ ] **Step 5: Commit**

```powershell
git add .gitignore LICENSE requirements.txt Makefile config src data results figures notebooks docs/PROJECT_LOG.md README.md
git commit -m "chore: initialize reproducible project structure"
```

---

### Task 2: Provenance, Safe Download, and Archive Inspection

**Files:**
- Create: `tests/test_provenance.py`
- Create: `src/provenance.py`
- Create: `scripts/download_data.py`
- Create: `docs/01_DATA_SOURCE.md`
- Create: `docs/DATA_PROVENANCE.md`
- Modify: `config/config.yaml`
- Modify: `docs/PROJECT_LOG.md`

**Interfaces:**
- Produces: `sha256_file(path: Path) -> str`, `validate_archive_member(name: str, destination: Path) -> Path`, `download_file(url: str, destination: Path, force: bool = False) -> DownloadRecord`, and `write_manifest(records: Sequence[DownloadRecord], path: Path) -> None`.
- Produces: verified source entries in `config/config.yaml` and a real `data/raw/manifest.json`.

- [ ] **Step 1: Verify current upstream sources read-only**

Inspect the official ampliconTraits repository, current documentation, release/archive URLs, article metadata, and licensing. Record the upstream commit hash and exact file names. Prefer primary sources only.

Expected evidence: a verified trait archive containing the sporulation FASTA and a verified official taxonomy mapping artifact. If either cannot be identified, stop and record the issue in `docs/PROJECT_LOG.md`.

- [ ] **Step 2: Write failing provenance tests**

Create tests using `tmp_path` and in-memory fixture files:

```python
def test_sha256_file_matches_known_digest(tmp_path):
    path = tmp_path / "example.bin"
    path.write_bytes(b"abc")
    assert sha256_file(path) == (
        "ba7816bf8f01cfea414140de5dae2223"
        "b00361a396177a9cb410ff61f20015ad"
    )


def test_validate_archive_member_rejects_parent_escape(tmp_path):
    with pytest.raises(ValueError, match="escapes destination"):
        validate_archive_member("../outside.txt", tmp_path)


def test_manifest_contains_size_hash_and_url(tmp_path):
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
    assert manifest["sources"][0]["bytes"] == 3
```

- [ ] **Step 3: Run tests and verify RED**

Run:

```powershell
pytest tests/test_provenance.py -v
```

Expected: collection/import failure because `src.provenance` does not exist.

- [ ] **Step 4: Implement minimal provenance primitives**

Implement a frozen `DownloadRecord` dataclass, chunked SHA-256 hashing, resolved-path archive validation, streamed `requests.get(..., stream=True)` download to a temporary sibling file, atomic rename on success, and UTF-8 JSON manifest output. Existing files are reused only after their size and hash are computed; `force=True` explicitly replaces them.

- [ ] **Step 5: Run provenance tests and full suite**

```powershell
pytest tests/test_provenance.py -v
pytest -q
```

Expected: all tests pass with no warnings.

- [ ] **Step 6: Implement and run the download command**

`scripts/download_data.py` must read source URLs from config, create `data/raw`, download the exact verified files, inspect archive members without unsafe extraction, locate the sporulation FASTA, and write `data/raw/manifest.json`.

Run:

```powershell
python scripts/download_data.py
```

Expected: manifest paths exist, byte counts are positive, hashes are 64 lowercase hexadecimal characters, and the archive member list identifies the sporulation FASTA.

- [ ] **Step 7: Document actual provenance**

Populate `docs/01_DATA_SOURCE.md` and `docs/DATA_PROVENANCE.md` with verified URLs, exact file names, checksums, download date, upstream revision, licenses, citations, V3-V4 region description, label source, and taxonomy-mapping rationale. Append the acquisition outcome to `docs/PROJECT_LOG.md`.

- [ ] **Step 8: Commit**

```powershell
git add config scripts/download_data.py src/provenance.py tests/test_provenance.py docs/01_DATA_SOURCE.md docs/DATA_PROVENANCE.md docs/PROJECT_LOG.md
git commit -m "data: add verified download and provenance workflow"
```

---

### Task 3: FASTA Parsing, Accession Rules, and Sequence QC

**Files:**
- Create: `tests/fixtures/sporulation_small.fasta`
- Create: `tests/test_io.py`
- Create: `tests/test_sequence.py`
- Create: `src/io.py`
- Create: `src/sequence.py`

**Interfaces:**
- Produces: `read_trait_fasta(path: Path) -> pd.DataFrame` with columns `sequence_id`, `description`, `sequence`, and `raw_label`.
- Produces: `extract_primary_accession(sequence_id: str) -> str`, `normalize_sequence(sequence: str) -> str`, `sequence_qc(sequence: str) -> SequenceQC`, and `sequence_sha256(sequence: str) -> str`.
- Consumes: representative real FASTA identifiers and labels discovered by Task 2.

- [ ] **Step 1: Commit a tiny representative FASTA fixture**

Use 4-6 short synthetic sequences while copying only the identifier and label structure of real headers. Include lowercase bases and one ambiguous symbol. Do not commit a biological data extract when a format-equivalent synthetic fixture is sufficient.

- [ ] **Step 2: Write failing parser and QC tests**

```python
def test_read_trait_fasta_extracts_real_header_shape(fasta_fixture):
    frame = read_trait_fasta(fasta_fixture)
    assert frame.columns.tolist() == [
        "sequence_id", "description", "sequence", "raw_label"
    ]
    assert frame.loc[0, "raw_label"] == "yes"


@pytest.mark.parametrize(
    ("sequence_id", "expected"),
    [
        ("AB001777.1.1508", "AB001777"),
        ("AB001777", "AB001777"),
    ],
)
def test_extract_primary_accession_matches_observed_ids(sequence_id, expected):
    assert extract_primary_accession(sequence_id) == expected


def test_sequence_qc_counts_ambiguity_and_length():
    qc = sequence_qc("acgtn-")
    assert qc.sequence == "ACGTN-"
    assert qc.length == 6
    assert qc.ambiguous_count == 2
    assert qc.ambiguous_fraction == pytest.approx(2 / 6)
```

After Task 2 inspects real headers, add each distinct observed identifier shape as an additional concrete parameterized case before implementing the parser.

- [ ] **Step 3: Run tests and verify RED**

```powershell
pytest tests/test_io.py tests/test_sequence.py -v
```

Expected: imports fail because parser and sequence functions do not exist.

- [ ] **Step 4: Implement minimal parser and QC functions**

Use `Bio.SeqIO.parse` in `read_trait_fasta`. Centralize header parsing in one tested helper. `sequence_qc` must uppercase the sequence, count A/C/G/T, count all other characters as ambiguous for filtering purposes, and expose unexpected-character counts separately for audit reporting.

- [ ] **Step 5: Run focused and full tests**

```powershell
pytest tests/test_io.py tests/test_sequence.py -v
pytest -q
```

Expected: all tests pass.

- [ ] **Step 6: Commit**

```powershell
git add tests/fixtures tests/test_io.py tests/test_sequence.py src/io.py src/sequence.py
git commit -m "data: add tested FASTA parsing and sequence QC"
```

---

### Task 4: Taxonomy Mapping, Label Normalization, and Deduplication

**Files:**
- Create: `tests/fixtures/taxonomy_small.tsv`
- Create: `tests/test_taxonomy.py`
- Create: `tests/test_preparation.py`
- Create: `src/taxonomy.py`
- Create: `src/preparation.py`
- Create: `scripts/prepare_data.py`
- Create: `docs/02_DATA_CLEANING.md`
- Modify: `docs/PROJECT_LOG.md`
- Modify: `config/config.yaml`

**Interfaces:**
- Produces: `extract_genus(taxonomy_path: str) -> str | None` and `load_taxonomy_mapping(path: Path, schema: TaxonomySchema) -> pd.DataFrame`.
- Produces: `normalize_labels(frame: pd.DataFrame, label_map: Mapping[str, int]) -> tuple[pd.DataFrame, pd.DataFrame]`.
- Produces: `deduplicate_sequences(frame: pd.DataFrame) -> tuple[pd.DataFrame, DuplicateAudit]`.
- Produces: `prepare_dataset(config_path: Path) -> pd.DataFrame` and writes cleaned data plus `results/data_audit.json`.
- Consumes: parsing and QC interfaces from Task 3 plus inspected mapping schema and raw-label tokens from Task 2.

- [ ] **Step 1: Write failing taxonomy tests**

```python
@pytest.mark.parametrize(
    ("path", "expected"),
    [
        ("Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus", "Bacillus"),
        ("Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;uncultured", None),
        ("", None),
    ],
)
def test_extract_genus_handles_valid_and_placeholder_values(path, expected):
    assert extract_genus(path) == expected
```

Add a mapping fixture with the exact observed delimiter and column names, then assert one-to-one accession behavior and explicit duplicate-key reporting.

- [ ] **Step 2: Write failing label and duplicate-policy tests**

```python
def test_normalize_labels_keeps_only_explicit_binary_tokens():
    frame = pd.DataFrame({"raw_label": ["yes", "no", "unknown"]})
    kept, audit = normalize_labels(frame, {"yes": 1, "no": 0})
    assert kept["label"].tolist() == [1, 0]
    assert audit.loc[audit["raw_label"] == "unknown", "action"].item() == "drop"


def test_deduplicate_removes_conflicting_label_group():
    frame = pd.DataFrame(
        {
            "sequence": ["ACGT", "ACGT", "AAAA"],
            "label": [0, 1, 0],
            "genus": ["A", "A", "B"],
            "sequence_id": ["s1", "s2", "s3"],
        }
    )
    clean, audit = deduplicate_sequences(frame)
    assert clean["sequence"].tolist() == ["AAAA"]
    assert audit.conflicting_label_groups == 1
```

- [ ] **Step 3: Run tests and verify RED**

```powershell
pytest tests/test_taxonomy.py tests/test_preparation.py -v
```

Expected: imports fail because taxonomy and preparation modules do not exist.

- [ ] **Step 4: Implement taxonomy and preparation primitives**

Implement explicit `TaxonomySchema` and audit dataclasses. Normalize join keys without silently discarding version or coordinate components until observed identifiers prove the rule. Preserve `original_sequence_ids` and `n_original_records` on collapsed duplicates. Raise a dedicated preparation error when mapping diagnostics or retained classes fail a quality gate.

- [ ] **Step 5: Run focused and full tests**

```powershell
pytest tests/test_taxonomy.py tests/test_preparation.py -v
pytest -q
```

Expected: all tests pass.

- [ ] **Step 6: Implement and execute preparation**

`scripts/prepare_data.py` reads config and downloaded artifacts, reports every observed label, maps taxonomy, computes pre-filter QC, selects thresholds only after saving distributions, applies deduplication, and writes:

```text
data/processed/clean_sequences.csv.gz
results/data_audit.json
```

Run:

```powershell
python scripts/prepare_data.py
```

Expected postconditions:

- both binary classes remain;
- retained genera are nonblank and non-placeholder;
- mapping diagnostics are explained;
- all retained sequences satisfy the documented QC rule;
- no exact sequence hash has conflicting retained labels;
- audit stage counts reconcile arithmetically.

- [ ] **Step 7: Document actual cleaning decisions**

Write the raw-label action table, taxonomy mapping rate, accession rule, QC distributions and threshold, duplicate outcomes, and ordered before/after counts to `docs/02_DATA_CLEANING.md`. Append the results and any stopped/resolved issue to `docs/PROJECT_LOG.md`.

- [ ] **Step 8: Commit**

```powershell
git add config tests/fixtures/taxonomy_small.tsv tests/test_taxonomy.py tests/test_preparation.py src/taxonomy.py src/preparation.py scripts/prepare_data.py docs/02_DATA_CLEANING.md docs/PROJECT_LOG.md results/data_audit.json
git commit -m "data: prepare taxonomy-mapped deduplicated sequences"
```

---

### Task 5: Exploratory Data Analysis and Dataset Summary

**Files:**
- Create: `tests/test_analysis.py`
- Create: `src/analysis.py`
- Create: `src/visualization.py`
- Create: `scripts/generate_eda.py`
- Create: `notebooks/01_data_audit.ipynb`
- Create: `notebooks/02_exploratory_analysis.ipynb`
- Create: `docs/03_EDA.md`
- Modify: `docs/PROJECT_LOG.md`

**Interfaces:**
- Produces: `dataset_summary(frame: pd.DataFrame) -> pd.DataFrame`, `genus_summary(frame: pd.DataFrame) -> pd.DataFrame`, and plot functions accepting data plus an output `Path`.
- Writes: `data/processed/dataset_summary.csv` and figures `01` through `04`.
- Consumes: `data/processed/clean_sequences.csv.gz`.

- [ ] **Step 1: Write failing summary tests**

```python
def test_genus_summary_reports_counts_and_sporulation_rate():
    frame = pd.DataFrame(
        {"genus": ["A", "A", "B"], "label": [1, 0, 0]}
    )
    result = genus_summary(frame).set_index("genus")
    assert result.loc["A", "n_samples"] == 2
    assert result.loc["A", "sporulation_rate"] == pytest.approx(0.5)
    assert result.loc["B", "phenotype_purity"] == "all_negative"
```

Add tests that class totals, unique genera, and sequence-length summaries reconcile with the fixture frame.

- [ ] **Step 2: Run tests and verify RED**

```powershell
pytest tests/test_analysis.py -v
```

Expected: import failure because `src.analysis` does not exist.

- [ ] **Step 3: Implement summaries and focused plotting functions**

Plot functions must create parent directories, label axes, use consistent colors, save at 200 DPI or higher, and close figures. Keep the displayed genus threshold a function parameter whose chosen value is documented from actual data.

- [ ] **Step 4: Run tests**

```powershell
pytest tests/test_analysis.py -v
pytest -q
```

Expected: all tests pass.

- [ ] **Step 5: Generate real EDA outputs**

Run:

```powershell
python scripts/generate_eda.py
```

Expected files:

```text
data/processed/dataset_summary.csv
figures/01_class_distribution.png
figures/02_sequence_length_distribution.png
figures/03_top_genera.png
figures/04_sporulation_rate_by_genus.png
```

Inspect each image for clipped titles, unreadable labels, misleading axes, and empty panels.

- [ ] **Step 6: Create narrative notebooks and documentation**

Notebooks call source functions and display saved/generated evidence without embedding reusable parsing or modeling logic. Populate `docs/03_EDA.md` with actual findings and their implications for splitting. Append the phase outcome to `docs/PROJECT_LOG.md`.

- [ ] **Step 7: Commit**

```powershell
git add tests/test_analysis.py src/analysis.py src/visualization.py scripts/generate_eda.py notebooks/01_data_audit.ipynb notebooks/02_exploratory_analysis.ipynb docs/03_EDA.md docs/PROJECT_LOG.md data/processed/dataset_summary.csv figures/01_class_distribution.png figures/02_sequence_length_distribution.png figures/03_top_genera.png figures/04_sporulation_rate_by_genus.png
git commit -m "analysis: add biologically motivated exploratory analysis"
```

---

### Task 6: Deterministic 4-mer Features and PCA

**Files:**
- Create: `tests/test_features.py`
- Create: `src/features.py`
- Create: `scripts/build_features.py`
- Create: `notebooks/03_kmer_features.ipynb`
- Create: `docs/04_FEATURE_ENGINEERING.md`
- Modify: `src/visualization.py`
- Modify: `docs/PROJECT_LOG.md`

**Interfaces:**
- Produces: `all_kmers(k: int) -> tuple[str, ...]`, `kmer_counts(sequence: str, k: int) -> np.ndarray`, `kmer_frequencies(sequence: str, k: int) -> np.ndarray`, and `build_kmer_matrix(sample_ids: Sequence[str], sequences: Sequence[str], k: int) -> FeatureMatrix`.
- `FeatureMatrix` contains `sample_ids: np.ndarray`, `feature_names: np.ndarray`, and `values: np.ndarray`.
- Writes: `data/interim/kmer4_features.npz`, `figures/05_pca_by_phenotype.png`, and `figures/06_pca_by_genus.png`.

- [ ] **Step 1: Read the TDD test-quality reference**

Read `superpowers/test-driven-development/writing-good-tests.md` before authoring feature tests.

- [ ] **Step 2: Write failing feature tests**

```python
def test_all_kmers_k4_has_deterministic_256_feature_order():
    kmers = all_kmers(4)
    assert len(kmers) == 256
    assert kmers[:4] == ("AAAA", "AAAC", "AAAG", "AAAT")
    assert kmers[-1] == "TTTT"


def test_kmer_frequencies_use_only_valid_windows():
    frequencies = kmer_frequencies("AACNAA", k=2)
    names = all_kmers(2)
    by_name = dict(zip(names, frequencies, strict=True))
    assert frequencies.sum() == pytest.approx(1.0)
    assert by_name["AA"] == pytest.approx(1.0)


def test_build_kmer_matrix_preserves_sample_alignment():
    matrix = build_kmer_matrix(["s2", "s1"], ["AAAA", "TTTT"], k=4)
    assert matrix.sample_ids.tolist() == ["s2", "s1"]
    assert matrix.values.shape == (2, 256)
```

Add tests for `k <= 0`, sequences shorter than `k`, and sequences with zero valid windows.

- [ ] **Step 3: Run tests and verify RED**

```powershell
pytest tests/test_features.py -v
```

Expected: import failure because `src.features` does not exist.

- [ ] **Step 4: Implement minimal feature functions**

Use `itertools.product("ACGT", repeat=k)` for feature order. Count only windows whose character set is a subset of `ACGT`. Return a zero vector when no valid windows exist, and make the build command fail before saving if any retained modeling sequence produces a zero-valid-window vector.

- [ ] **Step 5: Run feature and full tests**

```powershell
pytest tests/test_features.py -v
pytest -q
```

Expected: all tests pass and feature tests contain no warnings.

- [ ] **Step 6: Build the real feature matrix and PCA figures**

Run:

```powershell
python scripts/build_features.py
```

The script must verify upstream sequence-orientation evidence, preserve sample IDs, assert shape `(n_samples, 256)`, reject NaN/inf, run descriptive `StandardScaler -> PCA(n_components=2)`, and generate figures `05` and `06`.

- [ ] **Step 7: Document and narrate feature engineering**

Create `docs/04_FEATURE_ENGINEERING.md` and notebook `03_kmer_features.ipynb` explaining k-mers, valid-window normalization, feature order, orientation decision, matrix dimensions, PCA method, and cautious interpretation. Append the phase result to the project log.

- [ ] **Step 8: Commit**

```powershell
git add tests/test_features.py src/features.py src/visualization.py scripts/build_features.py notebooks/03_kmer_features.ipynb docs/04_FEATURE_ENGINEERING.md docs/PROJECT_LOG.md figures/05_pca_by_phenotype.png figures/06_pca_by_genus.png
git commit -m "feat: add normalized 4-mer features and PCA"
```

---

### Task 7: Model Pipeline, Fold Audits, and Metrics

**Files:**
- Create: `tests/test_modeling.py`
- Create: `tests/test_evaluation.py`
- Create: `src/modeling.py`
- Create: `src/evaluation.py`
- Create: `scripts/train_evaluate.py`
- Create: `notebooks/04_random_validation.ipynb`
- Create: `notebooks/05_genus_aware_validation.ipynb`
- Create: `docs/05_MODELING.md`
- Modify: `src/visualization.py`
- Modify: `docs/PROJECT_LOG.md`

**Interfaces:**
- Produces: `build_model(C: float, max_iter: int, random_state: int, class_weight: str | None) -> Pipeline`.
- Produces: `assert_valid_group_fold(y_train, y_valid, groups_train, groups_valid) -> None`.
- Produces: `choose_grouped_splits(y: np.ndarray, groups: np.ndarray, preferred: int, minimum: int, random_state: int) -> tuple[int, list[tuple[np.ndarray, np.ndarray]]]`.
- Produces: `classification_metrics(y_true, y_probability, threshold=0.5) -> dict[str, float | int]`.
- Produces: `evaluate_cv(X, y, sample_ids, groups, strategy, config) -> EvaluationResult`.

- [ ] **Step 1: Write failing model construction tests**

```python
def test_build_model_keeps_scaling_inside_pipeline():
    model = build_model(C=1.0, max_iter=5000, random_state=42, class_weight=None)
    assert list(model.named_steps) == ["scaler", "classifier"]
    assert isinstance(model.named_steps["scaler"], StandardScaler)
    assert isinstance(model.named_steps["classifier"], LogisticRegression)
```

- [ ] **Step 2: Write failing grouped-fold and metric tests**

```python
def test_assert_valid_group_fold_rejects_genus_overlap():
    with pytest.raises(ValueError, match="genus overlap"):
        assert_valid_group_fold(
            y_train=np.array([0, 1]),
            y_valid=np.array([0, 1]),
            groups_train=np.array(["A", "B"]),
            groups_valid=np.array(["B", "C"]),
        )


def test_assert_valid_group_fold_rejects_single_class_validation():
    with pytest.raises(ValueError, match="both classes"):
        assert_valid_group_fold(
            y_train=np.array([0, 1]),
            y_valid=np.array([1, 1]),
            groups_train=np.array(["A", "B"]),
            groups_valid=np.array(["C", "D"]),
        )


def test_classification_metrics_matches_known_binary_case():
    metrics = classification_metrics(
        np.array([0, 0, 1, 1]), np.array([0.1, 0.8, 0.7, 0.9])
    )
    assert metrics["accuracy"] == pytest.approx(0.75)
    assert metrics["roc_auc"] == pytest.approx(0.75)
```

- [ ] **Step 3: Run tests and verify RED**

```powershell
pytest tests/test_modeling.py tests/test_evaluation.py -v
```

Expected: imports fail because modeling and evaluation modules do not exist.

- [ ] **Step 4: Implement model, split validation, and metrics**

Use a fixed L2 Logistic Regression and return fresh estimator clones per fold. `choose_grouped_splits` must try split counts from preferred down to minimum and accept the first layout in which every fold passes the overlap and class assertions. It returns the accepted fold count so reporting can disclose any fallback.

- [ ] **Step 5: Run focused and full tests**

```powershell
pytest tests/test_modeling.py tests/test_evaluation.py -v
pytest -q
```

Expected: all tests pass.

- [ ] **Step 6: Implement the full evaluation command**

The command must:

1. load cleaned sequences and feature matrix;
2. assert exact sample-ID equality and finite values;
3. compute majority-class baseline;
4. run the stratified 80/20 holdout;
5. create ordinary stratified CV out-of-fold predictions;
6. select and run valid grouped CV folds;
7. save fold assignments before fitting results are summarized;
8. save fold metrics and prediction tables;
9. aggregate mean, sample SD, and fold count;
10. fit the final full-data pipeline only for coefficient interpretation;
11. generate the random ROC, validation-comparison, and top-kmer figures.

- [ ] **Step 7: Execute real modeling and inspect postconditions**

```powershell
python scripts/train_evaluate.py
```

Expected files:

```text
results/cv_metrics.csv
results/performance_summary.csv
results/fold_assignments.csv
results/model_coefficients.csv
results/predictions_random_holdout.csv
results/oof_predictions_random_cv.csv
results/oof_predictions_group_cv.csv
figures/07_roc_random.png
figures/08_validation_comparison.png
figures/09_top_kmers.png
```

Verify independently that every grouped fold has zero genus overlap, every fold contains both classes, all probabilities lie in `[0, 1]`, prediction row counts match their evaluation population, and aggregate metrics recalculate from fold rows.

- [ ] **Step 8: Document model design and narrative notebooks**

Write `docs/05_MODELING.md` with the exact pipeline, imbalance decision, holdout/CV designs, leakage controls, chosen grouped fold count, metric definitions, and fold sanity evidence. Populate notebooks `04` and `05` from saved results and append the phase outcome to `docs/PROJECT_LOG.md`.

- [ ] **Step 9: Commit**

```powershell
git add tests/test_modeling.py tests/test_evaluation.py src/modeling.py src/evaluation.py src/visualization.py scripts/train_evaluate.py notebooks/04_random_validation.ipynb notebooks/05_genus_aware_validation.ipynb docs/05_MODELING.md docs/PROJECT_LOG.md results figures/07_roc_random.png figures/08_validation_comparison.png figures/09_top_kmers.png
git commit -m "model: compare random and genus-aware validation"
```

---

### Task 8: Results, Limitations, and Generated README Evidence

**Files:**
- Create: `tests/test_reporting.py`
- Create: `src/reporting.py`
- Create: `scripts/generate_report_tables.py`
- Create: `docs/06_RESULTS.md`
- Create: `docs/07_LIMITATIONS.md`
- Create: `CITATION.cff`
- Modify: `README.md`
- Modify: `docs/PROJECT_LOG.md`

**Interfaces:**
- Produces: `load_report_evidence(results_dir: Path) -> ReportEvidence`, `validation_delta(summary: pd.DataFrame, metric: str) -> float`, and `render_results_markdown(evidence: ReportEvidence) -> str`.
- Consumes: generated audit, dataset summary, CV metrics, performance summary, coefficients, and verified citations.

- [ ] **Step 1: Write failing report-consistency tests**

```python
def test_validation_delta_is_random_minus_grouped():
    summary = pd.DataFrame(
        {
            "strategy": ["random_cv", "genus_aware_cv"],
            "metric": ["roc_auc", "roc_auc"],
            "mean": [0.80, 0.65],
        }
    )
    assert validation_delta(summary, "roc_auc") == pytest.approx(0.15)


def test_report_evidence_rejects_missing_required_metric(tmp_path):
    write_minimal_result_fixtures(tmp_path, omit="balanced_accuracy")
    with pytest.raises(ValueError, match="balanced_accuracy"):
        load_report_evidence(tmp_path)
```

Add a test that rendered README/result values originate from evidence fields rather than hardcoded example numbers.

- [ ] **Step 2: Run tests and verify RED**

```powershell
pytest tests/test_reporting.py -v
```

Expected: import failure because `src.reporting` does not exist.

- [ ] **Step 3: Implement evidence loading and table rendering**

Require all central metrics and audit fields. Calculate performance differences from the saved summary. Keep prose templates conditional on observed scenarios and use cautious wording for coefficients and genus-aware interpretation.

- [ ] **Step 4: Run focused and full tests**

```powershell
pytest tests/test_reporting.py -v
pytest -q
```

Expected: all tests pass.

- [ ] **Step 5: Generate and inspect result documentation**

Run:

```powershell
python scripts/generate_report_tables.py
```

Populate `docs/06_RESULTS.md` only from computed evidence. Create `docs/07_LIMITATIONS.md` with marker-gene, phenotype-source, genus-proxy, dominance, positional-information, coverage, and non-causality limitations.

- [ ] **Step 6: Finalize README and citation metadata**

README order: title, short summary, computed key finding, motivation, dataset, workflow, EDA figures, model design, metrics table, central comparison figure, interpretation, limitation, repository tree, reproduction commands, references, and code/data license distinction. Verify bibliographic fields from primary sources before writing `CITATION.cff`.

- [ ] **Step 7: Cross-check every public number**

Use a small reporting verification command to compare every README/result metric against `results/performance_summary.csv`, `data/processed/dataset_summary.csv`, and `results/data_audit.json`.

Expected: exact equality after the documented display rounding rule.

- [ ] **Step 8: Commit**

```powershell
git add tests/test_reporting.py src/reporting.py scripts/generate_report_tables.py docs/06_RESULTS.md docs/07_LIMITATIONS.md docs/PROJECT_LOG.md README.md CITATION.cff
git commit -m "docs: publish computed results and limitations"
```

---

### Task 9: Clean-Environment Reproduction and Release Audit

**Files:**
- Create: `scripts/verify_release.py`
- Create: `tests/test_release_verification.py`
- Modify: `README.md`
- Modify: `docs/PROJECT_LOG.md`

**Interfaces:**
- Produces: `verify_required_outputs(root: Path) -> list[VerificationResult]` and a CLI that exits nonzero when a required artifact, schema, metric, or README/result consistency check fails.

- [ ] **Step 1: Write failing release-verification tests**

```python
def test_verify_required_outputs_reports_missing_artifact(tmp_path):
    results = verify_required_outputs(tmp_path)
    failures = [result for result in results if not result.passed]
    assert any("results/cv_metrics.csv" in result.message for result in failures)
```

Add fixture-based tests for a passing artifact set and a README metric mismatch.

- [ ] **Step 2: Run test and verify RED**

```powershell
pytest tests/test_release_verification.py -v
```

Expected: import failure because release verification does not exist.

- [ ] **Step 3: Implement verification command**

Check required files, nonempty tables, expected columns, finite metrics, grouped-fold disjointness, class presence, figure readability prerequisites, manifest hashes, and README/result consistency. Print one concise line per failed check and a final pass/fail summary.

- [ ] **Step 4: Run complete local verification**

```powershell
pytest -q
python scripts/verify_release.py
git diff --check
git status --short
```

Expected: all tests pass, release verification passes, no whitespace errors, and only expected final documentation changes remain.

- [ ] **Step 5: Reproduce from a fresh virtual environment**

Create a temporary virtual environment outside tracked paths, install `requirements.txt`, and run in order:

```powershell
python scripts/download_data.py
python scripts/prepare_data.py
python scripts/generate_eda.py
python scripts/build_features.py
python scripts/train_evaluate.py
python scripts/generate_report_tables.py
pytest -q
python scripts/verify_release.py
```

Expected: commands require no manual data edits, cached downloads are verified and reused, outputs are regenerated in documented locations, and all checks pass.

- [ ] **Step 6: Visually inspect all nine figures and five notebooks**

Confirm no clipped labels, empty outputs, stale example values, absolute local paths, notebook tracebacks, secrets, or embedded large data. Confirm notebook conclusions match saved result tables.

- [ ] **Step 7: Record final evidence and commit**

Append exact verification commands and outcomes to `docs/PROJECT_LOG.md`, then run:

```powershell
git add scripts/verify_release.py tests/test_release_verification.py README.md docs/PROJECT_LOG.md
git commit -m "test: verify end-to-end project reproducibility"
```

- [ ] **Step 8: Final repository audit**

```powershell
git status --short --branch
git log --oneline --decorate -12
git ls-files | Select-String -Pattern 'data/raw/|data/interim/'
```

Expected: clean worktree, meaningful chronological commits, and no raw/interim biological data tracked except `.gitkeep` files.
