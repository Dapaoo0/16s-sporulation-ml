# Predicting Bacterial Sporulation from 16S rRNA Sequences

### A genus-aware machine-learning benchmark using normalized 4-mer composition

This reproducible project tests whether 16S rRNA V3-V4 sequence composition
predicts bacterial sporulation and quantifies how performance changes when
entire genera are held out from training.

## Key finding

Random five-fold cross-validation reached ROC-AUC **0.989 ± 0.002**,
whereas genus-aware cross-validation reached **0.941 ± 0.025**. The
0.048 decrease shows that conventional random splitting is optimistic
for unseen-genus use, although substantial transferable sequence signal remains.

![Validation comparison](figures/08_validation_comparison.png)

## Motivation

16S rRNA is strongly taxonomic. A random split can place related sequences from
the same genus in both training and validation data, allowing taxonomy-associated
composition to inflate an estimate intended for novel taxa. This repository
reports both the conventional estimate and a stricter genus-disjoint estimate.

## Dataset

The pipeline downloads the public
[ampliconTraits](https://github.com/jdonhauser/ampliconTraits) sporulation
database and official SILVA/ENA taxonomy mapping. After documented taxonomy,
sequence-quality, conflict, and exact-duplicate handling, the modeling dataset
contains **37,811 sequences**, **1,618 genera**, and a
**25.74% sporulating class**. Raw and large intermediate data
are generated locally and are not committed.

## Workflow

```text
ampliconTraits sporulation FASTA + SILVA/ENA taxonomy mapping
                            |
              accession mapping and sequence QC
                            |
              conflict removal and deduplication
                            |
                 normalized 4-mer frequencies
                            |
          StandardScaler + L2 Logistic Regression
                            |
             random CV versus genus-aware CV
```

## Exploratory structure

![Largest retained genera](figures/03_top_genera.png)

![PCA of 4-mer composition by genus](figures/06_pca_by_genus.png)

Several abundant genera form compact 4-mer clusters. Only 47 of 1,618 retained
genera contain both phenotypes, which makes taxonomic separation central to the
evaluation design.

## Model and validation

The fixed model is `StandardScaler -> LogisticRegression` with L2
regularization, `C = 1.0`, and no hyperparameter search. Scaling is learned
inside each training split. Both strategies use the same estimator settings:

- shuffled five-fold `StratifiedKFold` with seed 42;
- shuffled five-fold `StratifiedGroupKFold`, grouped by genus, with seed 42.

All grouped folds contain both classes and have zero genus overlap. Saved fold
assignments and out-of-fold probabilities make those checks auditable.

| Strategy | ROC-AUC | F1 |
|---|---:|---:|
| Random 5-fold CV | 0.989 ± 0.002 | 0.949 ± 0.003 |
| Genus-aware 5-fold CV | 0.941 ± 0.025 | 0.760 ± 0.055 |

The fuller metric table, fold variability, and coefficient interpretation are
in [the results chapter](docs/06_RESULTS.md) and
[modeling documentation](docs/05_MODELING.md).

## Interpretation

The model ranks sporulation labels well across unseen genera, but its
fixed-threshold F1 falls more sharply than ROC-AUC. Full-data coefficients are
reported only as predictive associations. They are not causal motifs: 16S is a
marker gene and does not encode the complete sporulation machinery.

## Limitations

- Phenotype labels inherit uncertainty and coverage limits from upstream trait
  synthesis.
- Genus-disjoint validation reduces taxonomic overlap but is not an explicit
  phylogenetic-tree split.
- Large phenotype-pure genera produce uneven grouped folds.
- Normalized 4-mers discard position and cannot identify a biological mechanism.
- Results apply to the retained V3-V4 records and should not be treated as a
  clinical, environmental, or taxonomic decision system.

See [the limitations chapter](docs/07_LIMITATIONS.md) for details.

## Repository structure

```text
config/       reproducible settings
data/         data instructions and generated summaries
docs/         provenance, cleaning, analysis, modeling, and interpretation
figures/      generated publication-ready figures
notebooks/    narrative notebooks backed by saved artifacts
results/      audits, fold assignments, predictions, metrics, coefficients
scripts/      executable pipeline entry points
src/          tested reusable modules
tests/        unit and release-consistency tests
```

## Reproduce

Python 3.11 or newer is required.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python scripts/download_data.py
python scripts/prepare_data.py
python scripts/generate_eda.py
python scripts/build_features.py
python scripts/train_evaluate.py
python scripts/generate_report_tables.py
python -m pytest -q
python scripts/verify_release.py
```

On systems with GNU Make, `make all` runs the same core pipeline.

## References

- [Donhauser et al. (2024), *Ecological Informatics*](https://doi.org/10.1016/j.ecoinf.2024.102817)
- [Madin et al. (2020), *Scientific Data*](https://doi.org/10.1038/s41597-020-0497-4)
- [Quast et al. (2013), *Nucleic Acids Research*](https://doi.org/10.1093/nar/gks1219)

## Licensing

Repository code and original documentation are released under the
[MIT License](LICENSE). Downloaded ampliconTraits and SILVA-derived data retain
their upstream terms, including attribution requirements; see
[data provenance](docs/DATA_PROVENANCE.md). The MIT license does not relicense
the biological source data.
