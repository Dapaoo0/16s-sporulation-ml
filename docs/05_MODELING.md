# Modeling and Validation

## Fixed model

Every evaluation uses the same scikit-learn pipeline:

1. `StandardScaler`, fit only on the training portion of each split;
2. L2-regularized `LogisticRegression` with `C = 1.0`, the `lbfgs` solver,
   `max_iter = 5000`, and random seed 42.

No hyperparameter search was performed. The positive class represents 25.74%
of the cleaned data and still contains 9,734 observations. Class weights were
therefore left unset. Imbalance-sensitive and imbalance-robust metrics are
reported together instead of changing the estimator between validation
strategies.

## Evaluation designs

The analysis uses three complementary estimates:

- A stratified random 80/20 holdout provides one conventional ROC curve.
- Five-fold `StratifiedKFold`, shuffled with seed 42, estimates performance when
  the same genera can occur in training and validation.
- Five-fold `StratifiedGroupKFold`, shuffled with seed 42 and grouped by genus,
  estimates performance on genera absent from training.

The grouped splitter tries five, four, and then three folds and accepts the
largest valid layout. Five folds were feasible. Runtime and independent
post-run checks confirmed that every grouped fold had zero genus overlap and
that both training and validation contained both phenotype classes.

Group sizes cannot be balanced exactly because whole genera must stay intact.
The genus-aware validation folds contain 6,540 to 11,645 sequences and 275 to
341 genera. One fold contains 6,033 positive sequences, while the other four
contain 924 to 926 each. This is a real consequence of the dataset's genus and
phenotype structure, so fold standard deviations are essential context.

## Metrics

Threshold metrics use a fixed probability threshold of 0.5. Reported metrics
are accuracy, balanced accuracy, precision, recall, F1, ROC-AUC, average
precision, and all four confusion-matrix cells.

| Strategy | Balanced accuracy | F1 | ROC-AUC | Average precision |
|---|---:|---:|---:|---:|
| Random 5-fold CV | 0.964 ± 0.003 | 0.949 ± 0.003 | 0.989 ± 0.002 | 0.979 ± 0.003 |
| Genus-aware 5-fold CV | 0.848 ± 0.040 | 0.760 ± 0.055 | 0.941 ± 0.025 | 0.812 ± 0.074 |

The random 20% holdout produced ROC-AUC 0.990, balanced accuracy 0.967,
and F1 0.952. The majority-class baseline has balanced accuracy 0.500 and
ROC-AUC 0.500.

The lower genus-aware scores show that random splitting gives an optimistic
estimate for unseen-genus use. However, genus-aware ROC-AUC remains high, so
normalized 4-mer composition contains predictive structure that transfers
beyond exact genus overlap in this dataset. Grouped validation is a
taxonomy-aware proxy for reducing phylogenetic leakage, not a phylogenetic-tree
benchmark.

## Audit artifacts

- `results/fold_assignments.csv` records the validation fold for every sample
  under both strategies.
- `results/cv_metrics.csv` contains fold-level metrics and sample/genus counts.
- Out-of-fold probabilities are saved separately for random and genus-aware
  validation.
- `results/performance_summary.csv` contains the displayed means and sample
  standard deviations.

All saved probabilities are finite and within `[0, 1]`; each cross-validation
prediction file contains all 37,811 samples exactly once; and fold metrics were
independently recalculated from saved predictions.

## Coefficients

After evaluation was finalized, the same pipeline was fit to all cleaned data
only to rank standardized feature coefficients. `TAGG`, `TAGA`, and `TAGC` have
the largest positive coefficients; `CTAG`, `TTAG`, and `ATGG` have the largest
negative coefficients. These are multivariable predictive associations in a
correlated compositional feature space. They are not causal motifs or direct
mechanistic evidence for sporulation.
