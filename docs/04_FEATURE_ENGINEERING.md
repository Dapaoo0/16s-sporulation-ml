# Feature Engineering

## Representation

Each cleaned 16S amplicon is represented by normalized counts of every possible
DNA 4-mer. A k-mer is a contiguous sequence of `k` bases; with `k = 4` and the
alphabet `A, C, G, T`, the feature space contains `4^4 = 256` columns. Features
are ordered lexicographically using the alphabet order `A, C, G, T`, from
`AAAA` through `TTTT`.

For sequence *i* and 4-mer *j*, the stored feature is

`f(i,j) = count(i,j) / sum_j count(i,j)`.

Windows containing a symbol outside `A`, `C`, `G`, and `T` are skipped. This
keeps ambiguous bases from being assigned to an arbitrary nucleotide while
retaining the valid windows from the same sequence.

## Strand policy

The upstream records are aligned amplicons supplied in a consistent plus
orientation. The core analysis therefore counts that supplied orientation and
does not combine reverse-complement pairs. This policy preserves directional
composition and is applied identically to every sample.

## Validation

`scripts/build_features.py` checks the feature matrix before saving it:

- 37,811 rows align exactly with the cleaned sample order.
- 256 columns match the complete 4-mer vocabulary.
- Values are finite `float32` frequencies.
- Every row sums to one within numerical tolerance.

The generated matrix is stored at `data/interim/kmer4_features.npz`. It is a
reproducible intermediate and is intentionally excluded from Git.

## Descriptive PCA

For visualization only, features are standardized and projected to two
principal components using a fixed random seed. PC1 explains 14.46% of the
variance and PC2 explains 7.45%.

The phenotype view shows partial separation but substantial overlap. The genus
view shows much sharper clusters for several abundant genera. This pattern is
consistent with a strong taxonomic signal in 4-mer composition and motivates
the genus-aware validation used later. PCA is descriptive here: it is fit to
the full cleaned dataset and is not used to estimate predictive performance or
select model settings.

## Outputs

- `results/feature_summary.json`
- `figures/05_pca_by_phenotype.png`
- `figures/06_pca_by_genus.png`
- `notebooks/03_kmer_features.ipynb`
