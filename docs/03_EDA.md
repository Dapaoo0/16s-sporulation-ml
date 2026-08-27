# Exploratory Data Analysis

## Questions

The exploratory analysis was designed to answer four questions before model
construction:

1. Is the phenotype strongly imbalanced?
2. Could sequence length provide a trivial signal?
3. Do a small number of genera dominate the cleaned dataset?
4. Is sporulation strongly associated with genus identity?

All values below were generated from
`data/processed/clean_sequences.csv.gz`. Reusable summaries and plotting logic
are implemented in `src/analysis.py` and `src/visualization.py`.

## Dataset composition

The cleaned dataset contains 37,811 unique sequences across 1,618 genera.
There are 28,077 non-sporulating sequences (74.26%) and 9,734 sporulating
sequences (25.74%). The imbalance is meaningful but both classes are large.
Raw accuracy will therefore be reported alongside balanced accuracy, F1, and
threshold-independent ranking metrics.

![Class distribution](../figures/01_class_distribution.png)

## Sequence length

Retained sequences range from 311 to 598 bases, with a median of 429 and a mean
of 425.42 bases. Most observations form a narrow peak around the expected
amplicon length. Normalized k-mer frequencies further reduce the opportunity
for raw length to act as a trivial feature, although length-related composition
effects cannot be ruled out solely from this plot.

![Sequence length distribution](../figures/02_sequence_length_distribution.png)

## Taxonomic representation

The median genus contains only three retained sequences, but representation is
highly concentrated. `Bacillus` contributes 6,037 sequences (15.97% of the
dataset), followed by `Pseudomonas` (2,406) and `Lactobacillus` (2,276). A
random split will therefore place many sequences from the largest genera on
both sides of an evaluation fold.

![Top represented genera](../figures/03_top_genera.png)

## Sporulation by genus

For each genus, the analysis calculated sample count, positive and negative
counts, sporulation rate, and phenotype purity. Of 1,618 genera:

- 1,326 are entirely non-sporulating in the cleaned data;
- 245 are entirely sporulating;
- only 47 contain both labels.

Among the most represented genera, the contrast is particularly strong:
`Bacillus` is 99.93% positive and `Paenibacillus` is 100% positive, whereas
several large genera are almost entirely or entirely negative. The displayed
chart uses the 25 largest genera among the 341 genera with at least ten
sequences. The threshold is visual only and does not filter modeling data.

![Sporulation rate by genus](../figures/04_sporulation_rate_by_genus.png)

## Modeling implication

The EDA shows that both sequence composition and phenotype are likely to carry
strong taxonomic structure. Ordinary stratified cross-validation can therefore
reward a model for recognizing sequence patterns of genera already represented
in training. It does not by itself demonstrate generalization to unseen genera.

The central experiment must compare the same model under two conditions:

- ordinary stratified folds, where genera may overlap;
- genus-aware stratified group folds, where genus overlap is forbidden.

The performance difference will be interpreted descriptively as evidence
about evaluation sensitivity to taxonomic relatedness, not as proof of causal
sporulation biology or a complete phylogenetic benchmark.

