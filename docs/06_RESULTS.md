# Results

## Dataset retained for modeling

The reproducible cleaning workflow produced 37,811 retained sequences across 1,618 resolved genera. The positive sporulation class represents 25.74% of observations.

## Central validation comparison

| Strategy | Balanced accuracy | F1 | ROC-AUC | Average precision |
|---|---:|---:|---:|---:|
| Random 5-fold CV | 0.964 ± 0.003 | 0.949 ± 0.003 | 0.989 ± 0.002 | 0.979 ± 0.003 |
| Genus-aware 5-fold CV | 0.848 ± 0.040 | 0.760 ± 0.055 | 0.941 ± 0.025 | 0.812 ± 0.074 |

Random CV reached ROC-AUC 0.989 ± 0.002; genus-aware CV reached 0.941 ± 0.025. Holding out entire genera therefore reduced mean ROC-AUC by 0.048.

![Random and genus-aware validation comparison](../figures/08_validation_comparison.png)

The decline is larger for threshold-dependent F1 and average precision than for ROC-AUC. This indicates that rank ordering transfers better than fixed-threshold classification and positive-class precision-recall behavior when the evaluation genera are unseen.

## Feature associations

The largest positive standardized coefficients are `TAGG`, `TAGA`, `TAGC`; the largest negative coefficients are `CTAG`, `TTAG`, `ATGG`.

![Largest standardized 4-mer coefficients](../figures/09_top_kmers.png)

These coefficients are predictive associations from correlated compositional features. They do not establish causal sequence motifs or a molecular sporulation mechanism.

## Interpretation

The model performs substantially above the majority baseline under both validation designs, but random splitting is optimistic for unseen-genus use. The biologically stricter result supports transferable signal in 16S 4-mer composition while also showing that taxonomic separation materially changes the estimated operating performance.
