# Limitations

## Marker-gene scope

The 16S rRNA gene is primarily a taxonomic marker. It does not encode the
complete molecular machinery required for endospore formation. Prediction can
therefore reflect shared evolutionary history and correlated sequence
composition without identifying the genes or regulatory mechanisms that cause
sporulation.

## Phenotype labels

The labels originate from the ampliconTraits resource, which cross-maps a
compiled prokaryotic trait database to SILVA sequences. They inherit the source
database's taxonomic coverage, curation decisions, measurement heterogeneity,
and possible annotation error. A binary label also compresses strain-level and
context-dependent biology into one field.

## Taxonomic validation is a proxy

Holding out genera prevents exact genus overlap, but genus is not a uniform
evolutionary distance. Some genera are more closely related to one another than
others, and taxonomy can change. Genus-aware cross-validation is therefore a
useful leakage control, not a substitute for a benchmark built from an explicit
phylogenetic tree.

## Uneven biological groups

The dataset is dominated by several large genera, and only 47 of 1,618 retained
genera contain both phenotype labels. Whole-genus assignment consequently
produces unequal fold sizes and class prevalence. Mean scores must be read with
their fold standard deviations, especially for F1 and average precision.

## Feature representation

Normalized 4-mer counts are compact and reproducible but discard positional
information, long-range dependencies, alignment context, and structural
features. The frequencies are compositional and correlated, so a coefficient
cannot be interpreted independently as a causal motif.

## Coverage and external validity

Results apply to the retained bacterial V3-V4 sequences after the documented
length, taxonomy, conflict, and duplicate rules. Performance has not been
tested on newly sequenced environmental samples, alternative primer regions,
other taxonomy releases, archaea, or laboratory-confirmed prospective isolates.
The model should not be used as a clinical, environmental, or taxonomic
decision system.

## Model-selection scope

The core project intentionally uses one fixed linear classifier and one 4-mer
representation. It does not establish that logistic regression or `k = 4` is
optimal. No hyperparameter search was performed, avoiding an additional source
of selection bias while keeping the central validation comparison auditable.

## Appropriate conclusion

The evidence supports a narrow conclusion: normalized 16S V3-V4 4-mer
composition contains predictive information for the compiled sporulation
labels, and random validation overstates fixed-threshold performance relative
to genus-disjoint evaluation. It does not demonstrate a sporulation mechanism
or guarantee performance on a new biological population.
