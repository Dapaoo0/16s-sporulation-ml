# Data Source

## Research question

Can normalized 16S rRNA V3-V4 sequence composition predict bacterial
sporulation, and how much does estimated performance change when bacterial
genera are kept separate between training and validation data?

## Primary resource

The project uses the prebuilt trait sequence databases published by the
[ampliconTraits repository](https://github.com/jdonhauser/ampliconTraits).
The upstream workflow combines phenotypic traits compiled by Madin et al.
(2020) with sequences from SILVA SSU Ref v138. The distributed sequences cover
the prokaryotic 16S rRNA V3-V4 region targeted by primers 341F and 806R.

The upstream repository was checked on 2026-08-27 at commit
`973806368a647d64949eeb5352e78b1978757735`.

## Files used

The current upstream trait archive contains `sporulation.fasta.gz`. Its FASTA
headers follow this observed structure:

```text
>AB001777.1.1508;sporulation=no
```

The archive contained 46,490 sporulation records at acquisition time, with the
two observed annotations `sporulation=no` (35,401) and `sporulation=yes`
(11,089). These counts describe the raw file and are not modeling results.

Genus labels are resolved from the official SILVA/ENA mapping file
`taxmap_embl-ebi_ena_ssu_ref_138.txt.gz`. Its observed columns are:

```text
primaryAccession
start
stop
submitted_path
submitted_name
ncbi_taxonid
```

The sequence identifier prefix is joined to `primaryAccession` only after the
accession parser and mapping rate are validated against the downloaded files.

## Why genus is required

A conventional random split may place closely related organisms in both
training and validation data. The project therefore uses genus as a grouping
variable so no genus appears on both sides of a grouped fold. This is a
taxonomy-aware proxy for reducing phylogenetic leakage; it is not a substitute
for a split based on an explicit phylogenetic tree.

## Biological interpretation

16S rRNA is a taxonomic marker and does not encode the complete sporulation
machinery. Predictive 4-mers can reflect taxonomic history or correlated
sequence composition and must not be described as causal sporulation motifs.

## References

- Donhauser, J. et al. (2024). *Modelling soil prokaryotic traits across
  environments with the trait sequence database ampliconTraits and the R
  package MicEnvMod*. Ecological Informatics, 83, 102817.
  https://doi.org/10.1016/j.ecoinf.2024.102817
- Madin, J. S. et al. (2020). *A synthesis of bacterial and archaeal
  phenotypic trait data*. Scientific Data, 7, 170.
  https://doi.org/10.1038/s41597-020-0497-4
- Quast, C. et al. (2013). *The SILVA ribosomal RNA gene database project:
  improved data processing and web-based tools*. Nucleic Acids Research,
  41(D1), D590-D596. https://doi.org/10.1093/nar/gks1219

