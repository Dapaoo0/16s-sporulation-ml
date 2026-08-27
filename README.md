# Predicting Bacterial Sporulation from 16S rRNA Sequences

### A genus-aware machine-learning benchmark

This project will test whether normalized 16S rRNA V3-V4 k-mer composition can
predict bacterial sporulation and compare ordinary validation with evaluation
that holds out entire genera.

Results are intentionally absent until the verified public data pipeline has
been executed. Numerical findings in the final README will be generated from
the saved result tables.

## Planned workflow

```text
ampliconTraits 16S data
        |
sequence, label, and taxonomy cleaning
        |
normalized 4-mer frequencies
        |
StandardScaler + Logistic Regression
        |
random CV versus genus-aware CV
        |
auditable performance comparison
```

## Development setup

Python 3.11 or newer is required.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python -m pytest -q
```

Core commands will be added as their corresponding pipeline stages are
implemented. The upstream biological data are not covered by this repository's
MIT code license; see `data/README.md` and the provenance documentation.

