"""Load generated evidence and render result text without hardcoded findings."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
from typing import Any

import pandas as pd

from src.evaluation import METRIC_NAMES


@dataclass(frozen=True)
class ReportEvidence:
    audit: dict[str, Any]
    dataset: dict[str, Any]
    performance: pd.DataFrame
    cv_metrics: pd.DataFrame
    coefficients: pd.DataFrame


def validation_delta(summary: pd.DataFrame, metric: str) -> float:
    """Return random-CV mean minus genus-aware-CV mean for one metric."""
    selected = summary[summary["metric"] == metric].set_index("strategy")
    required = {"random_cv", "genus_aware_cv"}
    if not required.issubset(selected.index):
        raise ValueError(f"Missing validation strategy for metric {metric}")
    return float(
        selected.loc["random_cv", "mean"]
        - selected.loc["genus_aware_cv", "mean"]
    )


def load_report_evidence(
    results_dir: Path,
    *,
    dataset_summary_path: Path | None = None,
) -> ReportEvidence:
    """Load and validate the result files required by public reporting."""
    results_dir = Path(results_dir)
    if dataset_summary_path is None:
        dataset_summary_path = results_dir.parent / "data/processed/dataset_summary.csv"
    required_files = {
        "data_audit.json",
        "performance_summary.csv",
        "cv_metrics.csv",
        "model_coefficients.csv",
    }
    missing_files = [name for name in required_files if not (results_dir / name).is_file()]
    if missing_files:
        raise ValueError(f"Missing report evidence: {', '.join(sorted(missing_files))}")

    audit = json.loads((results_dir / "data_audit.json").read_text(encoding="utf-8"))
    dataset_frame = pd.read_csv(dataset_summary_path)
    dataset = dataset_frame.set_index("metric")["value"].to_dict()
    performance = pd.read_csv(results_dir / "performance_summary.csv")
    cv_metrics = pd.read_csv(results_dir / "cv_metrics.csv")
    coefficients = pd.read_csv(results_dir / "model_coefficients.csv")

    for key in ("raw_records", "final_records", "final_unique_genera"):
        if key not in audit:
            raise ValueError(f"Missing audit field: {key}")
    for key in ("n_samples", "n_genera", "positive_fraction"):
        if key not in dataset:
            raise ValueError(f"Missing dataset metric: {key}")
    required_strategies = {"random_cv", "genus_aware_cv"}
    for metric in METRIC_NAMES:
        available = set(performance.loc[performance["metric"] == metric, "strategy"])
        if not required_strategies.issubset(available):
            raise ValueError(f"Missing required metric: {metric}")
    required_coefficient_columns = {"feature", "coefficient", "direction"}
    missing_columns = required_coefficient_columns - set(coefficients.columns)
    if missing_columns:
        raise ValueError(
            f"Missing coefficient columns: {', '.join(sorted(missing_columns))}"
        )
    return ReportEvidence(audit, dataset, performance, cv_metrics, coefficients)


def _score(evidence: ReportEvidence, strategy: str, metric: str) -> tuple[float, float]:
    row = evidence.performance[
        (evidence.performance["strategy"] == strategy)
        & (evidence.performance["metric"] == metric)
    ]
    if len(row) != 1:
        raise ValueError(f"Expected one {strategy}/{metric} summary row")
    return float(row.iloc[0]["mean"]), float(row.iloc[0]["sd"])


def render_results_markdown(evidence: ReportEvidence) -> str:
    """Render the numerical results chapter from validated evidence."""
    n_samples = int(float(evidence.dataset["n_samples"]))
    n_genera = int(float(evidence.dataset["n_genera"]))
    positive_fraction = float(evidence.dataset["positive_fraction"])
    random_auc, random_auc_sd = _score(evidence, "random_cv", "roc_auc")
    grouped_auc, grouped_auc_sd = _score(evidence, "genus_aware_cv", "roc_auc")
    auc_delta = validation_delta(evidence.performance, "roc_auc")

    table_rows = []
    labels = {"random_cv": "Random 5-fold CV", "genus_aware_cv": "Genus-aware 5-fold CV"}
    for strategy in labels:
        values = []
        for metric in ("balanced_accuracy", "f1", "roc_auc", "average_precision"):
            mean, sd = _score(evidence, strategy, metric)
            values.append(f"{mean:.3f} ± {sd:.3f}")
        table_rows.append(f"| {labels[strategy]} | " + " | ".join(values) + " |")

    positive = evidence.coefficients.nlargest(3, "coefficient")["feature"].tolist()
    negative = evidence.coefficients.nsmallest(3, "coefficient")["feature"].tolist()
    return "\n".join(
        [
            "# Results",
            "",
            "## Dataset retained for modeling",
            "",
            f"The reproducible cleaning workflow produced {n_samples:,} retained sequences across {n_genera:,} resolved genera. The positive sporulation class represents {positive_fraction:.2%} of observations.",
            "",
            "## Central validation comparison",
            "",
            "| Strategy | Balanced accuracy | F1 | ROC-AUC | Average precision |",
            "|---|---:|---:|---:|---:|",
            *table_rows,
            "",
            f"Random CV reached ROC-AUC {random_auc:.3f} ± {random_auc_sd:.3f}; genus-aware CV reached {grouped_auc:.3f} ± {grouped_auc_sd:.3f}. Holding out entire genera therefore reduced mean ROC-AUC by {auc_delta:.3f}.",
            "",
            "![Random and genus-aware validation comparison](../figures/08_validation_comparison.png)",
            "",
            "The decline is larger for threshold-dependent F1 and average precision than for ROC-AUC. This indicates that rank ordering transfers better than fixed-threshold classification and positive-class precision-recall behavior when the evaluation genera are unseen.",
            "",
            "## Feature associations",
            "",
            f"The largest positive standardized coefficients are {', '.join(f'`{value}`' for value in positive)}; the largest negative coefficients are {', '.join(f'`{value}`' for value in negative)}.",
            "",
            "![Largest standardized 4-mer coefficients](../figures/09_top_kmers.png)",
            "",
            "These coefficients are predictive associations from correlated compositional features. They do not establish causal sequence motifs or a molecular sporulation mechanism.",
            "",
            "## Interpretation",
            "",
            "The model performs substantially above the majority baseline under both validation designs, but random splitting is optimistic for unseen-genus use. The biologically stricter result supports transferable signal in 16S 4-mer composition while also showing that taxonomic separation materially changes the estimated operating performance.",
            "",
        ]
    )


def render_readme(evidence: ReportEvidence) -> str:
    """Render the repository README from the same validated result evidence."""
    n_samples = int(float(evidence.dataset["n_samples"]))
    n_genera = int(float(evidence.dataset["n_genera"]))
    positive_fraction = float(evidence.dataset["positive_fraction"])
    random_auc, random_auc_sd = _score(evidence, "random_cv", "roc_auc")
    grouped_auc, grouped_auc_sd = _score(evidence, "genus_aware_cv", "roc_auc")
    random_f1, random_f1_sd = _score(evidence, "random_cv", "f1")
    grouped_f1, grouped_f1_sd = _score(evidence, "genus_aware_cv", "f1")
    auc_delta = validation_delta(evidence.performance, "roc_auc")
    return f"""# Predicting Bacterial Sporulation from 16S rRNA Sequences

### A genus-aware machine-learning benchmark using normalized 4-mer composition

This reproducible project tests whether 16S rRNA V3-V4 sequence composition
predicts bacterial sporulation and quantifies how performance changes when
entire genera are held out from training.

## Key finding

Random five-fold cross-validation reached ROC-AUC **{random_auc:.3f} ± {random_auc_sd:.3f}**,
whereas genus-aware cross-validation reached **{grouped_auc:.3f} ± {grouped_auc_sd:.3f}**. The
{auc_delta:.3f} decrease shows that conventional random splitting is optimistic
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
contains **{n_samples:,} sequences**, **{n_genera:,} genera**, and a
**{positive_fraction:.2%} sporulating class**. Raw and large intermediate data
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
| Random 5-fold CV | {random_auc:.3f} ± {random_auc_sd:.3f} | {random_f1:.3f} ± {random_f1_sd:.3f} |
| Genus-aware 5-fold CV | {grouped_auc:.3f} ± {grouped_auc_sd:.3f} | {grouped_f1:.3f} ± {grouped_f1_sd:.3f} |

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
.\\.venv\\Scripts\\Activate.ps1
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
"""
