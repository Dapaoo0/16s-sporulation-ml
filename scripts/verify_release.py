"""Verify required artifacts, audit invariants, and public-report consistency."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
import sys
from typing import Callable

import matplotlib.image as mpimg
import numpy as np
import pandas as pd
import yaml

if __package__ in {None, ""}:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.evaluation import METRIC_NAMES, classification_metrics
from src.provenance import sha256_file
from src.reporting import load_report_evidence, render_readme, render_results_markdown


@dataclass(frozen=True)
class VerificationResult:
    name: str
    passed: bool
    message: str


REQUIRED_FILES = (
    "README.md",
    "CITATION.cff",
    "data/raw/manifest.json",
    "data/interim/sporulation.fasta",
    "data/interim/kmer4_features.npz",
    "data/processed/clean_sequences.csv.gz",
    "data/processed/dataset_summary.csv",
    "docs/06_RESULTS.md",
    "docs/07_LIMITATIONS.md",
    "results/data_audit.json",
    "results/cv_metrics.csv",
    "results/performance_summary.csv",
    "results/fold_assignments.csv",
    "results/model_coefficients.csv",
    "results/predictions_random_holdout.csv",
    "results/oof_predictions_random_cv.csv",
    "results/oof_predictions_group_cv.csv",
)


def _run_check(name: str, check: Callable[[], str]) -> VerificationResult:
    try:
        message = check()
    except Exception as exc:
        return VerificationResult(name, False, f"{name}: {exc}")
    return VerificationResult(name, True, f"{name}: {message}")


def verify_required_outputs(root: Path) -> list[VerificationResult]:
    """Return independent release-check results without stopping at first failure."""
    root = Path(root)
    results: list[VerificationResult] = []

    def required_files() -> str:
        missing = [relative for relative in REQUIRED_FILES if not (root / relative).is_file()]
        if missing:
            raise ValueError("missing " + ", ".join(missing))
        return f"{len(REQUIRED_FILES)} required artifacts exist"

    results.append(_run_check("required files", required_files))
    missing = {relative for relative in REQUIRED_FILES if not (root / relative).is_file()}

    def result_tables() -> str:
        metrics = pd.read_csv(root / "results/cv_metrics.csv")
        summary = pd.read_csv(root / "results/performance_summary.csv")
        coefficients = pd.read_csv(root / "results/model_coefficients.csv")
        required_metric_columns = {
            "strategy", "fold", "n_train", "n_valid", "n_train_genera",
            "n_valid_genera", *METRIC_NAMES, "tn", "fp", "fn", "tp",
        }
        if missing_columns := required_metric_columns - set(metrics.columns):
            raise ValueError(f"cv_metrics.csv missing columns {sorted(missing_columns)}")
        if metrics.empty or summary.empty or coefficients.empty:
            raise ValueError("one or more result tables are empty")
        numeric = metrics[[*METRIC_NAMES, "tn", "fp", "fn", "tp"]].to_numpy(float)
        if not np.isfinite(numeric).all():
            raise ValueError("cv_metrics.csv contains non-finite values")
        if not metrics[list(METRIC_NAMES)].apply(lambda column: column.between(0, 1)).all().all():
            raise ValueError("a metric lies outside [0, 1]")
        expected_strategies = {"random_cv", "genus_aware_cv"}
        if set(metrics["strategy"]) != expected_strategies:
            raise ValueError("unexpected or missing CV strategy")
        if metrics.groupby("strategy")["fold"].nunique().to_dict() != {
            "genus_aware_cv": 5,
            "random_cv": 5,
        }:
            raise ValueError("expected five folds for both strategies")
        return "schemas, nonempty tables, finite metrics, and fold counts pass"

    if not {"results/cv_metrics.csv", "results/performance_summary.csv", "results/model_coefficients.csv"} & missing:
        results.append(_run_check("result tables", result_tables))

    def grouped_folds() -> str:
        assignments = pd.read_csv(root / "results/fold_assignments.csv")
        grouped = assignments[assignments["strategy"] == "genus_aware_cv"]
        if grouped.empty:
            raise ValueError("no genus-aware assignments")
        if grouped["sample_id"].duplicated().any():
            raise ValueError("a sample appears in multiple genus-aware validation folds")
        if grouped.groupby("genus")["fold"].nunique().max() != 1:
            raise ValueError("genus overlap exists across grouped validation folds")
        if grouped.groupby("fold")["label"].nunique().min() != 2:
            raise ValueError("a grouped validation fold lacks both classes")
        total_classes = set(grouped["label"])
        for fold in sorted(grouped["fold"].unique()):
            training_labels = set(grouped.loc[grouped["fold"] != fold, "label"])
            if training_labels != total_classes:
                raise ValueError(f"grouped training complement for fold {fold} lacks a class")
        return "zero genus overlap and both classes in every grouped fold"

    if "results/fold_assignments.csv" not in missing:
        results.append(_run_check("grouped folds", grouped_folds))

    def predictions() -> str:
        expected = {
            "predictions_random_holdout.csv": 7563,
            "oof_predictions_random_cv.csv": 37811,
            "oof_predictions_group_cv.csv": 37811,
        }
        for filename, row_count in expected.items():
            frame = pd.read_csv(root / "results" / filename)
            if len(frame) != row_count:
                raise ValueError(f"{filename} has {len(frame)} rows, expected {row_count}")
            if frame["sample_id"].duplicated().any():
                raise ValueError(f"{filename} contains duplicate sample IDs")
            if not frame["probability"].between(0, 1).all():
                raise ValueError(f"{filename} contains an invalid probability")
        grouped_predictions = pd.read_csv(root / "results/oof_predictions_group_cv.csv")
        saved_metrics = pd.read_csv(root / "results/cv_metrics.csv")
        expected_metrics = saved_metrics[saved_metrics["strategy"] == "genus_aware_cv"].set_index("fold")
        for fold, subset in grouped_predictions.groupby("fold"):
            recalculated = classification_metrics(subset["label"], subset["probability"])
            for metric in METRIC_NAMES:
                if not np.isclose(recalculated[metric], expected_metrics.loc[fold, metric]):
                    raise ValueError(f"saved {metric} disagrees for grouped fold {fold}")
        return "probability ranges, exact row counts, and recalculated metrics pass"

    prediction_files = {
        "results/predictions_random_holdout.csv",
        "results/oof_predictions_random_cv.csv",
        "results/oof_predictions_group_cv.csv",
        "results/cv_metrics.csv",
    }
    if not prediction_files & missing:
        results.append(_run_check("predictions", predictions))

    def manifest_hashes() -> str:
        manifest = json.loads((root / "data/raw/manifest.json").read_text(encoding="utf-8"))
        sources = manifest.get("sources", [])
        if not sources:
            raise ValueError("manifest has no sources")
        for source in sources:
            path = root / source["local_path"]
            if not path.is_file():
                raise ValueError(f"manifest source missing: {source['local_path']}")
            if path.stat().st_size != int(source["bytes"]):
                raise ValueError(f"manifest size mismatch: {source['local_path']}")
            if sha256_file(path) != source["sha256"]:
                raise ValueError(f"manifest hash mismatch: {source['local_path']}")
        return f"{len(sources)} downloaded source hashes match"

    if "data/raw/manifest.json" not in missing:
        results.append(_run_check("source manifest", manifest_hashes))

    def figures() -> str:
        for number in range(1, 10):
            matches = list((root / "figures").glob(f"{number:02d}_*.png"))
            if len(matches) != 1:
                raise ValueError(f"expected one figure numbered {number:02d}")
            image = mpimg.imread(matches[0])
            if image.ndim not in (2, 3) or min(image.shape[:2]) < 400:
                raise ValueError(f"figure is unreadable or too small: {matches[0].name}")
        return "nine readable figures have adequate dimensions"

    results.append(_run_check("figures", figures))

    def notebooks() -> str:
        paths = sorted((root / "notebooks").glob("*.ipynb"))
        if len(paths) != 5:
            raise ValueError(f"expected five notebooks, found {len(paths)}")
        local_tokens = ("C:\\\\Users", "C:/Users/")
        for path in paths:
            document = json.loads(path.read_text(encoding="utf-8"))
            serialized = json.dumps(document)
            if any(token in serialized for token in local_tokens):
                raise ValueError(f"absolute local path in {path.name}")
            for cell in document.get("cells", []):
                if any(output.get("output_type") == "error" for output in cell.get("outputs", [])):
                    raise ValueError(f"error output in {path.name}")
        return "five notebooks parse without errors or absolute local paths"

    results.append(_run_check("notebooks", notebooks))

    def public_reports() -> str:
        evidence = load_report_evidence(root / "results")
        if (root / "README.md").read_text(encoding="utf-8") != render_readme(evidence):
            raise ValueError("README does not match saved result evidence")
        if (root / "docs/06_RESULTS.md").read_text(encoding="utf-8") != render_results_markdown(evidence):
            raise ValueError("results chapter does not match saved result evidence")
        citation = yaml.safe_load((root / "CITATION.cff").read_text(encoding="utf-8"))
        if citation.get("cff-version") != "1.2.0" or not citation.get("authors"):
            raise ValueError("CITATION.cff lacks required citation metadata")
        return "README, results chapter, and citation metadata are consistent"

    report_files = {"README.md", "CITATION.cff", "docs/06_RESULTS.md", "results/data_audit.json", "results/performance_summary.csv", "results/cv_metrics.csv", "results/model_coefficients.csv", "data/processed/dataset_summary.csv"}
    if not report_files & missing:
        results.append(_run_check("public reports", public_reports))

    return results


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    results = verify_required_outputs(root)
    failures = [result for result in results if not result.passed]
    for result in failures:
        print(f"FAIL: {result.message}")
    if failures:
        print(f"Release verification failed: {len(failures)} of {len(results)} checks failed")
        raise SystemExit(1)
    print(f"Release verification passed: {len(results)} checks")


if __name__ == "__main__":
    main()
