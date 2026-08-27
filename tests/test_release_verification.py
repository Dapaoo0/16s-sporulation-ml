from pathlib import Path

from scripts.verify_release import verify_required_outputs


ROOT = Path(__file__).resolve().parents[1]


def test_verify_required_outputs_reports_missing_artifact(tmp_path):
    results = verify_required_outputs(tmp_path)
    failures = [result for result in results if not result.passed]

    assert any("results/cv_metrics.csv" in result.message for result in failures)


def test_current_repository_passes_release_verification():
    results = verify_required_outputs(ROOT)

    assert all(result.passed for result in results), [
        result.message for result in results if not result.passed
    ]


def test_release_verification_detects_readme_metric_mismatch(tmp_path):
    import shutil

    for relative in ("README.md", "CITATION.cff", "docs/06_RESULTS.md", "results", "data/processed", "figures", "notebooks"):
        source = ROOT / relative
        destination = tmp_path / relative
        if source.is_dir():
            shutil.copytree(source, destination)
        else:
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, destination)
    (tmp_path / "data/raw").mkdir(parents=True)
    shutil.copy2(ROOT / "data/raw/manifest.json", tmp_path / "data/raw/manifest.json")
    readme = (tmp_path / "README.md").read_text(encoding="utf-8")
    (tmp_path / "README.md").write_text(
        readme.replace("0.989 ± 0.002", "0.500 ± 0.002", 1),
        encoding="utf-8",
    )

    results = verify_required_outputs(tmp_path)

    assert any(
        not result.passed and "README" in result.message for result in results
    )
