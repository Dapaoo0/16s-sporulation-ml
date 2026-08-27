"""Generate the public results chapter from saved machine-readable evidence."""

from __future__ import annotations

import argparse
from pathlib import Path

from _bootstrap import ROOT
from src.reporting import load_report_evidence, render_readme, render_results_markdown


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "docs/06_RESULTS.md")
    parser.add_argument("--readme", type=Path, default=ROOT / "README.md")
    parser.add_argument("--check", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    evidence = load_report_evidence(ROOT / "results")
    rendered = render_results_markdown(evidence)
    readme = render_readme(evidence)
    if args.check:
        current = args.output.read_text(encoding="utf-8")
        current_readme = args.readme.read_text(encoding="utf-8")
        if current != rendered or current_readme != readme:
            raise SystemExit(f"Generated report is stale: {args.output.relative_to(ROOT)}")
        print("Generated report and README match saved evidence")
        return
    args.output.write_text(rendered, encoding="utf-8")
    args.readme.write_text(readme, encoding="utf-8")
    print(
        f"Generated: {args.output.relative_to(ROOT)}, "
        f"{args.readme.relative_to(ROOT)}"
    )


if __name__ == "__main__":
    main()
