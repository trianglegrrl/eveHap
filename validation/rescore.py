"""Score a results file of ``validation.run_validation`` again, without running eveHap.

Usage:
    python -m validation.rescore RESULTS.json --tree-type rcrs|rsrs [--tree FILE] \\
        -o OUT.json [--source-commit SHA]

Each row's call and expected haplogroup are scored with the current scorer on the tree given,
whose sha256 must equal the one the results record. The original provenance is kept; the
re-scoring is recorded under ``provenance.rescored``.
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import UTC, datetime
from pathlib import Path

from evehap.cli import ROOT_CHOICES
from evehap.resources import TREE_TYPES
from validation.run_validation import (
    file_sha256,
    load_tree,
    read_expected,
    scored,
    source_commit,
    without_rows,
)
from validation.scoring import Outcome, scoring_root, summarise


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="python -m validation.rescore", description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--tree-type", choices=sorted(TREE_TYPES), required=True)
    parser.add_argument("--tree", type=Path, help="a tree file instead of the bundled one")
    parser.add_argument(
        "--root",
        choices=sorted(ROOT_CHOICES),
        help="the --tree file's root (default: the --root the results' run gave, if any)",
    )
    parser.add_argument("-o", "--output", required=True, type=Path)
    parser.add_argument("--source-commit")
    parser.add_argument("--expected", type=Path, help="score against this file instead")
    parser.add_argument("--expected-source", help="where --expected comes from")
    parser.add_argument("--sample-column", default="SampleID")
    parser.add_argument("--haplogroup-column", default="Haplogroup")
    parser.add_argument("--delimiter", default="\t")
    return parser


def _recorded_root(results: dict) -> str | None:
    """The ``--root`` the results' classify commands were given, or None."""
    command = results["provenance"]["commands"][0]
    return str(command[command.index("--root") + 1]) if "--root" in command else None


def _against(results: dict, args: argparse.Namespace) -> tuple[list[dict], dict, dict, set]:
    """The recorded rows, the expected haplogroups, the expected file's provenance (the
    results' own, or ``--expected``'s) and the expected samples that have a classify row. A sample in ``--expected`` whose call the results do
    not hold (not scored then, and not left without a row) is refused."""
    if args.expected is None:
        expected = {s["sample_id"]: s["expected"] for s in results["samples"]}
        called = set(expected) - set(results["expected_without_row"])
        return results["samples"], expected, results["provenance"]["expected"], called
    if not args.expected_source:
        raise SystemExit("--expected needs --expected-source")
    expected = read_expected(
        args.expected, args.sample_column, args.haplogroup_column, args.delimiter
    )
    rows = [s for s in results["samples"] if s["status"] != "no_row"]
    known = {s["sample_id"] for s in rows} | set(results["expected_without_row"])
    unknown = sorted(set(expected) - known)
    if unknown:
        raise SystemExit(f"no recorded call for: {', '.join(unknown[:10])}")
    rows = [r for r in rows if r["sample_id"] in expected]
    called = {r["sample_id"] for r in rows} - set(results["expected_without_row"])
    rows += without_rows(expected, rows, results.get("file_errors", []))
    source = {
        "path": str(args.expected),
        "sha256": file_sha256(args.expected),
        "source": args.expected_source,
    }
    return rows, expected, source, called


def main(argv: list[str] | None = None) -> int:
    """Write the re-scored results; 0 when written."""
    argv = sys.argv[1:] if argv is None else argv
    args = _parser().parse_args(argv)
    results = json.loads(args.results.read_text(encoding="utf-8"))
    tree_path = args.tree or Path(TREE_TYPES[args.tree_type]["tree"])
    recorded = results["provenance"]["tree"]["sha256"]
    if file_sha256(tree_path) != recorded:
        raise SystemExit(f"{tree_path}: sha256 differs from the tree the results record")
    root = args.root or _recorded_root(results)
    tree = load_tree(tree_path, Path(TREE_TYPES[args.tree_type]["weights"]), root)
    scored_root = scoring_root(tree)
    rows, expected, expected_source, called = _against(results, args)
    samples = scored(rows, expected, tree, scored_root)
    provenance = {
        **results["provenance"],
        "expected": expected_source,
        "rescored": {
            "original_expected": results["provenance"]["expected"],
            **source_commit(args.source_commit),
            "scoring_root": scored_root,
            "arguments": argv,
            "date": datetime.now(UTC).isoformat(timespec="seconds"),
        },
    }
    rescored = {
        **results,
        "provenance": provenance,
        "summary": summarise(Outcome(s["outcome"]) for s in samples),
        "expected_without_row": sorted(set(expected) - called),
        "samples": samples,
    }
    args.output.write_text(json.dumps(rescored, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
