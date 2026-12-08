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
from datetime import datetime, timezone
from pathlib import Path

from evehap.cli import TREE_TYPES
from evehap.core.phylotree import Phylotree
from validation.run_validation import file_sha256, scored, source_commit
from validation.scoring import Outcome, scoring_root_child, summarise


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="python -m validation.rescore", description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--tree-type", choices=sorted(TREE_TYPES), required=True)
    parser.add_argument("--tree", type=Path, help="a tree file instead of the bundled one")
    parser.add_argument("-o", "--output", required=True, type=Path)
    parser.add_argument("--source-commit")
    return parser


def main(argv: list[str] | None = None) -> int:
    """Write the re-scored results; 0 when written."""
    argv = sys.argv[1:] if argv is None else argv
    args = _parser().parse_args(argv)
    results = json.loads(args.results.read_text(encoding="utf-8"))
    tree_path = args.tree or Path(TREE_TYPES[args.tree_type]["tree"])
    recorded = results["provenance"]["tree"]["sha256"]
    if file_sha256(tree_path) != recorded:
        raise SystemExit(f"{tree_path}: sha256 differs from the tree the results record")
    tree = Phylotree.load(str(tree_path), str(TREE_TYPES[args.tree_type]["weights"]))
    root_child = scoring_root_child(tree)
    expected = {s["sample_id"]: s["expected"] for s in results["samples"]}
    samples = scored(results["samples"], expected, tree, root_child)
    provenance = {
        **results["provenance"],
        "rescored": {
            **source_commit(args.source_commit),
            "scoring_root_child": root_child,
            "arguments": argv,
            "date": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        },
    }
    rescored = {
        **results,
        "provenance": provenance,
        "summary": summarise(Outcome(s["outcome"]) for s in samples),
        "samples": samples,
    }
    args.output.write_text(json.dumps(rescored, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
