"""Compare the Rust and the Python node scorer on real input (TASKS.md R12).

    PYTHONPATH=. python scripts/compare_scorer_engines.py --tree-type rcrs \\
        tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz
    PYTHONPATH=. python scripts/compare_scorer_engines.py --tree mitoleaf_tree.json INPUT
    PYTHONPATH=. python scripts/compare_scorer_engines.py --fast-simulation

Each input is classified as ``evehap.classify`` classifies it, and every profile the
classifier scores on the way is scored by both engines (``evehap.core.scorer_engines``):
every node's score by the bits of its f64, its evaluated count, its rank and its tie group
(``docs/design/rust-core.md``, "What equal means"). On a tree with two scorers (mitoLeaf)
both are compared on every profile. ``--fast-simulation`` does the same for the fast
tier's slice of the truth simulation (``tests/test_truth/test_simulation_fast.py``), in
this process.

Prints the counts, a line a tree and a total, and exits 1 if anything differs or no node
score was compared.
"""

from __future__ import annotations

import argparse
import sys
import time

import evehap
from evehap.core.scorer_engines import Tally, comparing
from evehap.output.result import NO_CALL

#: The differences shown, of however many there are
SHOWN = 20


def _line(what: str, samples: int, not_ok: int, no_calls: int, tally: Tally, seconds: float) -> str:
    return (
        f"{what}: {samples} samples ({not_ok} not ok, {no_calls} no-calls), "
        f"{tally.profiles} profiles scored, {tally.scorings} scorings compared, "
        f"{tally.node_scores} node scores, {len(tally.differing)} differ; {seconds:.0f} s"
    )


def _files(args: argparse.Namespace) -> tuple[int, int]:
    """Compare on each input file; (node scores compared, differences)."""
    compared = differing = 0
    for path in args.inputs:
        start = time.monotonic()
        with comparing() as tally:
            rows = evehap.classify(path, tree_type=args.tree_type, tree=args.tree)
        not_ok = sum(row.status != "ok" for row in rows)
        no_calls = sum(row.haplogroup == NO_CALL for row in rows)
        what = f"{path} on {args.tree or args.tree_type}"
        print(_line(what, len(rows), not_ok, no_calls, tally, time.monotonic() - start))
        for difference in tally.differing[:SHOWN]:
            print(f"  {difference}")
        compared += tally.node_scores
        differing += len(tally.differing) + not_ok
    return compared, differing


def _fast_simulation() -> tuple[int, int]:
    """Compare on the fast tier's slice of the truth simulation, in this process."""
    from tests.test_truth.test_simulation_fast import FAST_CELLS, fast_nodes
    from tests.truth.simulation.run import batches, simulate
    from tests.truth.tree import TREE_TYPES

    start = time.monotonic()
    work = batches(TREE_TYPES, FAST_CELLS, fast_nodes, size=60)
    with comparing() as tally:
        rows = list(simulate(work, 1))
    errors = sum(row.outcome == "error" for row in rows)
    no_calls = sum(row.call == NO_CALL for row in rows)
    what = f"fast simulation slice on {', '.join(TREE_TYPES)}"
    print(_line(what, len(rows), errors, no_calls, tally, time.monotonic() - start))
    for difference in tally.differing[:SHOWN]:
        print(f"  {difference}")
    return tally.node_scores, len(tally.differing) + errors


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("inputs", nargs="*", help="files evehap classify reads")
    parser.add_argument("--tree-type", default=None, help="as evehap classify --tree-type")
    parser.add_argument("--tree", default=None, help="as evehap classify --tree")
    parser.add_argument(
        "--fast-simulation", action="store_true", help="the fast tier's simulation slice"
    )
    args = parser.parse_args()
    if not args.inputs and not args.fast_simulation:
        parser.error("give an input file or --fast-simulation")
    compared, differing = _files(args)
    if args.fast_simulation:
        more = _fast_simulation()
        compared, differing = compared + more[0], differing + more[1]
    print(f"total: {compared} node scores, {differing} differ or failed")
    return 0 if compared and not differing else 1


if __name__ == "__main__":
    sys.exit(main())
