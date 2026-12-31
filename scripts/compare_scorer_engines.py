"""Compare the Rust and the Python node scorer on real input (TASKS.md R12).

    PYTHONPATH=. python scripts/compare_scorer_engines.py --tree-type rcrs \\
        tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz
    PYTHONPATH=. python scripts/compare_scorer_engines.py --tree mitoleaf_tree.json INPUT
    PYTHONPATH=. python scripts/compare_scorer_engines.py --fast-simulation
    PYTHONPATH=. python scripts/compare_scorer_engines.py --simulation --shard 1/200 --out DIR
    PYTHONPATH=. python scripts/compare_scorer_engines.py --merge DIR

Each input is classified as ``evehap.classify`` classifies it, and every profile the
classifier scores on the way is scored by both engines (``evehap.core.scorer_engines``):
every node's score by the bits of its f64, its evaluated count, its rank and its tie
group, and the list ``score_all`` returns, name by name and score by score to the bit
(``docs/design/rust-core.md``, "What equal means"). The list each ``score_all`` of the
run returned is compared too, with the one its engine makes from the profile itself, so
answers handed to it that are not the profile's are seen (TASKS.md R15). On a tree with
two scorers (mitoLeaf) both are compared on every profile. ``--fast-simulation`` does the same for the fast
tier's slice of the truth simulation (``tests/test_truth/test_simulation_fast.py``), in
this process.

``--simulation --shard I/N --out DIR`` does it for one shard of the whole truth
simulation (80,000 samples), in this process, and writes the shard's tally to DIR;
``--merge DIR`` sums the shards and fails if one is missing, if any difference was found,
or if the shards did not all compare the two engines in the same way
(``tests/truth/simulation/engine_shards.py``). On a machine with 44 cores:

    mkdir -p DIR
    seq 1 200 | xargs -P 40 -I{} sh -c 'PYTHONPATH=. python \\
        scripts/compare_scorer_engines.py --simulation --shard {}/200 --out DIR \\
        > DIR/log-{}.txt 2>&1'
    PYTHONPATH=. python scripts/compare_scorer_engines.py --merge DIR

Prints the counts, a line a tree and a total, and exits 1 if anything differs or no node
score was compared.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path
from typing import Any

import evehap
from evehap.core.scorer_engines import Tally, comparing
from evehap.output.result import NO_CALL

#: The differences shown, of however many there are
SHOWN = 20


def _line(what: str, samples: int, not_ok: int, no_calls: int, tally: Tally, seconds: float) -> str:
    return (
        f"{what}: {samples} samples ({not_ok} not ok, {no_calls} no-calls), "
        f"{tally.profiles} profiles scored, {tally.scorings} scorings compared, "
        f"{tally.node_scores} node scores and {tally.ranked} ranked entries, "
        f"{tally.returned} entries of the lists returned, "
        f"{len(tally.differing)} differ; {seconds:.0f} s"
    )


def _files(args: argparse.Namespace) -> tuple[int, int, int]:
    """Compare on each input file; (node scores, ranked entries, differences)."""
    compared = ranked = differing = 0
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
        ranked += tally.ranked
        differing += len(tally.differing) + not_ok
    return compared, ranked, differing


def _fast_simulation() -> tuple[int, int, int]:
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
    return tally.node_scores, tally.ranked, len(tally.differing) + errors


def _counts(record: dict[str, Any]) -> str:
    """A shard's record, or the shards' sum, in a line."""
    engines = record["engines"]
    return (
        f"{record['samples']} samples ({record['errors']} not ok, {record['no_calls']} "
        f"no-calls), {record['profiles']} profiles scored, {record['scorings']} scorings "
        f"compared, {record['node_scores']} node scores and {record['ranked']} ranked "
        f"entries, {record['differences']} differ {record['kinds']}; engines compared "
        f"{' and '.join(engines['compared'])}, calls made with "
        f"{' and '.join(engines['calling'])}; evehap {engines['evehap']}, _core "
        f"{engines['core']}; {record['seconds']:.0f} s"
    )


def _shard(text: str, out: Path) -> int:
    """Compare on one shard of the whole truth simulation and write its tally; the exit."""
    from tests.truth.simulation import engine_shards

    shard = engine_shards.parse_shard(text)
    work = engine_shards.full_work()
    record = engine_shards.run_shard(work, shard, engine_shards.full_grid(), out)
    print(f"shard {shard.number} of {shard.of}: {_counts(record)}")
    for difference in record["shown"]:
        print(f"  {difference}")
    sound = record["node_scores"] and not record["differences"] and not record["errors"]
    return 0 if sound else 1


def _merge(directory: Path) -> int:
    """Sum the shards in ``directory``; the exit, 1 unless they are a whole comparison
    without a difference."""
    from tests.truth.simulation import engine_shards

    merged = engine_shards.merge(directory)
    if merged.totals:
        totals = merged.totals
        print(f"{totals['shards']} shards of {totals['of']}: {_counts(totals)}")
    for problem in merged.problems:
        print(f"  NOT A PROOF: {problem}")
    return 1 if merged.problems else 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("inputs", nargs="*", help="files evehap classify reads")
    parser.add_argument("--tree-type", default=None, help="as evehap classify --tree-type")
    parser.add_argument("--tree", default=None, help="as evehap classify --tree")
    parser.add_argument(
        "--fast-simulation", action="store_true", help="the fast tier's simulation slice"
    )
    parser.add_argument(
        "--simulation", action="store_true", help="a shard of the whole truth simulation"
    )
    parser.add_argument("--shard", default=None, metavar="I/N", help="with --simulation")
    parser.add_argument("--out", type=Path, default=None, metavar="DIR", help="with --simulation")
    parser.add_argument("--merge", type=Path, default=None, metavar="DIR", help="sum the shards")
    args = parser.parse_args()
    if args.merge is not None:
        return _merge(args.merge)
    if args.simulation:
        if args.shard is None or args.out is None:
            parser.error("--simulation takes --shard I/N and --out DIR")
        try:
            return _shard(args.shard, args.out)
        except ValueError as error:
            parser.error(str(error))
    if not args.inputs and not args.fast_simulation:
        parser.error("give an input file, --fast-simulation, --simulation or --merge")
    compared, ranked, differing = _files(args)
    if args.fast_simulation:
        more = _fast_simulation()
        compared, ranked, differing = compared + more[0], ranked + more[1], differing + more[2]
    print(
        f"total: {compared} node scores and {ranked} ranked entries, "
        f"{differing} differ or failed"
    )
    return 0 if compared and not differing else 1


if __name__ == "__main__":
    sys.exit(main())
