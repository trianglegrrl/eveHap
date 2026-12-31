"""Compare the fast and the reference FASTA reader on real and generated input (TASKS.md R13).

    PYTHONPATH=. python scripts/compare_fasta_engines.py --tree-type rcrs \\
        tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz
    PYTHONPATH=. python scripts/compare_fasta_engines.py --tree mitoleaf_tree.json INPUT
    PYTHONPATH=. python scripts/compare_fasta_engines.py --generated 12 --slow --lines
    PYTHONPATH=. python scripts/compare_fasta_engines.py --fast-simulation

Each input is classified as ``evehap.classify`` classifies it, once with each reader. In
the run with the fast reader every record is also read by the reference reader and the two
are compared on the whole profile (``evehap.adapters.fasta_engines``): every attribute and
the order of its observations, or the refusal's exception type and message. The two runs'
rows are then compared on every field but ``provenance``.

``--generated N`` compares the readers on N generated records of each kind and on the
alignments written by hand (``tests/fasta_records.py``; ``--slow`` adds the kinds that
take seconds a record), with a count for each kind. ``--lines`` prints, for every line of
the fast reader's code, how many of the records compared reached it (Python 3.12 or later).

``--fast-simulation`` compares them on every FASTA record of the fast tier's slice of the
truth simulation (``tests/test_truth/test_simulation_fast.py``), in this process.

Prints the counts, a line an input and a total, and exits 1 if anything differs, if a
line of the fast reader was reached by no generated record, or if nothing was compared.
"""

from __future__ import annotations

import argparse
import dataclasses
import os
import sys
import time
from collections import Counter
from typing import Any

import evehap
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_engines import (
    Tally,
    compare,
    compare_call,
    comparing,
    fast_lines,
    unreached,
)
from evehap.adapters.fasta_switch import ENGINE_ENV, FAST, REFERENCE
from evehap.core.profile import AlleleProfile
from evehap.output.result import NO_CALL, HaplogroupResult
from evehap.resources import RCRS_FASTA

#: The differences shown, of however many there are
SHOWN = 20
#: The field of a row that says what made it, not what was called
PROVENANCE = "provenance"


def _classified(path: str, args: argparse.Namespace, engine: str) -> list[HaplogroupResult]:
    """``path``'s rows with the reader ``engine``, whatever the environment names."""
    before = os.environ.get(ENGINE_ENV)
    os.environ[ENGINE_ENV] = engine
    try:
        return evehap.classify(path, tree_type=args.tree_type, tree=args.tree)
    finally:
        if before is None:
            del os.environ[ENGINE_ENV]
        else:
            os.environ[ENGINE_ENV] = before


def _call(row: HaplogroupResult) -> dict[str, Any]:
    """Every field of a row but its provenance."""
    return {
        field.name: getattr(row, field.name)
        for field in dataclasses.fields(row)
        if field.name != PROVENANCE
    }


def _differing_calls(ours: list[HaplogroupResult], theirs: list[HaplogroupResult]) -> list[str]:
    """Each row of the two runs that differs, by its place and sample."""
    if len(ours) != len(theirs):
        return [f"{len(ours)} rows with the reference reader, {len(theirs)} with the fast one"]
    found = []
    for place, (one, other) in enumerate(zip(ours, theirs, strict=True)):
        mine, yours = _call(one), _call(other)
        if mine != yours or repr(mine) != repr(yours):
            names = [name for name in mine if repr(mine[name]) != repr(yours[name])]
            found.append(f"row {place} ({one.sample_id}): {', '.join(names)}")
    return found


def _show(tally: Tally) -> None:
    for difference in tally.differing[:SHOWN]:
        print(f"  {difference}")


def _files(args: argparse.Namespace) -> tuple[int, int]:
    """Compare on each input file; (records and calls compared, differences)."""
    compared = differing = 0
    for path in args.inputs:
        start = time.monotonic()
        with comparing() as tally:
            by_fast = _classified(path, args, FAST)
        by_reference = _classified(path, args, REFERENCE)
        calls = _differing_calls(by_reference, by_fast)
        not_ok = sum(row.status != "ok" for row in by_fast)
        no_calls = sum(row.haplogroup == NO_CALL for row in by_fast)
        print(
            f"{path} on {args.tree or args.tree_type}: {tally.records} records read by both "
            f"readers, {tally.profiles_equal} profiles equal, {tally.refusals_equal} refusals "
            f"equal, {len(tally.differing)} differ {dict(tally.kinds)}; {len(by_fast)} calls "
            f"({not_ok} not ok, {no_calls} no-calls), {len(calls)} differ; "
            f"{time.monotonic() - start:.0f} s"
        )
        _show(tally)
        for difference in calls[:SHOWN]:
            print(f"  {difference}")
        compared += tally.records + len(by_fast)
        differing += len(tally.differing) + len(calls)
    return compared, differing


def _generated(args: argparse.Namespace) -> tuple[int, int]:
    """Compare on the generated records; (records compared, differences and lines of the
    fast reader that none reached)."""
    from tests.fasta_records import aligned_by_hand, records

    start = time.monotonic()
    tally = Tally()
    adapters = {
        force: FASTAAdapter(str(RCRS_FASTA), force_alignment=force) for force in (False, True)
    }
    kinds: Counter[str] = Counter()
    refused: Counter[str] = Counter()
    for record in records(args.generated, seed=args.seed, slow=args.slow):
        before = tally.refusals_equal
        compare(adapters[record.force], record.name, record.sequence, tally)
        kinds[record.kind] += 1
        refused[record.kind] += tally.refusals_equal - before
    for aligned in aligned_by_hand():

        def call(adapter: FASTAAdapter, given: Any = aligned) -> AlleleProfile:
            return adapter._extract_variants_from_alignment(
                given.aligned_ref,
                given.aligned_sample,
                given.name,
                given.rotation,
                given.fragment,
                given.unknown,
            )

        compare_call(adapters[False], aligned.name, call, tally)
        kinds[aligned.kind] += 1
    print(
        f"generated (seed {args.seed}): {tally.records} records in {len(kinds)} kinds, "
        f"{tally.profiles_equal} profiles equal, {tally.refusals_equal} refusals equal, "
        f"{len(tally.differing)} differ {dict(tally.kinds)}; {time.monotonic() - start:.0f} s"
    )
    _show(tally)
    for kind, count in kinds.items():
        print(f"  {kind}: {count} records, {refused[kind]} refused by both")
    return tally.records, len(tally.differing) + _lines(tally, args.lines)


def _fast_simulation() -> tuple[int, int]:
    """Compare on the fast tier's slice of the truth simulation, in this process;
    (records compared, differences and samples that failed)."""
    from tests.test_truth.test_simulation_fast import FAST_CELLS, fast_nodes
    from tests.truth.simulation.run import batches, simulate
    from tests.truth.tree import TREE_TYPES

    start = time.monotonic()
    work = batches(TREE_TYPES, FAST_CELLS, fast_nodes, size=60)
    with comparing() as tally:
        rows = list(simulate(work, 1))
    errors = sum(row.outcome == "error" for row in rows)
    print(
        f"fast simulation slice on {', '.join(TREE_TYPES)}: {len(rows)} samples ({errors} not "
        f"ok), of them {tally.records} FASTA records read by both readers, "
        f"{tally.profiles_equal} profiles equal, {tally.refusals_equal} refusals equal, "
        f"{len(tally.differing)} differ {dict(tally.kinds)}; {time.monotonic() - start:.0f} s"
    )
    _show(tally)
    return tally.records, len(tally.differing) + errors


def _lines(tally: Tally, shown: bool) -> int:
    """Print the lines of the fast reader no record reached (every line and its count of
    records if ``shown``); how many were not reached."""
    if tally.paths is None:
        print("  lines of the fast reader reached: not counted before Python 3.12")
        return 0
    lines = fast_lines()
    missed = unreached(tally)
    print(f"  lines of the fast reader: {len(lines)}, reached by no record: {len(missed)}")
    for line in missed:
        print(f"    NOT REACHED: {line}")
    if shown:
        for name, text in lines.items():
            print(f"  {tally.paths[name]:7d}  {name}  {text}")
    return len(missed)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("inputs", nargs="*", help="FASTA files evehap classify reads")
    parser.add_argument("--tree-type", default=None, help="as evehap classify --tree-type")
    parser.add_argument("--tree", default=None, help="as evehap classify --tree")
    parser.add_argument(
        "--generated", type=int, default=0, metavar="N", help="N generated records of each kind"
    )
    parser.add_argument("--seed", type=int, default=13, help="the generator's seed")
    parser.add_argument("--slow", action="store_true", help="the slow kinds too")
    parser.add_argument("--lines", action="store_true", help="the records that reach each line")
    parser.add_argument(
        "--fast-simulation", action="store_true", help="the fast tier's simulation slice"
    )
    args = parser.parse_args()
    if not args.inputs and not args.generated and not args.fast_simulation:
        parser.error("give an input file, --generated N or --fast-simulation")
    compared, differing = _files(args)
    for wanted, run in (
        (args.generated, lambda: _generated(args)),
        (args.fast_simulation, _fast_simulation),
    ):
        if wanted:
            more = run()
            compared, differing = compared + more[0], differing + more[1]
    print(f"total: {compared} records and calls compared, {differing} differ or not reached")
    return 0 if compared and not differing else 1


if __name__ == "__main__":
    sys.exit(main())
