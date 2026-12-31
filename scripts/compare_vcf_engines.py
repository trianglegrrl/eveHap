"""Compare the fast and the reference VCF reader on real and hand-made input (TASKS.md R17).

    PYTHONPATH=. python scripts/compare_vcf_engines.py --tree-type rcrs INPUT.vcf.gz
    PYTHONPATH=. python scripts/compare_vcf_engines.py --tree mitoleaf_tree.json INPUT.vcf
    PYTHONPATH=. python scripts/compare_vcf_engines.py --include-filtered INPUT.vcf
    PYTHONPATH=. python scripts/compare_vcf_engines.py --generated --lines

Each input is classified as ``evehap.classify`` classifies it, once with each reader. In
the run with the fast reader every pass over the records is also made by the reference
reader and the two are compared on everything the pass leaves for a sample
(``evehap.adapters.vcf_engines``): every attribute of the profile and the order of its
observations, the count of called records, the calls kept by position and the ALTs
disputed; a failed sample by its words, a refused file by its exception type and message.
The two runs' rows are then compared on every field but ``provenance``.

``--generated`` compares the readers on the VCFs written by hand
(``tests/vcf_cell_cases.py``), with a line for each. ``--lines`` prints, for every line of
the fast reader's code, how many of the passes compared reached it (Python 3.12 or later).

Prints the counts, a line an input and a total, and exits 1 if anything differs, if a line
of the fast reader was reached by no hand-made VCF, or if nothing was compared.
"""

from __future__ import annotations

import argparse
import dataclasses
import os
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import evehap
from evehap.adapters.vcf import VCFAdapter
from evehap.adapters.vcf_engines import Tally, comparing, fast_lines, unreached
from evehap.adapters.vcf_switch import ENGINE_ENV, FAST, REFERENCE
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
        return evehap.classify(
            path,
            tree_type=args.tree_type,
            tree=args.tree,
            include_filtered=args.include_filtered,
            callable_bed=args.callable_bed,
        )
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


def _counts(tally: Tally) -> str:
    return (
        f"{tally.passes} passes made by both readers ({tally.refusals_equal} refused alike), "
        f"{tally.samples} samples, {tally.profiles_equal} profiles equal, "
        f"{tally.errors_equal} failed alike, {len(tally.differing)} differ {dict(tally.kinds)}"
    )


def _show(tally: Tally) -> None:
    for difference in tally.differing[:SHOWN]:
        print(f"  {difference}")


def _files(args: argparse.Namespace) -> tuple[int, int]:
    """Compare on each input file; (samples and calls compared, differences)."""
    compared = differing = 0
    filtered = " with --include-filtered" if args.include_filtered else ""
    for path in args.inputs:
        start = time.monotonic()
        with comparing() as tally:
            by_fast = _classified(path, args, FAST)
        by_reference = _classified(path, args, REFERENCE)
        calls = _differing_calls(by_reference, by_fast)
        not_ok = sum(row.status != "ok" for row in by_fast)
        no_calls = sum(row.haplogroup == NO_CALL for row in by_fast)
        print(
            f"{path} on {args.tree or args.tree_type}{filtered}: {_counts(tally)}; "
            f"{len(by_fast)} calls ({not_ok} not ok, {no_calls} no-calls), {len(calls)} differ; "
            f"{time.monotonic() - start:.0f} s"
        )
        _show(tally)
        for difference in calls[:SHOWN]:
            print(f"  {difference}")
        compared += tally.samples + tally.refusals_equal + len(by_fast)
        differing += len(tally.differing) + len(calls)
    return compared, differing


def _generated(args: argparse.Namespace) -> tuple[int, int]:
    """Compare on the hand-made VCFs; (samples and refusals compared, differences and
    lines of the fast reader that none reached)."""
    from tests.vcf_cell_cases import cases

    total = Tally()
    compared = differing = 0
    with tempfile.TemporaryDirectory() as directory:
        for case in cases():
            adapter = VCFAdapter(str(RCRS_FASTA), **case.adapter_options(Path(directory)))
            adapter.engine = FAST
            with comparing() as tally:
                try:
                    list(adapter.extract_profiles(case.write(Path(directory))))
                except ValueError:  # a file refused whole: the refusals were compared
                    pass
            print(f"  {case.name}: {_counts(tally)}")
            _show(tally)
            compared += tally.samples + tally.refusals_equal
            differing += len(tally.differing)
            if total.paths is not None and tally.paths is not None:
                total.paths.update(tally.paths)
    print(f"hand-made VCFs: {compared} samples and refusals compared, {differing} differ")
    return compared, differing + _lines(total, args.lines)


def _failing_only(lines: dict[str, str]) -> set[str]:
    """The lines of the fast reader that no VCF reaches without a fault put into eveHap
    (``tests/test_vcf_engines.py`` puts them in): the handler for an ALT that cannot be
    keyed, and the passing over of a sample that has failed when the pass ends."""
    names = list(lines)
    handler = next(i for i, name in enumerate(names) if lines[name].startswith("except Exception"))
    passed_over = next(n for n in names if "settle" in n and lines[n] == "continue")
    return {names[handler], names[handler + 1], passed_over}


def _lines(tally: Tally, shown: bool) -> int:
    """Print the lines of the fast reader no pass reached (every line and its count of
    passes if ``shown``); how many were not reached, but for ``_failing_only``."""
    if tally.paths is None:
        print("  lines of the fast reader reached: not counted before Python 3.12")
        return 0
    lines = fast_lines()
    missed = unreached(tally)
    excused = {f"{name}  {lines[name]}" for name in _failing_only(lines)}
    print(
        f"  lines of the fast reader: {len(lines)}, reached by no pass: {len(missed)}, of "
        f"them reached only by a sample made to fail: {len(excused & set(missed))}"
    )
    for line in missed:
        print(f"    NOT REACHED: {line}")
    if shown:
        for name, text in lines.items():
            print(f"  {tally.paths[name]:7d}  {name}  {text}")
    return len(set(missed) - excused)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("inputs", nargs="*", help="VCF files evehap classify reads")
    parser.add_argument("--tree-type", default=None, help="as evehap classify --tree-type")
    parser.add_argument("--tree", default=None, help="as evehap classify --tree")
    parser.add_argument(
        "--include-filtered", action="store_true", help="as evehap classify --include-filtered"
    )
    parser.add_argument("--callable-bed", default=None, help="as evehap classify --callable-bed")
    parser.add_argument("--generated", action="store_true", help="the VCFs written by hand")
    parser.add_argument("--lines", action="store_true", help="the passes that reach each line")
    args = parser.parse_args()
    if not args.inputs and not args.generated:
        parser.error("give an input file or --generated")
    compared, differing = _files(args)
    if args.generated:
        more = _generated(args)
        compared, differing = compared + more[0], differing + more[1]
    print(f"total: {compared} samples and calls compared, {differing} differ or not reached")
    return 0 if compared and not differing else 1


if __name__ == "__main__":
    sys.exit(main())
