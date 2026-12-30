"""Read a recorded depth run (``depth_run``'s ``calls.tsv.gz``) as a report.

    PYTHONPATH=. python -m tests.truth.simulation.depth_report DIR/calls.tsv.gz

For every candidate, by tree (and both) and by complete or other input (and all): exact
calls; ancestors, with those 1, 2, 3 and 4 or more steps above the truth; descendants of
the truth the sample does not show; no call; another lineage; and wrong calls (descendant
or other lineage, ``tests.truth.outcome``'s ``wrong``) labelled high. Then the samples
each candidate moves against ``current``, by direction. A candidate is applied only to
complete input (``depth_rules.is_complete``), so it moves nothing in the rest; the last
table shows what each would do there if it were applied, from the ``raw_*`` columns.
"""

from __future__ import annotations

import sys
from collections import Counter
from collections.abc import Mapping, Sequence
from pathlib import Path

from tests.truth.simulation.depth_outcome import (
    ANCESTOR,
    DESCENDANT,
    ERROR,
    EXACT,
    NO_CALL,
    WRONG,
    WRONG_LINEAGE,
)
from tests.truth.simulation.depth_rules import RULES
from tests.truth.simulation.grid import ALL_CELLS

CONTROL = "current"
COMPLETE, OTHER, ALL = "complete", "other", "all"
BOTH = "both"
#: Steps above the truth an ancestor is counted under
STEP_FIELDS = ("anc1", "anc2", "anc3", "anc4+")
_HEADER = (
    f"{'':8s} {'n':>6s} {'exact':>6s} {'anc':>6s} {'+1':>5s} {'+2':>5s} {'+3':>5s} {'+4..':>5s} "
    f"{'desc':>5s} {'NA':>5s} {'other':>5s} {'w-hi':>5s} {'err':>4s}"
)


def _keys(row: Mapping[str, str], candidate: str) -> list[tuple[str, str, str]]:
    """The (candidate, tree, part) cells a row counts in."""
    part = COMPLETE if row["complete"] == "yes" else OTHER
    return [(candidate, tree, p) for tree in (row["tree"], BOTH) for p in (part, ALL)]


def tally(rows: Sequence[Mapping[str, str]], raw: bool = False) -> dict[tuple, Counter]:
    """(candidate, tree or ``both``, ``complete``, ``other`` or ``all``) -> counts: ``n``,
    each class of ``depth_outcome``, ``anc1`` to ``anc4+`` and ``wrong_high``. With
    ``raw``, of each candidate's own walk, applied or not."""
    prefix = "raw_" if raw else ""
    counts: dict[tuple, Counter] = {}
    for row in rows:
        outcome = row[prefix + "outcome"]
        fields = ["n", outcome]
        if outcome == ANCESTOR:
            fields.append(STEP_FIELDS[min(int(row[prefix + "steps"]), 4) - 1])
        if outcome in WRONG and row[prefix + "quality"] == "high":
            fields.append("wrong_high")
        for key in _keys(row, row["candidate"]):
            counts.setdefault(key, Counter()).update(fields)
    return counts


def _direction(before: Mapping[str, str], after: Mapping[str, str]) -> tuple[str, str]:
    """(class under ``current``, class under the candidate); an ancestor that stays an
    ancestor is ``ancestor, nearer`` or ``ancestor, further``, any other class that stays
    is marked ``other node``."""
    was, now = before["outcome"], after["outcome"]
    if was != now:
        return was, now
    if was == ANCESTOR and before["steps"] != after["steps"]:
        nearer = int(after["steps"]) < int(before["steps"])
        return was, f"{ANCESTOR}, {'nearer' if nearer else 'further'}"
    return was, f"{now}, other node"


def moves(rows: Sequence[Mapping[str, str]]) -> dict[tuple, Counter]:
    """(candidate, tree, part) as ``tally`` -> (from, to) -> samples whose applied call is
    not ``current``'s. A candidate that moves nothing in a cell has no entry for it."""
    control = {(r["tree"], r["cell"], r["node"]): r for r in rows if r["candidate"] == CONTROL}
    counts: dict[tuple, Counter] = {}
    for row in rows:
        before = control[(row["tree"], row["cell"], row["node"])]
        if row["candidate"] == CONTROL or row["call"] == before["call"]:
            continue
        for key in _keys(row, row["candidate"]):
            counts.setdefault(key, Counter())[_direction(before, row)] += 1
    return counts


def control(rows: Sequence[Mapping[str, str]]) -> tuple[int, int]:
    """(samples, samples where ``current``'s own walk is not eveHap's call)."""
    own = [r for r in rows if r["candidate"] == CONTROL]
    return len(own), sum(1 for r in own if r["raw_call"] != r["evehap"])


def cell_split(rows: Sequence[Mapping[str, str]]) -> dict[tuple[str, str], tuple[int, int]]:
    """(tree, cell) -> (complete samples, samples)."""
    split: dict[tuple[str, str], list[int]] = {}
    for row in rows:
        if row["candidate"] != CONTROL:
            continue
        found = split.setdefault((row["tree"], row["cell"]), [0, 0])
        found[0] += row["complete"] == "yes"
        found[1] += 1
    return {key: (complete, n) for key, (complete, n) in split.items()}


def _line(name: str, c: Counter) -> str:
    return (
        f"{name:8s} {c['n']:6d} {c[EXACT]:6d} {c[ANCESTOR]:6d} {c['anc1']:5d} {c['anc2']:5d} "
        f"{c['anc3']:5d} {c['anc4+']:5d} {c[DESCENDANT]:5d} {c[NO_CALL]:5d} "
        f"{c[WRONG_LINEAGE]:5d} {c['wrong_high']:5d} {c[ERROR]:4d}"
    )


def _tables(counts: Mapping[tuple, Counter], parts: Sequence[str], trees: Sequence[str]) -> list:
    lines: list[str] = []
    for part in parts:
        for tree in trees:
            if not any((name, tree, part) in counts for name in RULES):
                continue
            lines += ["", f"{part} input, tree {tree}", _HEADER]
            lines += [_line(name, counts.get((name, tree, part), Counter())) for name in RULES]
    return lines


def _split_lines(rows: Sequence[Mapping[str, str]], trees: Sequence[str]) -> list[str]:
    split = cell_split(rows)
    order = {cell: i for i, cell in enumerate(ALL_CELLS)}
    cells = sorted({cell for _, cell in split}, key=lambda c: (order.get(c, len(order)), c))
    lines = [f"{'cell':20s} " + " ".join(f"{tree + ' complete/n':>18s}" for tree in trees)]
    for cell in cells:
        found = [split.get((tree, cell), (0, 0)) for tree in trees]
        lines.append(f"{cell:20s} " + " ".join(f"{f'{c}/{n}':>18s}" for c, n in found))
    whole = sum(1 for complete, n in split.values() if complete == n)
    none = sum(1 for complete, _ in split.values() if complete == 0)
    lines.append(
        f"cell-and-tree sets: {len(split)}; all complete {whole}; none complete {none}; "
        f"mixed {len(split) - whole - none}"
    )
    return lines


def _move_lines(found: Mapping[tuple, Counter], trees: Sequence[str]) -> list[str]:
    lines: list[str] = []
    for tree in trees:
        lines += ["", f"complete input, tree {tree}"]
        for name in RULES:
            if name == CONTROL:
                continue
            directions = found.get((name, tree, COMPLETE), Counter())
            lines.append(f"{name:8s} {sum(directions.values()):6d} moved")
            lines += [
                f"{'':15s} {n:6d}  {was} -> {now}" for (was, now), n in sorted(directions.items())
            ]
    return lines


def render(rows: Sequence[Mapping[str, str]], provenance: Mapping[str, str]) -> str:
    """The report: provenance, the control, how the cells fall, the outcomes, the moves."""
    trees = [*sorted({r["tree"] for r in rows}), BOTH]
    checked, off = control(rows)
    found = moves(rows)
    elsewhere = sum(
        sum(c.values()) for (_, tree, part), c in found.items() if (tree, part) == (BOTH, OTHER)
    )
    lines = [f"# {key}: {value}" for key, value in provenance.items()]
    lines += ["", "Candidates (tests/truth/simulation/depth_rules.py), none of them eveHap's rule:"]
    lines += [f"  {rule.name:8s} {rule.summary}" for rule in RULES.values()]
    lines += [
        "",
        f"Control: {checked} samples, {off} where current's walk is not eveHap's own call.",
        "",
        "Complete samples per cell (a candidate is applied only to these):",
        *_split_lines(rows, trees[:-1]),
        "",
        "Outcomes, each candidate applied to complete input only. anc = ancestor of the",
        "truth, +1.. = steps above it; desc = a descendant the sample does not show; other =",
        "another lineage; w-hi = desc or other labelled high; err = not classified.",
        *_tables(tally(rows), (COMPLETE, OTHER, ALL), trees),
        "",
        "Samples moved against current, by direction (current's class -> the candidate's).",
        f"Samples moved in input that is not complete: {elsewhere} (0 by construction).",
        *_move_lines(found, trees),
        "",
        "NOT PROPOSED: each candidate's own walk on the input that is not complete, to show",
        "what the restriction to complete input keeps out.",
        *_tables(tally(rows, raw=True), (OTHER,), trees),
    ]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    from tests.truth.simulation.depth_run import read_rows

    paths = argv if argv is not None else sys.argv[1:]
    if len(paths) != 1:
        print(__doc__, file=sys.stderr)
        return 2
    sys.stdout.write(render(read_rows(Path(paths[0])), {"calls": paths[0]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
