"""The two engines of the node scorer compared over the truth simulation, in shards
(TASKS.md R12).

``evehap.core.scorer_engines.comparing`` tallies the scorings of its own process, and the
simulation's 80,000 samples are too many for one. So the simulation's batches are dealt
into N shards; each shard is one process that classifies its batches as the simulation
does, with every profile scored by both engines, and writes its tally to a file of its
own; ``merge`` sums the files. ``scripts/compare_scorer_engines.py`` is the command.

A shard's record names the engines it compared, the engine its calls were made with,
``$EVEHAP_SCORER``, and the versions of eveHap and of its compiled module, taken from the
run and not from the command line, so a mis-set environment cannot pass as a comparison.
The merge refuses a missing shard, a difference, a sample that was not classified, a
shard that compared nothing, and shards that did not run alike.
"""

from __future__ import annotations

import json
import os
import time
from collections import Counter
from collections.abc import Sequence
from pathlib import Path
from typing import Any, NamedTuple

import evehap
from evehap.core import native_scorer
from evehap.core.scorer import ENGINE_ENV, PYTHON, RUST
from evehap.core.scorer_engines import Tally, comparing
from evehap.output.result import NO_CALL
from tests.truth.simulation.grid import ALL_CELLS
from tests.truth.simulation.run import Batch, SimRow, batches, simulate
from tests.truth.simulation.samples import NODES_PER_TREE, sample_nodes
from tests.truth.tree import TREE_TYPES

#: The differences a shard's record quotes, of however many it counts
SHOWN = 20
#: What a comparison compares
BOTH = sorted((PYTHON, RUST))
#: The counts ``merge`` sums
SUMMED = (
    "batches",
    "samples",
    "errors",
    "no_calls",
    "profiles",
    "scorings",
    "node_scores",
    "ranked",
    "differences",
    "seconds",
)


class Shard(NamedTuple):
    """One of ``of`` shards, counted from 1."""

    number: int
    of: int


class Merged(NamedTuple):
    """The shards of a directory summed, and why they are not a proof if they are not."""

    totals: dict[str, Any]
    problems: list[str]


def parse_shard(text: str) -> Shard:
    """The shard ``I/N`` names.

    Raises:
        ValueError: If it is not two whole numbers with 1 <= I <= N
    """
    number, _, of = text.partition("/")
    if not (number.isdecimal() and of.isdecimal() and 1 <= int(number) <= int(of)):
        raise ValueError(f"--shard takes I/N with 1 <= I <= N, not {text!r}")
    return Shard(int(number), int(of))


def shard_path(directory: Path, shard: Shard) -> Path:
    return directory / f"shard-{shard.number:04d}-of-{shard.of:04d}.json"


def work_of(work: Sequence[Batch], shard: Shard) -> list[Batch]:
    """The shard's batches: every ``of``-th, so each shard has a share of every cell."""
    return list(work[shard.number - 1 :: shard.of])


def full_grid() -> dict[str, Any]:
    """The simulation's full tier, as ``python -m tests.truth.simulation`` runs it."""
    return {
        "trees": list(TREE_TYPES),
        "cells": len(ALL_CELLS),
        "nodes": NODES_PER_TREE,
        "samples": len(TREE_TYPES) * len(ALL_CELLS) * NODES_PER_TREE,
    }


def full_work() -> list[Batch]:
    """The full tier's batches, in the simulation's own order."""
    return batches(TREE_TYPES, ALL_CELLS, sample_nodes)


def _engines(tally: Tally) -> dict[str, Any]:
    return {
        "compared": sorted(tally.engines),
        "calling": sorted(tally.calling),
        ENGINE_ENV: os.environ.get(ENGINE_ENV),
        "evehap": evehap.__version__,
        "core": native_scorer._core.version(),
    }


def _record(
    shard: Shard, grid: dict[str, Any], mine: Sequence[Batch], rows: Sequence[SimRow], tally: Tally
) -> dict[str, Any]:
    return {
        "shard": shard.number,
        "of": shard.of,
        "grid": grid,
        "batches": len(mine),
        "samples": len(rows),
        "errors": sum(row.outcome == "error" for row in rows),
        "no_calls": sum(row.call == NO_CALL for row in rows),
        "profiles": tally.profiles,
        "scorings": tally.scorings,
        "node_scores": tally.node_scores,
        "ranked": tally.ranked,
        "differences": len(tally.differing),
        "kinds": dict(sorted(tally.kinds.items())),
        "shown": tally.differing[:SHOWN],
        "engines": _engines(tally),
    }


def run_shard(
    work: Sequence[Batch], shard: Shard, grid: dict[str, Any], directory: Path
) -> dict[str, Any]:
    """Classify the shard's batches of ``work`` in this process, both engines compared on
    every profile scored, and write the record to ``directory``; the record."""
    mine = work_of(work, shard)
    start = time.monotonic()
    with comparing() as tally:
        rows = list(simulate(mine, 1))
    record = _record(shard, grid, mine, rows, tally)
    record["seconds"] = round(time.monotonic() - start, 1)
    directory.mkdir(parents=True, exist_ok=True)
    path = shard_path(directory, shard)
    unfinished = path.with_suffix(".json.part")
    unfinished.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    unfinished.replace(path)  # a shard that was stopped leaves no record
    return record


def _read(directory: Path) -> tuple[list[dict[str, Any]], list[str]]:
    """The records in ``directory``, and the files there that are not one."""
    records, problems = [], []
    for path in sorted(directory.glob("shard-*.json")):
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
            missing = {"shard", "of", "grid", "kinds", "engines", *SUMMED} - record.keys()
        except (OSError, ValueError, AttributeError):
            missing = {"all"}
        if missing:
            problems.append(f"{path.name}: not a shard's record")
        else:
            records.append(record)
    return records, problems


def _own_problems(record: dict[str, Any]) -> list[str]:
    """Why this shard alone is not a comparison without a difference."""
    name = f"shard {record['shard']}"
    problems = []
    if record["engines"]["compared"] != BOTH:
        compared = record["engines"]["compared"]
        problems.append(f"{name}: compared {compared}, not {PYTHON} and {RUST}")
    if record["differences"]:
        problems.append(f"{name}: {record['differences']} differ ({record['kinds']})")
    if record["errors"]:
        problems.append(f"{name}: {record['errors']} samples not classified")
    problems += [
        f"{name}: 0 {count} compared" for count in ("node_scores", "ranked") if not record[count]
    ]
    return problems


def _alike_problems(records: Sequence[dict[str, Any]]) -> list[str]:
    """Why the shards are not one run: against the first, shard by shard."""
    first = records[0]
    problems = []
    for record in records[1:]:
        name = f"shard {record['shard']}"
        if record["of"] != first["of"]:
            problems.append(f"{name} of {record['of']}: the others are of {first['of']}")
        elif record["grid"] != first["grid"]:
            problems.append(f"{name}: its grid is not shard {first['shard']}'s")
        if record["engines"] != first["engines"]:
            problems.append(
                f"{name}: engines {record['engines']}, and shard {first['shard']}'s are "
                f"{first['engines']}"
            )
    return problems


def _whole_problems(records: Sequence[dict[str, Any]], samples: int) -> list[str]:
    """Why the shards, each sound, are not the whole grid."""
    first = records[0]
    of = [record["shard"] for record in records if record["of"] == first["of"]]
    problems = []
    missing = sorted(set(range(1, first["of"] + 1)) - set(of))
    if missing:
        problems.append(f"shards missing of {first['of']}: {', '.join(map(str, missing))}")
    twice = sorted(index for index, count in Counter(of).items() if count > 1)
    if twice:
        problems.append(f"shards there twice: {', '.join(map(str, twice))}")
    if samples != first["grid"]["samples"]:
        problems.append(f"{samples} samples run, and the grid has {first['grid']['samples']}")
    return problems


def merge(directory: Path) -> Merged:
    """The shards in ``directory`` summed. ``problems`` is empty only if every shard of
    the grid is there once, all ran alike, each compared both engines on something, and
    none found a difference or failed to classify a sample."""
    records, problems = _read(directory)
    if not records:
        return Merged({}, problems or [f"no shard in {directory}"])
    records = sorted(records, key=lambda record: (record["of"], record["shard"]))
    totals: dict[str, Any] = {count: sum(record[count] for record in records) for count in SUMMED}
    kinds: Counter[str] = Counter()
    for record in records:
        kinds.update(record["kinds"])
    totals.update(
        shards=len(records),
        of=records[0]["of"],
        grid=records[0]["grid"],
        kinds=dict(sorted(kinds.items())),
        engines=records[0]["engines"],
    )
    for record in records:
        problems += _own_problems(record)
    problems += _alike_problems(records)
    problems += _whole_problems(records, totals["samples"])
    return Merged(totals, problems)
