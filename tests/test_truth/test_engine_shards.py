"""The engine comparison over the truth simulation, in shards (TASKS.md R12).

``tests/truth/simulation/engine_shards.py`` splits the simulation's batches into shards,
each run by one process that writes its own tally, and merges the tallies. The merge is
what says "80,000 samples, 0 differ", so these tests are of what it refuses: a shard that
is missing, a difference, a shard that compared nothing, and shards that do not name the
two engines or do not agree on what they ran.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from evehap.core.scorer import ENGINE_ENV
from tests.truth.simulation.engine_shards import (
    Shard,
    full_grid,
    merge,
    parse_shard,
    run_shard,
    shard_path,
    work_of,
)
from tests.truth.simulation.grid import ALL_CELLS
from tests.truth.simulation.run import Batch, batches

GRID = {"trees": ["rcrs"], "cells": 1, "nodes": 6, "samples": 6}


def _record(index: int, of: int = 3, **changed: Any) -> dict[str, Any]:
    """A shard's record as ``run_shard`` writes it: two samples, nothing differing."""
    record: dict[str, Any] = {
        "shard": index,
        "of": of,
        "grid": GRID,
        "batches": 1,
        "samples": 2,
        "errors": 0,
        "no_calls": 0,
        "profiles": 2,
        "scorings": 2,
        "node_scores": 12760,
        "ranked": 9000,
        "differences": 0,
        "kinds": {},
        "shown": [],
        "engines": {
            "compared": ["python", "rust"],
            "calling": ["rust"],
            ENGINE_ENV: None,
            "evehap": "2.0.0rc2",
            "core": "2.0.0-rc.2",
        },
        "seconds": 1.5,
    }
    return {**record, **changed}


def _written(directory: Path, records: list[dict[str, Any]]) -> Path:
    for record in records:
        path = shard_path(directory, Shard(record["shard"], record["of"]))
        path.write_text(json.dumps(record))
    return directory


def _engines(**changed: Any) -> dict[str, Any]:
    return {**_record(1)["engines"], **changed}


# --- the shards -----------------------------------------------------------------------------


def test_a_shard_is_written_as_index_of_count() -> None:
    assert parse_shard("3/200") == Shard(3, 200)


@pytest.mark.parametrize("text", ["0/200", "201/200", "3", "a/b", "3/0", "-1/4"])
def test_a_shard_that_is_not_one_of_its_count_is_refused(text: str) -> None:
    with pytest.raises(ValueError, match="--shard takes I/N with 1 <= I <= N"):
        parse_shard(text)


def _work(count: int) -> list[Batch]:
    return [Batch("rcrs", (("a_hsd", f"node{i}"),)) for i in range(count)]


def test_the_shards_together_hold_every_batch_once() -> None:
    work = _work(11)
    held = [batch for index in range(1, 5) for batch in work_of(work, Shard(index, 4))]
    assert sorted(held, key=work.index) == work


def test_a_shard_takes_every_nth_batch_so_no_shard_holds_one_cell_only() -> None:
    assert work_of(_work(7), Shard(2, 3)) == [_work(7)[1], _work(7)[4]]


def test_the_full_grid_is_every_cell() -> None:
    assert full_grid()["cells"] == len(ALL_CELLS)


def test_the_full_grid_is_80_000_samples() -> None:
    """100 cells x 2 trees x 400 nodes (``tests/truth/simulation/__main__.py``)."""
    assert full_grid()["samples"] == 80_000


# --- the merge ------------------------------------------------------------------------------


def test_whole_shards_without_a_difference_merge_without_a_problem(tmp_path: Path) -> None:
    directory = _written(tmp_path, [_record(1), _record(2), _record(3)])
    assert merge(directory).problems == []


@pytest.mark.parametrize(
    ("count", "expected"),
    [("samples", 6), ("node_scores", 38280), ("ranked", 27000), ("profiles", 6), ("shards", 3)],
)
def test_the_merge_sums_the_shards(tmp_path: Path, count: str, expected: int) -> None:
    directory = _written(tmp_path, [_record(1), _record(2), _record(3)])
    assert merge(directory).totals[count] == expected


def test_the_merge_names_the_engines_the_shards_compared(tmp_path: Path) -> None:
    directory = _written(tmp_path, [_record(1), _record(2), _record(3)])
    assert merge(directory).totals["engines"] == _engines()


def test_a_missing_shard_is_a_problem(tmp_path: Path) -> None:
    directory = _written(tmp_path, [_record(1), _record(3)])
    assert merge(directory).problems == [
        "shards missing of 3: 2",
        "4 samples run, and the grid has 6",
    ]


def test_no_shard_at_all_is_a_problem(tmp_path: Path) -> None:
    assert merge(tmp_path).problems == [f"no shard in {tmp_path}"]


def test_a_difference_in_one_shard_is_a_problem(tmp_path: Path) -> None:
    differing = _record(2, differences=2, kinds={"ranked": 2}, shown=["s1: ranked[0]: ..."])
    directory = _written(tmp_path, [_record(1), differing, _record(3)])
    assert merge(directory).problems == ["shard 2: 2 differ ({'ranked': 2})"]


def test_the_merge_sums_the_differences_by_kind(tmp_path: Path) -> None:
    records = [
        _record(1, differences=1, kinds={"score": 1}),
        _record(2, differences=2, kinds={"score": 2, "ranked": 1}),
        _record(3),
    ]
    assert merge(_written(tmp_path, records)).totals["kinds"] == {"ranked": 1, "score": 3}


def test_a_sample_that_was_not_classified_is_a_problem(tmp_path: Path) -> None:
    directory = _written(tmp_path, [_record(1), _record(2, errors=1), _record(3)])
    assert merge(directory).problems == ["shard 2: 1 samples not classified"]


@pytest.mark.parametrize("count", ["node_scores", "ranked"])
def test_a_shard_that_compared_nothing_is_a_problem(tmp_path: Path, count: str) -> None:
    directory = _written(tmp_path, [_record(1), _record(2, **{count: 0}), _record(3)])
    assert merge(directory).problems == [f"shard 2: 0 {count} compared"]


@pytest.mark.parametrize("compared", [["python"], ["rust"], [], ["python", "python"]])
def test_a_shard_that_did_not_compare_both_engines_is_a_problem(
    tmp_path: Path, compared: list[str]
) -> None:
    """A run in which one engine's answers were not asked for is not a comparison."""
    one_engine = _record(2, engines=_engines(compared=compared))
    directory = _written(tmp_path, [_record(1), one_engine, _record(3)])
    assert merge(directory).problems[0] == f"shard 2: compared {compared}, not python and rust"


@pytest.mark.parametrize(
    ("name", "value"),
    [("calling", ["python"]), ("core", "2.0.0-rc.1"), ("evehap", "1.3.2"), (ENGINE_ENV, "python")],
)
def test_shards_that_ran_differently_are_a_problem(tmp_path: Path, name: str, value: Any) -> None:
    """One merged count is of one eveHap, run one way."""
    other = _record(2, engines=_engines(**{name: value}))
    directory = _written(tmp_path, [_record(1), other, _record(3)])
    assert merge(directory).problems == [
        f"shard 2: engines {other['engines']}, and shard 1's are {_engines()}"
    ]


def test_shards_of_different_counts_are_a_problem(tmp_path: Path) -> None:
    directory = _written(tmp_path, [_record(1), _record(2), _record(3), _record(1, of=4)])
    assert "shard 1 of 4: the others are of 3" in merge(directory).problems


def test_shards_of_different_grids_are_a_problem(tmp_path: Path) -> None:
    other = _record(2, grid={**GRID, "nodes": 5})
    directory = _written(tmp_path, [_record(1), other, _record(3)])
    assert merge(directory).problems == ["shard 2: its grid is not shard 1's"]


def test_a_shard_file_that_is_not_a_record_is_a_problem(tmp_path: Path) -> None:
    directory = _written(tmp_path, [_record(1), _record(2), _record(3)])
    shard_path(directory, Shard(2, 3)).write_text("{")
    assert merge(directory).problems[0] == "shard-0002-of-0003.json: not a shard's record"


# --- a shard, run ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def ran(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, dict[str, Any]]:
    """Shard 2 of 2 of two rCRS nodes as complete HSD lines: one sample."""
    from tests.truth.simulation.samples import sample_nodes

    directory = tmp_path_factory.mktemp("shards")
    work = batches(("rcrs",), ("a_hsd",), lambda tree: sample_nodes(tree)[:2], size=1)
    grid = {"trees": ["rcrs"], "cells": 1, "nodes": 2, "samples": 2}
    return directory, run_shard(work, Shard(2, 2), grid, directory)


@pytest.mark.slow
def test_a_shard_run_writes_its_record(ran: tuple[Path, dict[str, Any]]) -> None:
    directory, record = ran
    assert json.loads(shard_path(directory, Shard(2, 2)).read_text()) == record


@pytest.mark.slow
def test_a_shard_run_classifies_its_own_samples_only(ran: tuple[Path, dict[str, Any]]) -> None:
    assert ran[1]["samples"] == 1


@pytest.mark.slow
def test_a_shard_run_compares_every_node_of_each_profile(ran: tuple[Path, dict[str, Any]]) -> None:
    """6,380 scored nodes on the rCRS tree (``tests/test_scorer_engines.py``)."""
    assert ran[1]["node_scores"] == ran[1]["scorings"] * 6380


@pytest.mark.slow
def test_a_shard_run_finds_no_difference(ran: tuple[Path, dict[str, Any]]) -> None:
    assert ran[1]["differences"] == 0


@pytest.mark.slow
def test_a_shard_run_names_the_engines_it_compared(ran: tuple[Path, dict[str, Any]]) -> None:
    assert ran[1]["engines"]["compared"] == ["python", "rust"]


@pytest.mark.slow
def test_a_shard_run_alone_does_not_merge(ran: tuple[Path, dict[str, Any]]) -> None:
    assert merge(ran[0]).problems == ["shards missing of 2: 1", "1 samples run, and the grid has 2"]
