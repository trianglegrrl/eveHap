"""``evehap classify --workers N`` on a FASTA gives the rows, the files and the stderr text
of a one-worker run (TASKS.md R27).

The parent reads the file as one process does and hands the records out in batches; a
worker places, aligns and classifies them. The command is run in its own process with a
real pool; what a pool cannot be made to do on demand is tested with the units run here.
"""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest

from evehap import worker_run
from evehap.adapters import fasta_reading
from evehap.adapters.fasta import FASTAAdapter
from evehap.errors import InputError
from evehap.inputs import get_adapter
from tests.test_workers import _InProcess
from tests.workers_inputs import (
    ADAPTER_ARGS,
    MIXED,
    PLAIN,
    Pools,
    Ran,
    classified,
    mixed_records,
    plain_records,
    run_command,
    without_frames,
    write_fasta,
)


@pytest.fixture(scope="module")
def mixed(tmp_path_factory: pytest.TempPathFactory) -> str:
    return write_fasta(tmp_path_factory.mktemp("fasta") / "mixed.fasta", mixed_records())


@pytest.fixture(scope="module")
def plain(tmp_path_factory: pytest.TempPathFactory) -> str:
    return write_fasta(tmp_path_factory.mktemp("fasta") / "plain.fasta", plain_records())


@pytest.fixture(scope="module")
def one(mixed: str, tmp_path_factory: pytest.TempPathFactory) -> Ran:
    return run_command([mixed], tmp_path_factory.mktemp("one"), "--workers", "1")


@pytest.fixture(scope="module", params=[2, 5])
def many(request: pytest.FixtureRequest, mixed: str, tmp_path_factory: Any) -> Ran:
    return run_command([mixed], tmp_path_factory.mktemp("many"), "--workers", str(request.param))


# --- the command, a real pool ------------------------------------------------------------------


def test_the_one_worker_run_has_a_row_for_every_record(one: Ran) -> None:
    assert len(one.tsv.splitlines()) == MIXED + 1


def test_the_one_worker_run_fails_the_records_it_should(one: Ran) -> None:
    """By hand: the record that is not mtDNA, the one with a byte that is not text, and
    the two with one id."""
    assert (one.stderr.count("  Error: "), one.code) == (4, 1)


def test_the_tsv_is_the_one_worker_runs(one: Ran, many: Ran) -> None:
    assert many.tsv == one.tsv


def test_the_json_is_the_one_worker_runs(one: Ran, many: Ran) -> None:
    assert many.json == one.json


def test_stderr_is_the_one_worker_runs(one: Ran, many: Ran) -> None:
    assert many.stderr == one.stderr


def test_the_exit_code_is_the_one_worker_runs(one: Ran, many: Ran) -> None:
    assert many.code == one.code


@pytest.mark.parametrize(
    "options",
    [("-q",), ("--top-n", "3"), ("--sample-id", "r07"), ("--tree-type", "rsrs"), ("--debug",)],
    ids=lambda options: options[0],
)
def test_with_an_option_the_run_is_the_one_worker_runs(
    mixed: str, tmp_path: Path, options: tuple[str, ...]
) -> None:
    ran = [run_command([mixed], tmp_path / n, *options, "--workers", n) for n in ("1", "3")]
    ran = [r._replace(stderr=without_frames(r.stderr)) for r in ran]
    assert ran[1] == ran[0]


def test_a_gzipped_fasta_is_the_one_worker_runs(tmp_path: Path, one: Ran) -> None:
    """The parent decompresses it; the rows are the plain file's but for the input's name,
    which no row of the TSV holds beyond its column."""
    path = write_fasta(tmp_path / "mixed.fasta.gz", mixed_records(), compress=True)
    ran = [run_command([path], tmp_path / n, "--workers", n) for n in ("1", "3")]
    assert ran[1] == ran[0]


def test_a_gzip_cut_short_gives_its_one_failed_row_on_any_number_of_workers(
    tmp_path: Path,
) -> None:
    """The file's notes read it whole before any record is classified, so nothing is
    called: one failed row."""
    whole = Path(write_fasta(tmp_path / "w.fasta.gz", mixed_records(), compress=True))
    cut = tmp_path / "cut.fasta.gz"
    cut.write_bytes(whole.read_bytes()[:-4000])
    ran = [run_command([str(cut)], tmp_path / n, "--workers", n) for n in ("1", "3")]
    assert (ran[1], len(ran[0].tsv.splitlines()), ran[0].code) == (ran[0], 2, 1)


# --- the units, run in this process ------------------------------------------------------------


def test_units_run_here_give_the_one_worker_rows(mixed: str, monkeypatch: Any) -> None:
    assert classified([mixed], 3, monkeypatch) == classified([mixed], 1, monkeypatch)


def test_units_run_here_give_the_one_worker_stderr(
    mixed: str, monkeypatch: Any, capsys: pytest.CaptureFixture
) -> None:
    classified([mixed], 1, monkeypatch)
    serial = capsys.readouterr().err
    classified([mixed], 3, monkeypatch)
    assert capsys.readouterr().err == serial


@pytest.mark.parametrize(
    ("records", "workers", "size"),
    [(2534, 4, 32), (2534, 44, 15), (129, 4, 9), (129, 20, 2), (3, 8, 1), (70, 3, 6)],
)
def test_a_unit_holds_a_sixteenth_of_the_file_a_four_worker_and_at_most_32(
    records: int, workers: int, size: int
) -> None:
    """By hand: the records over four units a worker, rounded up; 32 at most."""
    assert worker_run.unit_records(records, workers) == size


def test_the_records_go_out_in_units_of_that_size(mixed: str, monkeypatch: Any) -> None:
    """By hand: 70 records, 6 a unit on 3 workers: 12 units."""
    pools = Pools()
    classified([mixed], 3, monkeypatch, pools)
    assert pools.units == 12


def test_a_unit_is_closed_at_its_bases_too(plain: str, monkeypatch: Any) -> None:
    """By hand: 40 genomes of 16,569 bases, 5 a unit on 2 workers, are 8 units; closed at
    40,000 bases a unit holds 3 genomes, and they are 14."""
    uncapped, capped = Pools(), Pools()
    classified([plain], 2, monkeypatch, uncapped)
    monkeypatch.setattr(worker_run, "UNIT_BASES", 40_000)
    classified([plain], 2, monkeypatch, capped)
    assert (uncapped.units, capped.units) == (8, 14)


def test_the_cap_changes_no_row(plain: str, monkeypatch: Any) -> None:
    serial = classified([plain], 1, monkeypatch)
    monkeypatch.setattr(worker_run, "UNIT_BASES", 40_000)
    assert classified([plain], 2, monkeypatch) == serial


def test_one_record_chosen_starts_no_pool(mixed: str, monkeypatch: Any) -> None:
    pools = Pools()
    run = classified([mixed], 4, monkeypatch, pools, adapter_args=("r07", False, None, None))
    assert ([row.sample_id for row in run.results], pools.made) == (["r07"], [])


def test_the_parent_has_read_one_unit_s_records_when_the_first_is_handed_over(
    plain: str, monkeypatch: Any
) -> None:
    """By hand: 40 records, 5 a unit on 2 workers. Deciding whether a single file is one
    unit must not read the file's records: they would all be held at once."""
    read: list[str] = []
    seen: list[int] = []
    chosen = FASTAAdapter.chosen_records

    def counting(self: FASTAAdapter, path: str) -> Iterator[tuple[str, str, str | None]]:
        for record in chosen(self, path):
            read.append(record[0])
            yield record

    class Watching(_InProcess):
        def submit(self, unit: Any, *args: Any) -> Any:
            seen.append(len(read))
            return super().submit(unit, *args)

    monkeypatch.setattr(FASTAAdapter, "chosen_records", counting)
    classified([plain], 2, monkeypatch, Pools(Watching()))
    assert (seen[0], len(read)) == (5, PLAIN)


def _opened(path: str, count: int, monkeypatch: Any) -> int:
    """How many times the parent opens ``path`` in a run on ``count`` workers."""
    opened: list[str] = []

    def counting(file: Any, *args: Any, **kwargs: Any) -> Any:
        opened.append(str(file))
        return open(file, *args, **kwargs)

    monkeypatch.setattr(fasta_reading, "open", counting, raising=False)
    classified([path], count, monkeypatch)
    return opened.count(path)


def test_a_single_fasta_is_opened_no_more_than_by_one_process(plain: str, monkeypatch: Any) -> None:
    """One process opens it for its notes and again for its records; deciding how a
    single file is read adds no pass."""
    assert _opened(plain, 2, monkeypatch) == _opened(plain, 1, monkeypatch)


def test_a_single_file_that_is_one_unit_starts_no_pool(tmp_path: Path, monkeypatch: Any) -> None:
    path = write_fasta(tmp_path / "one.fasta", plain_records()[:1])
    pools = Pools()
    run = classified([path], 4, monkeypatch, pools)
    assert ([row.sample_id for row in run.results], pools.made) == (["p00"], [])


def _fail_after(monkeypatch: Any, count: int) -> None:
    """The second pass over a FASTA fails after ``count`` records, as a file that changed
    while it was read would."""
    chosen = FASTAAdapter.chosen_records

    def failing(self: FASTAAdapter, path: str) -> Iterator[tuple[str, str, str | None]]:
        for number, record in enumerate(chosen(self, path)):
            if number == count:
                raise InputError(f"{path}: the gzip data is damaged")
            yield record

    monkeypatch.setattr(FASTAAdapter, "chosen_records", failing)


def test_a_file_failing_in_its_second_pass_keeps_the_rows_before(
    plain: str, monkeypatch: Any
) -> None:
    _fail_after(monkeypatch, 23)
    rows = classified([plain], 2, monkeypatch).results
    assert ([row.status for row in rows].count("error"), len(rows)) == (1, 24)


def test_a_file_failing_in_its_second_pass_gives_the_one_worker_rows(
    plain: str, monkeypatch: Any
) -> None:
    _fail_after(monkeypatch, 23)
    assert classified([plain], 2, monkeypatch) == classified([plain], 1, monkeypatch)


def test_a_file_failing_in_its_second_pass_gives_the_one_worker_stderr(
    plain: str, monkeypatch: Any, capsys: pytest.CaptureFixture
) -> None:
    _fail_after(monkeypatch, 23)
    classified([plain], 1, monkeypatch)
    serial = capsys.readouterr().err
    classified([plain], 2, monkeypatch)
    assert capsys.readouterr().err == serial


def test_a_dead_worker_keeps_the_rows_of_the_units_before(plain: str, monkeypatch: Any) -> None:
    """5 a unit: the third unit is the one that finds the pool broken."""
    rows = classified([plain], 2, monkeypatch, Pools(_InProcess(fail_from=3))).results
    assert [row.sample_id for row in rows[:-1]] == [f"p{number:02d}" for number in range(10)]


def test_a_dead_worker_ends_the_file_saying_how_many_were_finished(
    plain: str, monkeypatch: Any
) -> None:
    rows = classified([plain], 2, monkeypatch, Pools(_InProcess(fail_from=3))).results
    assert (rows[-1].status, "after the first 10 " in str(rows[-1].error)) == ("error", True)


def test_a_pool_that_refuses_a_unit_keeps_the_rows_of_the_units_before(
    plain: str, monkeypatch: Any
) -> None:
    rows = classified([plain], 2, monkeypatch, Pools(_InProcess(refuse_from=3))).results
    assert ([row.status for row in rows], "after the first 10 " in str(rows[-1].error)) == (
        ["ok"] * 10 + ["error"],
        True,
    )


def test_a_unit_that_raises_fails_its_file_as_a_bug(plain: str, monkeypatch: Any) -> None:
    """Nothing a unit does should raise; if it does, the file ends with the row a bug
    gets, not the run with a traceback."""

    def raising(*args: Any) -> None:
        raise RuntimeError("no such thing")

    class Kept(_InProcess):
        """As a real pool: what a unit raises is raised when its answer is asked for."""

        def submit(self, unit: Any, *args: Any) -> Any:
            return super().submit(lambda: "raised", *()) if unit is not raising else _raised()

    def _raised() -> Any:
        from concurrent.futures import Future

        future: Future = Future()
        future.set_exception(RuntimeError("no such thing"))
        return future

    monkeypatch.setattr("evehap.workers.fasta_unit", raising)
    rows = classified([plain], 2, monkeypatch, Pools(Kept())).results
    assert [(row.status, "unexpected error RuntimeError" in str(row.error)) for row in rows] == [
        ("error", True)
    ]


def test_an_interrupt_keeps_the_rows_given(plain: str, monkeypatch: Any) -> None:
    class Interrupted(_InProcess):
        def submit(self, unit: Any, *args: Any) -> Any:
            if self.submitted == 6:
                raise KeyboardInterrupt
            return super().submit(unit, *args)

    run = classified([plain], 2, monkeypatch, Pools(Interrupted()))
    assert (len(run.results) % 5, run.interrupted_at, run.not_finished) == (0, plain, 1)


def test_the_adapter_hands_out_the_records_it_would_read(mixed: str) -> None:
    adapter = get_adapter("fasta", *ADAPTER_ARGS)
    assert (adapter.chosen_count(mixed), len(list(adapter.chosen_records(mixed)))) == (MIXED, MIXED)
