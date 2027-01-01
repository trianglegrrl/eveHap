"""``evehap classify --workers N`` on an HSD file gives the rows, the files and the stderr
text of a one-worker run (TASKS.md R28).

The parent reads the file as one process does and hands its rows out in batches, as it
does a FASTA's records; a worker reads each row's polymorphisms and classifies it. No
worker opens the file.
"""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest

from evehap import worker_run
from evehap.adapters import hsd
from evehap.adapters.hsd import HSDAdapter
from evehap.errors import InputError
from tests.test_workers import _InProcess
from tests.workers_inputs import Pools, Ran, classified, run_command, without_frames

#: Substitutions a row's number picks by its bits
POLYMORPHISMS = ("73G", "263G", "750G", "1438G", "4769G", "8860G", "15326G")
#: Sample rows of the mixed file
ROWS = 60
HEADER = "SampleID\tRange\tHaplogroup\tPolymorphisms\n"


def _row(number: int, name: str | None = None) -> str:
    """One sample line: the polymorphisms ``number``'s bits pick, on a range that
    depends on it too."""
    polys = [poly for bit, poly in enumerate(POLYMORPHISMS) if number >> bit & 1]
    ranges = ("1-16569", "16024-16569;1-576", "1-16569", "", "1-16569;")
    return f"{name or f'h{number:02d}'}\t{ranges[number % 5]}\t?\t" + "\t".join(polys) + "\n"


def _mixed_lines() -> list[str]:
    """A header, 60 sample rows, and between them what is no sample (a comment, blank
    lines) and what cannot be classified or read whole: an id on two rows, a range that
    is no range, polymorphisms that cannot be read, an id alone on its line."""
    lines = ["# made for a test\n", "\n", HEADER]
    for number in range(ROWS):
        line = _row(number, "twice" if number in (20, 41) else None)
        if number == 10:
            line = "h10\tfrom here to there\t?\t73G\n"
        if number == 30:
            line = "h30\t1-16569\t?\t73G\tnot-a-call\t99999A\t263G\n"
        if number == 50:
            line = "h50\n"
        lines.append(line)
        if number % 13 == 0:
            lines.append("\n" if number % 2 else "# a comment in the middle\n")
    return lines


def _write(path: Path, lines: list[str]) -> str:
    path.write_text("".join(lines))
    return str(path)


@pytest.fixture(scope="module")
def mixed(tmp_path_factory: pytest.TempPathFactory) -> str:
    return _write(tmp_path_factory.mktemp("hsd") / "mixed.hsd", _mixed_lines())


@pytest.fixture(scope="module")
def plain(tmp_path_factory: pytest.TempPathFactory) -> str:
    """40 rows, every one readable."""
    lines = [HEADER] + [_row(number) for number in range(1, 41)]
    return _write(tmp_path_factory.mktemp("hsd") / "plain.hsd", lines)


@pytest.fixture(scope="module")
def other(tmp_path_factory: pytest.TempPathFactory) -> str:
    """40 rows under other ids, without a header."""
    lines = [_row(number, f"o{number:02d}") for number in range(1, 41)]
    return _write(tmp_path_factory.mktemp("hsd") / "other.hsd", lines)


@pytest.fixture(scope="module")
def one(mixed: str, tmp_path_factory: pytest.TempPathFactory) -> Ran:
    return run_command([mixed], tmp_path_factory.mktemp("one"), "--workers", "1")


@pytest.fixture(scope="module", params=[2, 5])
def many(request: pytest.FixtureRequest, mixed: str, tmp_path_factory: Any) -> Ran:
    return run_command([mixed], tmp_path_factory.mktemp("many"), "--workers", str(request.param))


# --- the command, a real pool ------------------------------------------------------------------


def test_the_one_worker_run_has_a_row_for_every_sample_line(one: Ran) -> None:
    assert len(one.tsv.splitlines()) == ROWS + 1


def test_the_one_worker_run_fails_the_rows_it_should(one: Ran) -> None:
    """By hand: the two rows with one id, the row whose range is no range, and the id
    alone on its line."""
    assert (one.stderr.count("  Error: "), one.code) == (4, 1)


def test_the_one_worker_run_names_the_polymorphisms_it_skipped(one: Ran) -> None:
    assert one.stderr.count("skipped HSD polymorphisms") == 1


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
    [("-q",), ("--top-n", "3"), ("--sample-id", "h07"), ("--sample-id", "twice"), ("--debug",)],
    ids=lambda options: "".join(options),
)
def test_with_an_option_the_run_is_the_one_worker_runs(
    mixed: str, tmp_path: Path, options: tuple[str, ...]
) -> None:
    ran = [run_command([mixed], tmp_path / n, *options, "--workers", n) for n in ("1", "3")]
    ran = [r._replace(stderr=without_frames(r.stderr)) for r in ran]
    assert ran[1] == ran[0]


ODD = {
    "no header": [_row(n) for n in range(1, 9)],
    "a header alone": [HEADER],
    "one row": [HEADER, _row(5)],
    "nothing": [],
    "comments alone": ["# one\n", "# two\n"],
    "every id twice": [HEADER] + [_row(n, f"d{n % 4}") for n in range(8)],
    "windows line ends": [HEADER.replace("\n", "\r\n")]
    + [_row(n).replace("\n", "\r\n") for n in range(1, 9)],
    "no newline at the end": [HEADER] + [_row(n) for n in range(1, 8)] + [_row(8).rstrip("\n")],
    "a header in the middle": [_row(1), _row(2), HEADER, _row(3), _row(4)],
    "ids alone": ["a\n", "b\n", "c\n"],
}


@pytest.mark.parametrize("name", sorted(ODD))
def test_an_odd_file_is_the_one_worker_runs(name: str, tmp_path: Path) -> None:
    path = _write(tmp_path / "odd.hsd", ODD[name])
    ran = [run_command([path], tmp_path / n, "--workers", n) for n in ("1", "3")]
    assert ran[1] == ran[0]


def test_several_hsd_files_are_the_one_worker_runs(
    mixed: str, plain: str, other: str, tmp_path: Path
) -> None:
    single = _write(tmp_path / "single.hsd", ODD["one row"])
    empty = _write(tmp_path / "empty.hsd", [])
    files = [plain, single, mixed, empty, other, plain]
    ran = [run_command(files, tmp_path / n, "--workers", n) for n in ("1", "3")]
    assert ran[1] == ran[0]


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


def test_the_rows_go_out_in_units(mixed: str, monkeypatch: Any) -> None:
    """By hand: 60 rows, 5 a unit on 3 workers (a twelfth of the file): 12 units."""
    pools = Pools()
    classified([mixed], 3, monkeypatch, pools)
    assert pools.units == 12


def test_a_unit_is_closed_at_its_text_too(plain: str, monkeypatch: Any) -> None:
    """By hand: 40 rows, 5 a unit on 2 workers, are 8 units; closed at the first
    character every row is a unit of its own, and they are 40."""
    uncapped, capped = Pools(), Pools()
    classified([plain], 2, monkeypatch, uncapped)
    monkeypatch.setattr(worker_run, "UNIT_BASES", 1)
    classified([plain], 2, monkeypatch, capped)
    assert (uncapped.units, capped.units) == (8, 40)


def test_the_cap_changes_no_row(plain: str, monkeypatch: Any) -> None:
    serial = classified([plain], 1, monkeypatch)
    monkeypatch.setattr(worker_run, "UNIT_BASES", 1)
    assert classified([plain], 2, monkeypatch) == serial


def test_one_row_chosen_starts_no_pool(mixed: str, monkeypatch: Any) -> None:
    pools = Pools()
    run = classified([mixed], 4, monkeypatch, pools, adapter_args=("h07", False, None, None))
    assert ([row.sample_id for row in run.results], pools.made) == (["h07"], [])


def test_the_parent_has_read_one_unit_s_rows_when_the_first_is_handed_over(
    plain: str, monkeypatch: Any
) -> None:
    """By hand: 40 rows, 5 a unit on 2 workers. The rows are read as they are handed
    out, not all held at once."""
    read: list[str] = []
    seen: list[int] = []
    data = hsd._line_data

    def counting(parts: list[str]) -> dict:
        read.append(parts[0])
        return data(parts)

    class Watching(_InProcess):
        def submit(self, unit: Any, *args: Any) -> Any:
            seen.append(len(read))
            return super().submit(unit, *args)

    monkeypatch.setattr(hsd, "_line_data", counting)
    classified([plain], 2, monkeypatch, Pools(Watching()))
    assert (seen[0], len(read)) == (40 + 5, 40 + 40)


def _opened(path: str, count: int, monkeypatch: Any) -> int:
    """How many times ``path`` is opened in a run on ``count`` workers, its units run
    in this process: by the parent and by the units together."""
    opened: list[str] = []

    def counting(file: Any, *args: Any, **kwargs: Any) -> Any:
        opened.append(str(file))
        return open(file, *args, **kwargs)

    monkeypatch.setattr(hsd, "open", counting, raising=False)
    classified([path], count, monkeypatch)
    return opened.count(path)


def test_one_process_opens_the_file_twice(plain: str, monkeypatch: Any) -> None:
    """Once for the ids (an id on two rows fails both), once for the rows."""
    assert _opened(plain, 1, monkeypatch) == 2


def test_the_file_is_opened_no_more_with_workers_and_by_no_unit(
    plain: str, monkeypatch: Any
) -> None:
    assert _opened(plain, 2, monkeypatch) == 2


def _fail_after(monkeypatch: Any, count: int) -> None:
    """The second pass over an HSD fails after ``count`` rows, as a file that changed
    while it was read would."""
    entries = HSDAdapter._hsd_entries
    passes: list[int] = []

    def failing(self: HSDAdapter, path: str) -> Iterator[tuple[str, dict]]:
        passes.append(1)
        second = len(passes) % 2 == 0
        for number, entry in enumerate(entries(self, path)):
            if second and number == count:
                raise InputError(f"{path}: the file changed")
            yield entry

    monkeypatch.setattr(HSDAdapter, "_hsd_entries", failing)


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


def test_a_dead_worker_keeps_the_rows_of_the_units_before(plain: str, monkeypatch: Any) -> None:
    """5 a unit: the third unit is the one that finds the pool broken."""
    rows = classified([plain], 2, monkeypatch, Pools(_InProcess(fail_from=3))).results
    assert [row.sample_id for row in rows[:-1]] == [f"h{number:02d}" for number in range(1, 11)]


def test_a_dead_worker_ends_the_file_saying_how_many_were_finished(
    plain: str, monkeypatch: Any
) -> None:
    rows = classified([plain], 2, monkeypatch, Pools(_InProcess(fail_from=3))).results
    assert (rows[-1].status, "after the first 10 " in str(rows[-1].error)) == ("error", True)


def test_a_pool_that_breaks_fails_the_hsd_in_hand_and_no_other(
    plain: str, other: str, monkeypatch: Any
) -> None:
    """The second unit finds the pool broken: the first file keeps 5 rows and ends; the
    second is read whole by a new pool."""
    pools = Pools(_InProcess(fail_from=2))
    rows = classified([plain, other], 2, monkeypatch, pools).results
    serial = classified([other], 1, monkeypatch).results
    assert (len(pools.made), [r.status for r in rows[:6]], rows[6:]) == (
        2,
        ["ok"] * 5 + ["error"],
        serial,
    )


def test_with_the_damage_filter_an_hsd_is_one_unit(
    plain: str, other: str, monkeypatch: Any
) -> None:
    from evehap.core.damage import DamageFilter

    pools = Pools()
    classified([plain, other], 2, monkeypatch, pools, dmg_filter=DamageFilter())
    assert pools.units == 2
