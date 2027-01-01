"""``evehap classify --workers N`` on several input files gives the rows, the files and the
stderr text of a one-worker run (TASKS.md R27).

A FASTA of several records and a VCF of several batches go out in units; any other file is
one unit, read by a worker as one process reads it. A pool that breaks fails the file in
hand, and the files after it are read by a new pool.
"""

from __future__ import annotations

import shutil
from pathlib import Path
from typing import Any

import pytest

from evehap import worker_run
from evehap.core.damage import DamageFilter
from tests.test_workers import RECORDS, _InProcess
from tests.test_workers import vcf as vcf  # noqa: F401 - the fixture
from tests.workers_inputs import (
    FIXTURES,
    PLAIN,
    Pools,
    classified,
    mixed_records,
    plain_records,
    run_command,
    write_fasta,
)

BAMS = [str(FIXTURES / "ERR1341819.chrM.bam"), str(FIXTURES / "ERR1341839.chrM.bam")]
HSD = str(FIXTURES / "synthetic_samples.hsd")
#: A file that is one unit: an array export is not split
ARRAY = str(FIXTURES / "arrays" / "yoruba_23andme.txt")


@pytest.fixture(scope="module")
def folder(tmp_path_factory: pytest.TempPathFactory) -> Path:
    path = tmp_path_factory.mktemp("files")
    write_fasta(path / "mixed.fasta", mixed_records()[:24])
    write_fasta(path / "plain.fasta.gz", plain_records(), compress=True)
    write_fasta(path / "other.fasta", plain_records("q"))
    write_fasta(path / "single.fasta", plain_records()[:1])
    fragments = [
        (f"f{n}", text[1000 * n : 1000 * n + 900])
        for n, (_, text) in enumerate(plain_records()[:3])
    ]
    write_fasta(path / "fragments.fasta", fragments)
    (path / "notes.txt").write_text("not an input\n")
    (path / "empty.fasta").write_text("")
    cut = Path(BAMS[0]).read_bytes()
    (path / "cut.bam").write_bytes(cut[: len(cut) // 2])
    shutil.copy(BAMS[1] + ".bai", path / "cut.bam.bai")
    shutil.copy(BAMS[1], path / "unindexed.bam")
    shutil.copy(FIXTURES / "circularmapper" / "elongated.cram", path / "unindexed.cram")
    return path


def _mixed(folder: Path, vcf: str) -> list[str]:  # noqa: F811
    """Every kind of input, a repeat, and the ones that cannot be read, in the middle."""
    return [
        BAMS[0],
        str(folder / "mixed.fasta"),
        HSD,
        str(folder / "notes.txt"),
        vcf,
        str(folder),
        str(folder / "plain.fasta.gz"),
        str(folder / "empty.fasta"),
        str(FIXTURES / "arrays" / "yoruba_23andme.txt"),
        str(folder / "fragments.fasta"),
        str(FIXTURES / "circularmapper" / "realigned.bam"),
        str(folder / "single.fasta"),
        BAMS[0],
        str(folder / "mixed.fasta"),
        BAMS[1],
    ]


# --- the command, a real pool ------------------------------------------------------------------


@pytest.mark.parametrize("workers", ["2", "4"])
def test_mixed_files_are_the_one_worker_runs(
    folder: Path, vcf: str, tmp_path: Path, workers: str  # noqa: F811
) -> None:
    files = _mixed(folder, vcf)
    ran = [run_command(files, tmp_path / n, "--workers", n) for n in ("1", workers)]
    assert ran[1] == ran[0]


def test_the_mixed_files_give_failed_rows_and_calls(
    folder: Path, vcf: str, tmp_path: Path
) -> None:  # noqa: F811
    """By hand: the text file, the directory and the empty FASTA cannot be read."""
    ran = run_command(_mixed(folder, vcf), tmp_path / "1", "-q")
    assert (ran.stderr.count("  Error: ") >= 3, ran.code) == (True, 1)


def test_bams_with_the_damage_filter_are_the_one_worker_runs(tmp_path: Path) -> None:
    options = ("--damage-filter", "--library-type", "double-stranded")
    ran = [run_command(BAMS * 3, tmp_path / n, *options, "--workers", n) for n in ("1", "3")]
    assert ("Damage filter: " in ran[0].stderr, ran[1]) == (True, ran[0])


def test_what_htslib_says_itself_comes_in_its_file_s_turn(folder: Path, tmp_path: Path) -> None:
    """Of a CRAM without an index htslib writes a line on the process's stderr itself,
    not through Python; a BAM cut short and one without an index fail in Python."""
    files = [BAMS[0], str(folder / "unindexed.cram"), str(folder / "cut.bam"), BAMS[1]]
    files += [str(folder / "unindexed.bam"), str(folder / "unindexed.cram"), BAMS[0]]
    ran = [run_command(files, tmp_path / n, "--workers", n) for n in ("1", "3")]
    assert (ran[0].stderr.count("[E::cram_index_load]"), ran[1]) == (2, ran[0])


def test_two_fastas_with_the_damage_filter_are_the_one_worker_runs(
    folder: Path, tmp_path: Path
) -> None:
    files = [str(folder / "mixed.fasta"), str(folder / "single.fasta")]
    options = ("--damage-filter", "--library-type", "double-stranded")
    ran = [run_command(files, tmp_path / n, *options, "--workers", n) for n in ("1", "2")]
    assert ran[1] == ran[0]


# --- the units, run in this process ------------------------------------------------------------


def test_units_run_here_give_the_one_worker_rows(
    folder: Path, vcf: str, monkeypatch: Any
) -> None:  # noqa: F811
    files = _mixed(folder, vcf)
    assert classified(files, 3, monkeypatch) == classified(files, 1, monkeypatch)


def test_units_run_here_give_the_one_worker_stderr(
    folder: Path, vcf: str, monkeypatch: Any, capsys: pytest.CaptureFixture  # noqa: F811
) -> None:
    files = _mixed(folder, vcf)
    classified(files, 1, monkeypatch)
    serial = capsys.readouterr().err
    classified(files, 3, monkeypatch)
    assert capsys.readouterr().err == serial


def test_a_file_s_warning_is_said_once(
    folder: Path, vcf: str, monkeypatch: Any, capsys: Any
) -> None:  # noqa: F811
    """By hand: the fragments' warning once, and the VCF's undeclared field once, though
    the VCF is read in three units."""
    classified([str(folder / "fragments.fasta"), vcf], 3, monkeypatch)
    said = capsys.readouterr().err
    assert (said.count("they look like fragments"), said.count("DP"), len(RECORDS)) == (1, 1, 10)


def test_one_file_that_is_one_unit_starts_no_pool(monkeypatch: Any) -> None:
    pools = Pools()
    run = classified([BAMS[0]], 4, monkeypatch, pools)
    assert (len(run.results), pools.made) == (1, [])


def test_a_file_is_a_unit_and_records_and_rows_are_units(folder: Path, monkeypatch: Any) -> None:
    """By hand: a BAM, an array export and a one-record FASTA are a unit each; the HSD's
    4 rows on 2 workers are 4 units, and 40 records are 8."""
    pools = Pools()
    files = [BAMS[0], ARRAY, HSD, str(folder / "single.fasta"), str(folder / "other.fasta")]
    classified(files, 2, monkeypatch, pools)
    assert (pools.units, len(pools.made)) == (3 + 4 + 8, 1)


def test_with_the_damage_filter_every_file_is_a_unit(folder: Path, monkeypatch: Any) -> None:
    """By hand: two FASTA files, 40 records and 24, are two units, not 8 and 6: the
    worker reads each with the filter, as one process does."""
    pools = Pools()
    files = [str(folder / "other.fasta"), str(folder / "mixed.fasta")]
    classified(files, 2, monkeypatch, pools, dmg_filter=DamageFilter())
    assert pools.units == 2


def test_units_are_handed_over_two_a_worker_ahead_at_most(folder: Path, monkeypatch: Any) -> None:
    """By hand: 2 workers, so 4 units at most are out when a unit's rows are asked for;
    the parent holds no more of a file than that."""
    pools = Pools()
    ahead: list[int] = []
    rows_of = worker_run._rows_of

    def counted(queued: Any, hand: Any, path: str) -> Any:
        if queued.future is not None:
            ahead.append(pools.units - len(ahead))
        return rows_of(queued, hand, path)

    monkeypatch.setattr(worker_run, "_rows_of", counted)
    classified(_two_fastas(folder), 2, monkeypatch, pools)
    assert (max(ahead), len(ahead)) == (4, 16)


def _two_fastas(folder: Path) -> list[str]:
    return [str(folder / "other.fasta"), str(folder / "plain.fasta.gz")]


def test_a_pool_that_breaks_fails_the_fasta_in_hand_and_no_other(
    folder: Path, monkeypatch: Any
) -> None:
    """5 a unit. The second unit finds the pool broken: the first file keeps 5 rows and
    ends; the second is read whole by a new pool."""
    files = _two_fastas(folder)
    pools = Pools(_InProcess(fail_from=2))
    rows = classified(files, 2, monkeypatch, pools).results
    serial = classified(files[1:], 1, monkeypatch).results
    assert (len(pools.made), [r.status for r in rows[:6]], rows[6:]) == (
        2,
        ["ok"] * 5 + ["error"],
        serial,
    )


def test_the_failed_file_s_row_says_a_worker_stopped(folder: Path, monkeypatch: Any) -> None:
    rows = classified(_two_fastas(folder), 2, monkeypatch, Pools(_InProcess(fail_from=2))).results
    assert "a worker process stopped; the samples after the first 5 were not" in str(rows[5].error)


def test_a_pool_that_refuses_units_fails_the_fasta_in_hand_and_no_other(
    folder: Path, monkeypatch: Any
) -> None:
    files = _two_fastas(folder)
    pools = Pools(_InProcess(refuse_from=2))
    rows = classified(files, 2, monkeypatch, pools).results
    assert (len(pools.made), len(rows)) == (2, 5 + 1 + PLAIN)


def test_a_pool_that_breaks_fails_the_file_in_hand_and_no_other(monkeypatch: Any) -> None:
    """Three files, a unit each: the second finds the pool broken."""
    files = [BAMS[0], ARRAY, BAMS[1]]
    pools = Pools(_InProcess(fail_from=2))
    run = classified(files, 2, monkeypatch, pools)
    serial = classified(files, 1, monkeypatch).results
    failed = [row for row in run.results if row.input == ARRAY]
    kept = [row for row in run.results if row.input != ARRAY]
    assert (len(pools.made), [r.status for r in failed], kept) == (
        2,
        ["error"],
        [row for row in serial if row.input != ARRAY],
    )


def test_the_file_in_hand_s_row_says_it_was_not_classified(monkeypatch: Any) -> None:
    run = classified([BAMS[0], ARRAY, BAMS[1]], 2, monkeypatch, Pools(_InProcess(fail_from=2)))
    failed = [row.error for row in run.results if row.input == ARRAY]
    assert failed == [f"{ARRAY}: a worker process stopped; the file was not classified"]


def test_every_pool_breaking_ends_with_a_failed_row_a_file(monkeypatch: Any) -> None:
    files = [BAMS[0], HSD, BAMS[1]]
    pools = Pools(*[_InProcess(fail_from=1) for _ in range(3)])
    run = classified(files, 2, monkeypatch, pools)
    assert [(row.input, row.status) for row in run.results] == [(f, "error") for f in files]


def test_an_interrupt_names_the_file_in_hand(folder: Path, monkeypatch: Any) -> None:
    class Interrupted(_InProcess):
        def submit(self, unit: Any, *args: Any) -> Any:
            if self.submitted == 10:
                raise KeyboardInterrupt
            return super().submit(unit, *args)

    files = _two_fastas(folder)
    run = classified(files, 2, monkeypatch, Pools(Interrupted()))
    assert (run.interrupted_at in files, run.not_finished >= 1, len(run.results) > 0) == (
        True,
        True,
        True,
    )
