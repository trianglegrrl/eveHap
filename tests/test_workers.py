"""``evehap classify --workers N`` on a multi-sample VCF gives the rows, the files and the
stderr text of a one-worker run (TASKS.md R3).

The command is run as a user runs it, in its own process, so the worker pool is a real one.
What a pool cannot be made to do on demand (a file failing in a later batch, a worker
dying) is tested on ``evehap.workers`` with the units run in this process.
"""

from __future__ import annotations

import os
import subprocess
import sys
from collections.abc import Callable, Sequence
from concurrent.futures import Future
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path
from typing import Any

import pytest

from evehap import debug, inputs, workers
from evehap.adapters.vcf import SAMPLES_PER_PASS, VCFAdapter
from evehap.core.roots import rcrs_sequence
from tests.test_scoring_once import _tree

RCRS = rcrs_sequence()
#: Three batches: two whole and one part
SAMPLES = 2 * SAMPLES_PER_PASS + 22
#: (POS, REF, ALT): the substitutions of H2a2a1's way down from the root that rCRS lacks,
#: a control-region one, an insertion and the 9-base deletion
RECORDS = (
    (73, "A", "G"),
    (263, "A", "G"),
    (315, "C", "CC"),
    (750, "A", "G"),
    (1438, "A", "G"),
    (4769, "A", "G"),
    (8280, RCRS[8279:8289], RCRS[8279]),
    (8860, "A", "G"),
    (15326, "A", "G"),
    (16189, "T", "C"),
)
RUN = "import sys; from evehap.cli import main; sys.exit(main())"


def _genotype(sample: int, record: int) -> str:
    if sample == 77:
        return "."  # a sample with no genotype anywhere: a no-call
    if (sample + record) % 23 == 0:
        return "."
    return "1" if (sample * 7 + record * 3) % 4 else "0"


@pytest.fixture(scope="module")
def vcf(tmp_path_factory: pytest.TempPathFactory) -> str:
    """``SAMPLES`` samples; FORMAT DP is not declared, which every batch notes."""
    names = [f"s{i:03d}" for i in range(SAMPLES)]
    lines = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=MT,length={len(RCRS)}>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "\t".join(
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *names]
        ),
    ]
    for r, (pos, ref, alt) in enumerate(RECORDS):
        assert RCRS[pos - 1 : pos - 1 + len(ref)] == ref
        calls = [f"{_genotype(s, r)}:30" for s in range(SAMPLES)]
        lines.append("\t".join(["MT", str(pos), ".", ref, alt, ".", "PASS", ".", "GT:DP", *calls]))
    path = tmp_path_factory.mktemp("workers") / "many.vcf"
    path.write_text("\n".join(lines) + "\n")
    return str(path)


class Ran:
    def __init__(self, tsv: bytes, json: bytes, stderr: str, code: int) -> None:
        self.tsv, self.json, self.stderr, self.code = tsv, json, stderr, code


def _run(vcf: str, out: Path, *options: str) -> Ran:
    out.mkdir(exist_ok=True)
    command = [sys.executable, "-c", RUN, *[o for o in options if o == "--debug"], "classify"]
    command += [o for o in options if o != "--debug"]
    command += ["-o", str(out / "calls.tsv"), "--json-output", str(out / "calls.json"), vcf]
    done = subprocess.run(command, capture_output=True, text=True, check=False)
    return Ran(
        (out / "calls.tsv").read_bytes(),
        (out / "calls.json").read_bytes(),
        done.stderr.replace(str(out), "OUT"),
        done.returncode,
    )


@pytest.fixture(scope="module")
def one(vcf: str, tmp_path_factory: pytest.TempPathFactory) -> Ran:
    return _run(vcf, tmp_path_factory.mktemp("one"), "--workers", "1")


@pytest.fixture(scope="module", params=[2, 5])
def many(request: pytest.FixtureRequest, vcf: str, tmp_path_factory: pytest.TempPathFactory) -> Ran:
    return _run(vcf, tmp_path_factory.mktemp("many"), "--workers", str(request.param))


def test_the_one_worker_run_calls_every_sample(one: Ran) -> None:
    assert len(one.tsv.splitlines()) == SAMPLES + 1


def test_the_one_worker_run_says_the_undeclared_field_once(one: Ran) -> None:
    assert one.stderr.count("DP") == 1


def test_the_tsv_is_the_one_worker_runs(one: Ran, many: Ran) -> None:
    assert many.tsv == one.tsv


def test_the_json_is_the_one_worker_runs(one: Ran, many: Ran) -> None:
    assert many.json == one.json


def test_stderr_is_the_one_worker_runs(one: Ran, many: Ran) -> None:
    assert many.stderr == one.stderr


def test_the_exit_code_is_the_one_worker_runs(one: Ran, many: Ran) -> None:
    assert many.code == one.code


def test_quiet_stderr_is_the_one_worker_runs(vcf: str, tmp_path: Path) -> None:
    quiet = [_run(vcf, tmp_path / n, "-q", "--workers", n).stderr for n in ("1", "3")]
    assert quiet[1] == quiet[0]


def test_no_workers_option_is_one_worker(vcf: str, tmp_path: Path, one: Ran) -> None:
    assert _run(vcf, tmp_path / "default").tsv == one.tsv


def test_workers_below_one_is_a_usage_error(vcf: str, tmp_path: Path) -> None:
    command = [sys.executable, "-c", RUN, "classify", "--workers", "0", vcf]
    assert subprocess.run(command, capture_output=True, check=False).returncode == 2


@pytest.mark.parametrize(("count", "loaded"), [("1", "False"), ("2", "True")])
def test_the_pool_is_loaded_only_for_more_than_one_worker(
    vcf: str, tmp_path: Path, count: str, loaded: str
) -> None:
    code = (
        "import sys\nfrom evehap.cli import main\n"
        f"try:\n    main(['classify', '-q', '--workers', '{count}', '-o', sys.argv[1], sys.argv[2]])\n"
        "except SystemExit:\n    pass\nprint('evehap.workers' in sys.modules)\n"
    )
    done = subprocess.run(
        [sys.executable, "-c", code, str(tmp_path / "o.tsv"), vcf],
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.stdout.strip() == loaded


# What follows runs the units in this process, in place of a pool


class _InProcess:
    """A pool that runs each unit when it is submitted, here."""

    def __init__(self, fail_from: int | None = None, refuse_from: int | None = None) -> None:
        self.submitted = 0
        self.fail_from = fail_from
        #: The unit from which ``submit`` itself raises, as a pool does once it is broken
        self.refuse_from = refuse_from

    def submit(self, unit: Callable[..., Any], *args: Any) -> Future:
        future: Future = Future()
        self.submitted += 1
        if self.refuse_from is not None and self.submitted >= self.refuse_from:
            raise BrokenProcessPool("a worker died before this unit was handed over")
        if self.fail_from is not None and self.submitted >= self.fail_from:
            future.set_exception(BrokenProcessPool("a worker died"))
        else:
            future.set_result(unit(*args))
        return future

    def shutdown(self, wait: bool = True, cancel_futures: bool = False) -> None:
        pass


def _classifier() -> Any:
    from evehap.core.classifier import Classifier

    return Classifier(_tree("rcrs"), reference=RCRS)


def _rows(
    vcf: str, count: int, monkeypatch: pytest.MonkeyPatch, pool: _InProcess | None = None
) -> list:
    classifier = _classifier()
    if pool is not None:
        monkeypatch.setattr(workers, "_pool", lambda *args: pool)
        monkeypatch.setitem(workers._STATE, "classifier", classifier)
        monkeypatch.setitem(workers._STATE, "quiet", False)
    frozen = b"" if count > 1 else None
    return list(inputs.file_results(vcf, "vcf", (), classifier, None, False, count, frozen))


def _fail_second_batch(monkeypatch: pytest.MonkeyPatch) -> None:
    read = VCFAdapter.read_batch

    def failing(self: VCFAdapter, path: str, batch: Sequence) -> list:
        if batch[0].file_index >= SAMPLES_PER_PASS:
            raise ValueError("the file changed while it was read")
        return read(self, path, batch)

    monkeypatch.setattr(VCFAdapter, "read_batch", failing)


def test_units_run_here_give_the_one_worker_rows(vcf: str, monkeypatch: pytest.MonkeyPatch) -> None:
    assert _rows(vcf, 3, monkeypatch, _InProcess()) == _rows(vcf, 1, monkeypatch)


def test_a_file_failing_in_its_second_batch_keeps_the_first_batchs_rows(
    vcf: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    _fail_second_batch(monkeypatch)
    rows = _rows(vcf, 3, monkeypatch, _InProcess())
    assert len(rows) == SAMPLES_PER_PASS + 1


def test_a_file_failing_in_its_second_batch_gives_the_one_worker_rows(
    vcf: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    _fail_second_batch(monkeypatch)
    assert _rows(vcf, 3, monkeypatch, _InProcess()) == _rows(vcf, 1, monkeypatch)


def test_a_file_failing_in_its_second_batch_gives_the_one_worker_stderr(
    vcf: str, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture
) -> None:
    _fail_second_batch(monkeypatch)
    _rows(vcf, 1, monkeypatch)
    serial = capsys.readouterr().err
    _rows(vcf, 3, monkeypatch, _InProcess())
    assert capsys.readouterr().err == serial


def test_a_dead_worker_keeps_the_rows_before_it(vcf: str, monkeypatch: pytest.MonkeyPatch) -> None:
    rows = _rows(vcf, 3, monkeypatch, _InProcess(fail_from=2))
    assert [row.sample_id for row in rows[:-1]] == [f"s{i:03d}" for i in range(SAMPLES_PER_PASS)]


def test_a_dead_worker_ends_the_file_with_a_failed_row(
    vcf: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    rows = _rows(vcf, 3, monkeypatch, _InProcess(fail_from=2))
    assert rows[-1].status == "error"


def test_a_dead_worker_is_said_with_the_count_finished(
    vcf: str, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture
) -> None:
    _rows(vcf, 3, monkeypatch, _InProcess(fail_from=2))
    assert f"after the first {SAMPLES_PER_PASS}" in capsys.readouterr().err


def test_a_pool_that_breaks_as_a_unit_is_handed_over_keeps_the_rows_before_it(
    vcf: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """``submit`` raises once a worker has died: the two units handed over before it are
    finished and their rows are the file's first."""
    rows = _rows(vcf, 3, monkeypatch, _InProcess(refuse_from=3))
    assert [row.sample_id for row in rows[:-1]] == [
        f"s{i:03d}" for i in range(2 * SAMPLES_PER_PASS)
    ]


def test_a_pool_that_breaks_as_a_unit_is_handed_over_ends_the_file_with_a_failed_row(
    vcf: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    rows = _rows(vcf, 3, monkeypatch, _InProcess(refuse_from=3))
    assert (rows[-1].status, "a worker process stopped" in rows[-1].error) == ("error", True)


def test_a_pool_that_breaks_as_a_unit_is_handed_over_says_the_count_finished(
    vcf: str, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture
) -> None:
    _rows(vcf, 3, monkeypatch, _InProcess(refuse_from=3))
    assert f"after the first {2 * SAMPLES_PER_PASS}" in capsys.readouterr().err


def test_a_pool_broken_from_its_first_unit_gives_the_failed_row_alone(
    vcf: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    rows = _rows(vcf, 3, monkeypatch, _InProcess(refuse_from=1))
    assert [(row.status, "after the first 0" in row.error) for row in rows] == [("error", True)]


def test_a_worker_is_told_the_debug_flag(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(debug, "_forced", False)
    debug.force_debug(True)
    assert debug.debug_enabled() is True


def test_debug_is_off_in_a_worker_not_told(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(debug, "_forced", False)
    assert debug.debug_enabled() is False


def test_a_launcher_script_without_a_main_guard_gives_the_one_worker_rows(
    vcf: str, tmp_path: Path, one: Ran
) -> None:
    """A spawned worker imports the script that started the run unless told not to; a
    script that calls ``main()`` at import would run the whole command again in it."""
    script = tmp_path / "launch.py"
    script.write_text("import sys\nfrom evehap.cli import main\nsys.exit(main())\n")
    out = tmp_path / "calls.tsv"
    command = [sys.executable, str(script), "classify", "-q", "--workers", "2", "-o", str(out), vcf]
    subprocess.run(command, capture_output=True, check=False, timeout=120)
    assert out.read_bytes() == one.tsv


@pytest.fixture()
def planted(vcf: str, tmp_path: Path) -> Path:
    """A ``--workers 2`` run started in a directory that holds a ``multiprocessing.py``
    which leaves a mark if anything imports it; the run's own folder is returned."""
    work = tmp_path / "data"
    work.mkdir()
    mark = tmp_path / "imported"
    (work / "multiprocessing.py").write_text(f"open({str(mark)!r}, 'w').close()\n")
    script = tmp_path / "launch.py"
    script.write_text(f"import sys\nif __name__ == '__main__':\n    {RUN.split('; ', 1)[1]}\n")
    command = [sys.executable, str(script), "classify", "-q", "--workers", "2"]
    command += ["-o", str(tmp_path / "calls.tsv"), vcf]
    environment = {**os.environ, "PYTHONPATH": str(Path(workers.__file__).parents[1])}
    subprocess.run(
        command, capture_output=True, check=False, timeout=120, cwd=work, env=environment
    )
    return tmp_path


def test_a_worker_imports_nothing_from_the_directory_the_run_started_in(planted: Path) -> None:
    assert not (planted / "imported").exists()


def test_a_run_started_beside_a_planted_module_gives_the_one_worker_rows(
    planted: Path, one: Ran
) -> None:
    assert (planted / "calls.tsv").read_bytes() == one.tsv
