"""A worker is handed the classifier in a file it reads when it starts, not down its pipe
(TASKS.md R29).

The bytes are unpickled by the workers, so the file is the run's alone: made with
``mkstemp`` in a directory of the run's own, checked against a digest before it is loaded,
and removed when the pool ends, by a return or an exception (a parent ended by a signal
other than Ctrl-C leaves it). Where no file can be written the
classifier goes down the pipe, as before.
"""

from __future__ import annotations

import hashlib
import os
import pickle
import signal
import stat
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import pytest

from evehap import worker_handover, workers
from evehap.worker_handover import Filed, handed_bytes, handed_over
from tests.test_workers import RUN, _InProcess
from tests.workers_held import PIPE_HOLDS, ROW_SAID, with_default_signals, write_held_hsd
from tests.workers_inputs import Pools, classified, plain_records, run_command, write_fasta

FROZEN = pickle.dumps({"a classifier": list(range(5000))})


@pytest.fixture
def folder(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """An empty directory that temporary files of this test are made in."""
    path = tmp_path / "tmp"
    path.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(path))
    return path


@pytest.fixture(scope="module")
def fasta(tmp_path_factory: pytest.TempPathFactory) -> str:
    return write_fasta(tmp_path_factory.mktemp("start") / "plain.fasta", plain_records())


# --- the file ----------------------------------------------------------------------------------


def test_the_classifier_is_handed_over_as_a_file(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Filed)


def test_the_file_holds_the_classifier(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert Path(handed.path).read_bytes() == FROZEN  # type: ignore[union-attr]


def test_what_a_worker_is_sent_is_small(folder: Path) -> None:
    """The reason for the file: what is written down a new worker's pipe fits the pipe
    (64 KiB at least), so starting a worker does not wait for it to read."""
    with handed_over(FROZEN * 50) as handed:
        assert len(pickle.dumps(handed)) < 1024


def test_the_file_is_the_owner_s_alone(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        mode = stat.S_IMODE(os.stat(handed.path).st_mode)  # type: ignore[union-attr]
    assert mode == 0o600


def test_the_file_is_in_a_directory_of_the_owner_s_alone(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        inside = Path(handed.path).parent  # type: ignore[union-attr]
        mode = stat.S_IMODE(inside.stat().st_mode)
    assert (mode, inside.parent) == (0o700, folder)


def test_two_hand_overs_are_two_files(folder: Path) -> None:
    with handed_over(FROZEN) as one, handed_over(FROZEN) as other:
        assert one.path != other.path  # type: ignore[union-attr]


def test_the_file_is_removed_when_the_pool_ends(folder: Path) -> None:
    with handed_over(FROZEN):
        pass
    assert list(folder.iterdir()) == []


@pytest.mark.parametrize("error", [RuntimeError, KeyboardInterrupt, SystemExit])
def test_the_file_is_removed_when_the_run_raises(folder: Path, error: type) -> None:
    with pytest.raises(error), handed_over(FROZEN):
        raise error
    assert list(folder.iterdir()) == []


# --- what a worker reads --------------------------------------------------------------------------


def test_a_worker_reads_the_classifier_from_the_file(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert handed_bytes(handed) == FROZEN


def test_a_worker_reads_its_own_pool_s_file(folder: Path) -> None:
    """Two pools at once (two runs on one machine): each worker reads the file it was
    sent, not the newest."""
    other = pickle.dumps("another run's classifier")
    with handed_over(FROZEN) as handed, handed_over(other) as later:
        assert (handed_bytes(handed), handed_bytes(later)) == (FROZEN, other)


def test_a_worker_takes_bytes_as_they_are() -> None:
    assert handed_bytes(FROZEN) == FROZEN


def test_a_worker_refuses_a_file_that_is_not_the_parent_s(folder: Path) -> None:
    """Another file at the path (an earlier pool's, or one put there): its digest is not
    the one the parent sent, and it is not unpickled."""
    with handed_over(FROZEN) as handed:
        Path(handed.path).write_bytes(pickle.dumps("something else"))  # type: ignore[union-attr]
        with pytest.raises(RuntimeError, match="is not the one"):
            handed_bytes(handed)


def test_the_digest_is_of_the_classifier(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert handed.digest == hashlib.sha256(FROZEN).hexdigest()  # type: ignore[union-attr]


def test_start_loads_the_classifier_of_the_file(folder: Path, monkeypatch: Any) -> None:
    monkeypatch.setitem(workers._STATE, "classifier", None)
    monkeypatch.setattr(signal, "signal", lambda *args: None)
    with handed_over(FROZEN) as handed:
        workers._start(handed, False, True)
    assert workers._STATE["classifier"] == pickle.loads(FROZEN)


# --- no file can be written ----------------------------------------------------------------------


def _refuse(name: str, monkeypatch: Any) -> None:
    def refused(*args: Any, **kwargs: Any) -> Any:
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(worker_handover.tempfile, name, refused)


@pytest.mark.parametrize("name", ["mkdtemp", "mkstemp"])
def test_without_a_place_for_the_file_the_bytes_are_handed_over(
    folder: Path, monkeypatch: Any, name: str
) -> None:
    _refuse(name, monkeypatch)
    with handed_over(FROZEN) as handed:
        assert handed == FROZEN


def test_a_file_that_cannot_be_written_whole_is_not_handed_over(
    folder: Path, monkeypatch: Any
) -> None:
    """A full disk: the write fails part-way; the bytes go down the pipe, and nothing
    is left behind."""

    def full(*args: Any) -> int:
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(worker_handover, "_write", full)
    with handed_over(FROZEN) as handed:
        kept = (handed, [p.name for p in folder.iterdir() for p in p.iterdir()])
    assert (kept, list(folder.iterdir())) == ((FROZEN, []), [])


def test_a_directory_that_cannot_be_removed_does_not_fail_the_run(
    folder: Path, monkeypatch: Any
) -> None:
    def refused(path: str, **kwargs: Any) -> None:
        if not kwargs.get("ignore_errors"):
            raise OSError(13, "Permission denied")

    monkeypatch.setattr(worker_handover.shutil, "rmtree", refused)
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Filed)


# --- the pool ----------------------------------------------------------------------------------


class _Recording:
    """Stands in for ``workers._pool``: keeps what each pool was started with, and
    whether its file was there."""

    def __init__(self, *pools: _InProcess) -> None:
        self.pools = Pools(*pools)
        self.handed: list[Any] = []
        self.there: list[bool] = []
        self.earlier_there: list[bool] = []

    def __call__(self, count: int, handed: Any, quiet: bool) -> Any:
        self.earlier_there.append(any(os.path.exists(h.path) for h in self.handed))
        self.handed.append(handed)
        self.there.append(os.path.exists(handed.path))
        return self.pools(count, handed, quiet)


def test_a_pool_is_started_with_the_file_not_the_bytes(
    folder: Path, fasta: str, monkeypatch: Any
) -> None:
    pool = _Recording()
    classified([fasta], 2, monkeypatch, pool)  # type: ignore[arg-type]
    assert ([type(h) for h in pool.handed], pool.there) == ([Filed], [True])


def test_nothing_is_left_after_a_run(folder: Path, fasta: str, monkeypatch: Any) -> None:
    classified([fasta], 2, monkeypatch)
    assert list(folder.iterdir()) == []


def test_nothing_is_left_after_a_pool_breaks(folder: Path, fasta: str, monkeypatch: Any) -> None:
    classified([fasta, fasta], 2, monkeypatch, Pools(_InProcess(fail_from=2)))
    assert list(folder.iterdir()) == []


def test_the_pool_after_a_break_has_a_file_of_its_own(
    folder: Path, fasta: str, monkeypatch: Any
) -> None:
    """The broken pool's file is gone before the new pool's is made: no worker of the
    new pool can read the old one."""
    pool = _Recording(_InProcess(fail_from=2))
    classified([fasta, fasta], 2, monkeypatch, pool)  # type: ignore[arg-type]
    paths = {h.path for h in pool.handed}
    assert (len(paths), pool.there, pool.earlier_there) == (2, [True, True], [False, False])


def test_nothing_is_left_after_an_interrupt(folder: Path, fasta: str, monkeypatch: Any) -> None:
    class Interrupted(_InProcess):
        def submit(self, unit: Any, *args: Any) -> Any:
            if self.submitted == 3:
                raise KeyboardInterrupt
            return super().submit(unit, *args)

    run = classified([fasta], 2, monkeypatch, Pools(Interrupted()))
    assert (run.interrupted_at, list(folder.iterdir())) == (fasta, [])


def test_nothing_is_left_when_a_unit_raises_in_the_parent(
    folder: Path, fasta: str, monkeypatch: Any
) -> None:
    class Failing(_InProcess):
        def submit(self, unit: Any, *args: Any) -> Any:
            raise MemoryError

    with pytest.raises(MemoryError):
        classified([fasta], 2, monkeypatch, Pools(Failing()))
    assert list(folder.iterdir()) == []


# --- the command, a real pool ---------------------------------------------------------------------


def _command(source: str, out: Path, count: str) -> list[str]:
    return [sys.executable, "-c", RUN, "classify", "--workers", count, "-o", str(out), source]


def test_the_command_leaves_no_file(fasta: str, tmp_path: Path) -> None:
    temp = tmp_path / "tmp"
    temp.mkdir()
    env = {**os.environ, "TMPDIR": str(temp)}
    done = subprocess.run(_command(fasta, tmp_path / "o.tsv", "2"), env=env, capture_output=True)
    assert (done.returncode, list(temp.iterdir())) == (0, [])


def _children(pid: int) -> list[int]:
    listed = subprocess.run(["pgrep", "-P", str(pid)], capture_output=True, text=True).stdout
    return [int(child) for child in listed.split()]


@pytest.fixture(scope="module")
def held(tmp_path_factory: pytest.TempPathFactory) -> str:
    """A file whose run is held until the test reads its stderr (``tests.workers_held``),
    so that a signal arrives while units are out however late it is sent."""
    return write_held_hsd(tmp_path_factory.mktemp("start") / "held.hsd")


def _running_with_its_file(source: str, tmp_path: Path) -> tuple[subprocess.Popen, Path]:
    """The command started on 2 workers, once its file is there and a row is said. Its
    stderr is not read past that row: run on ``held``, it cannot end until it is."""
    temp = tmp_path / "tmp"
    temp.mkdir()
    env = {**os.environ, "TMPDIR": str(temp)}
    command = _command(source, tmp_path / "o.tsv", "2")
    running = subprocess.Popen(
        with_default_signals(command), env=env, stderr=subprocess.PIPE, text=True
    )
    assert running.stderr is not None
    for line in running.stderr:
        if ROW_SAID in line:
            break
    return running, temp


def test_the_held_run_says_more_than_a_pipe_holds(held: str, tmp_path: Path) -> None:
    """What holds the run: read whole, its stderr is several pipes full."""
    done = subprocess.run(_command(held, tmp_path / "o.tsv", "2"), capture_output=True)
    assert len(done.stderr) > 4 * PIPE_HOLDS


def test_the_held_run_ends_well_when_it_is_read(held: str, tmp_path: Path) -> None:
    done = subprocess.run(_command(held, tmp_path / "o.tsv", "2"), capture_output=True)
    assert done.returncode == 0


@pytest.mark.skipif(sys.platform == "win32", reason="signals")
def test_a_killed_worker_leaves_no_file(held: str, tmp_path: Path) -> None:
    running, temp = _running_with_its_file(held, tmp_path)
    during = len(list(temp.iterdir()))
    os.kill(_children(running.pid)[-1], signal.SIGKILL)
    running.communicate(timeout=120)
    assert (during, running.returncode, list(temp.iterdir())) == (1, 1, [])


@pytest.mark.skipif(sys.platform == "win32", reason="signals")
def test_ctrl_c_leaves_no_file(held: str, tmp_path: Path) -> None:
    """Exit 130 says the signal found the run going: one that had ended gives 0."""
    running, temp = _running_with_its_file(held, tmp_path)
    running.send_signal(signal.SIGINT)
    running.communicate(timeout=120)
    assert (running.returncode, list(temp.iterdir())) == (130, [])


@pytest.mark.parametrize("method", ["spawn", "fork"])
def test_the_hand_over_works_however_workers_are_started(
    fasta: str, tmp_path: Path, method: str
) -> None:
    """eveHap starts workers with spawn on every platform; the file does not depend
    on it."""
    if method not in __import__("multiprocessing").get_all_start_methods():
        pytest.skip(f"no {method} here")
    code = (
        "import sys\nfrom evehap import workers\nfrom evehap.cli import main\n"
        f"workers.START_METHOD = {method!r}\n"
        "if __name__ == '__main__':\n    sys.exit(main())\n"
    )
    script = tmp_path / "run.py"
    script.write_text(code)
    command = [sys.executable, str(script), "classify", "-q", "--workers", "2"]
    command += ["-o", str(tmp_path / "o.tsv"), fasta]
    done = subprocess.run(command, capture_output=True, text=True, cwd=Path(__file__).parent.parent)
    one = run_command([fasta], tmp_path / "one", "-q")
    assert (done.returncode, done.stderr, (tmp_path / "o.tsv").read_bytes()) == (0, "", one.tsv)
