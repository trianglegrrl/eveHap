"""A worker is handed the classifier in an open file with no name, not down its pipe
(TASKS.md R29; by descriptor since R30).

The parent writes the bytes once to a temporary file that has no name and sends each
worker the descriptor as it starts, with the size and the SHA-256; the worker loads
nothing that does not have that digest. With no name nothing is left however the run
ends. Where no file can be written, and on Windows, the classifier goes down the pipe,
as before.
"""

from __future__ import annotations

import hashlib
import os
import pickle
import signal
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from multiprocessing import context, popen_spawn_posix
from pathlib import Path
from typing import Any

import pytest

from evehap import worker_handover, workers
from evehap.worker_handover import Opened, handed_bytes, handed_over
from tests.test_workers import RUN, _InProcess
from tests.workers_held import PIPE_HOLDS, ROW_SAID, with_default_signals, write_held_hsd
from tests.workers_inputs import Pools, classified, plain_records, run_command, write_fasta

FROZEN = pickle.dumps({"a classifier": list(range(5000))})

pytestmark = pytest.mark.skipif(sys.platform == "win32", reason="descriptors are not passed")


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


def _is_open(descriptor: int) -> bool:
    try:
        os.fstat(descriptor)
    except OSError:
        return False
    return True


def _open_descriptors() -> int:
    """How many descriptors this process has open."""
    return sum(_is_open(descriptor) for descriptor in range(256))


# --- the file ----------------------------------------------------------------------------------


def test_the_classifier_is_handed_over_as_an_open_file(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Opened)


def test_the_file_holds_the_classifier(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Opened)
        assert os.pread(handed.descriptor, len(FROZEN) + 1, 0) == FROZEN


def test_the_file_has_no_name_in_the_temporary_directory(folder: Path) -> None:
    with handed_over(FROZEN):
        assert list(folder.iterdir()) == []


def test_the_file_has_no_name_anywhere(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Opened)
        assert os.fstat(handed.descriptor).st_nlink == 0


def test_the_file_is_in_the_temporary_directory_s_file_system(folder: Path) -> None:
    """TMPDIR is honoured: a user who points it at scratch gets the file there."""
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Opened)
        assert os.fstat(handed.descriptor).st_dev == folder.stat().st_dev


def test_the_size_is_the_classifier_s(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Opened)
        assert handed.size == len(FROZEN)


def test_the_digest_is_of_the_classifier(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Opened)
        assert handed.digest == hashlib.sha256(FROZEN).hexdigest()


def test_two_hand_overs_are_two_files(folder: Path) -> None:
    with handed_over(FROZEN) as one, handed_over(FROZEN) as other:
        assert isinstance(one, Opened) and isinstance(other, Opened)
        assert os.fstat(one.descriptor).st_ino != os.fstat(other.descriptor).st_ino


def test_the_file_is_closed_when_the_pool_ends(folder: Path) -> None:
    before = _open_descriptors()
    with handed_over(FROZEN):
        pass
    assert _open_descriptors() == before


@pytest.mark.parametrize("error", [RuntimeError, KeyboardInterrupt, SystemExit])
def test_the_file_is_closed_when_the_run_raises(folder: Path, error: type) -> None:
    before = _open_descriptors()
    with pytest.raises(error), handed_over(FROZEN):
        raise error
    assert _open_descriptors() == before


# --- what a worker being spawned is sent ----------------------------------------------------------


class _Spawning:
    """As while ``multiprocessing`` starts a worker with ``spawn``: what is pickled then
    may name descriptors for the new process, and ``passed`` are the ones it named."""

    def __init__(self) -> None:
        popen: Any = object.__new__(popen_spawn_posix.Popen)
        popen._fds = []  # what Popen.__init__ sets before it launches
        self.popen: Any = popen

    @property
    def passed(self) -> list[int]:
        return list(self.popen._fds)


@pytest.fixture
def spawning() -> Iterator[_Spawning]:
    made = _Spawning()
    context.set_spawning_popen(made.popen)
    yield made
    context.set_spawning_popen(None)


@pytest.fixture
def opened(folder: Path) -> Iterator[Opened]:
    """A hand-over on a descriptor of the test's own, since the worker's side closes the
    one it is given and here both sides are this process."""
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Opened)
        copy = os.dup(handed.descriptor)
        yield Opened(copy, handed.size, handed.digest)
        if _is_open(copy):
            os.close(copy)


def test_what_a_worker_is_sent_is_small(opened: Opened, spawning: _Spawning) -> None:
    """The reason for the file: what is written down a new worker's pipe fits the pipe
    (64 KiB at least), so starting a worker does not wait for it to read."""
    assert len(pickle.dumps(opened)) < 1024


def test_the_descriptor_is_passed_to_the_worker_being_started(
    opened: Opened, spawning: _Spawning
) -> None:
    pickle.dumps(opened)
    assert spawning.passed == [opened.descriptor]


def test_a_spawned_worker_unpickles_the_classifier_s_bytes(
    opened: Opened, spawning: _Spawning
) -> None:
    assert pickle.loads(pickle.dumps(opened)) == FROZEN


def test_a_spawned_worker_closes_the_descriptor_it_was_given(
    opened: Opened, spawning: _Spawning
) -> None:
    pickle.loads(pickle.dumps(opened))
    assert not _is_open(opened.descriptor)


def test_a_spawned_worker_closes_the_descriptor_of_a_file_it_refuses(
    opened: Opened, spawning: _Spawning
) -> None:
    sent = pickle.dumps(opened._replace(digest="0" * 64))
    with pytest.raises(RuntimeError):
        pickle.loads(sent)
    assert not _is_open(opened.descriptor)


def test_it_is_pickled_only_as_a_worker_starts(opened: Opened) -> None:
    """At any other time there is no process to give the descriptor to, and Python would
    start a thread that serves it to whoever asks."""
    with pytest.raises(RuntimeError, match="only as a worker process starts"):
        pickle.dumps(opened)


# --- what a worker reads --------------------------------------------------------------------------


def test_a_worker_reads_the_classifier_from_the_file(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert handed_bytes(handed) == FROZEN


def test_every_worker_reads_the_whole_file(folder: Path) -> None:
    """The workers of a pool share one open file, and so one offset."""
    with handed_over(FROZEN) as handed:
        assert (handed_bytes(handed), handed_bytes(handed)) == (FROZEN, FROZEN)


def test_reading_leaves_the_file_s_offset_where_it_was(folder: Path) -> None:
    """The offset is the one thing the workers of a pool share: a worker that moved it
    to read (a seek, then a read) would move it under another that is reading."""
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Opened)
        os.lseek(handed.descriptor, 7, os.SEEK_SET)
        handed_bytes(handed)
        assert os.lseek(handed.descriptor, 0, os.SEEK_CUR) == 7


def test_a_read_that_gives_less_than_asked_is_read_on(
    folder: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pread = os.pread
    monkeypatch.setattr(
        worker_handover.os, "pread", lambda fd, size, at: pread(fd, min(size, 1000), at)
    )
    with handed_over(FROZEN) as handed:
        assert handed_bytes(handed) == FROZEN


def test_a_worker_reads_its_own_pool_s_file(folder: Path) -> None:
    """Two pools at once: each worker reads the file it was given, not the newest."""
    other = pickle.dumps("another run's classifier")
    with handed_over(FROZEN) as handed, handed_over(other) as later:
        assert (handed_bytes(handed), handed_bytes(later)) == (FROZEN, other)


def test_a_worker_takes_bytes_as_they_are() -> None:
    assert handed_bytes(FROZEN) == FROZEN


def test_a_worker_refuses_other_bytes(folder: Path) -> None:
    """The descriptor's number has come to mean another file: its digest is not the one
    the parent sent, and it is not unpickled."""
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Opened)
        os.pwrite(handed.descriptor, pickle.dumps("something else"), 0)
        with pytest.raises(RuntimeError, match="is not the one"):
            handed_bytes(handed)


def test_a_worker_refuses_a_file_cut_short(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Opened)
        os.ftruncate(handed.descriptor, 1000)
        with pytest.raises(RuntimeError, match="is not the one"):
            handed_bytes(handed)


def test_a_worker_refuses_a_longer_file_s_start(folder: Path) -> None:
    """Only ``size`` bytes are read, and they must be the parent's."""
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Opened)
        with pytest.raises(RuntimeError, match="is not the one"):
            handed_bytes(handed._replace(size=handed.size - 1))


def test_a_forked_worker_loads_the_classifier_of_the_file(folder: Path, monkeypatch: Any) -> None:
    """Nothing is pickled for a forked worker: it is given the open file itself."""
    monkeypatch.setitem(workers._STATE, "classifier", None)
    monkeypatch.setattr(signal, "signal", lambda *args: None)
    with handed_over(FROZEN) as handed:
        workers._start(handed, False, True)
    assert workers._STATE["classifier"] == pickle.loads(FROZEN)


def test_a_spawned_worker_loads_the_classifier_of_the_bytes(monkeypatch: Any) -> None:
    monkeypatch.setitem(workers._STATE, "classifier", None)
    monkeypatch.setattr(signal, "signal", lambda *args: None)
    workers._start(FROZEN, False, True)
    assert workers._STATE["classifier"] == pickle.loads(FROZEN)


# --- no file can be written ----------------------------------------------------------------------


def test_without_a_place_for_the_file_the_bytes_are_handed_over(
    folder: Path, monkeypatch: Any
) -> None:
    def refused(*args: Any, **kwargs: Any) -> Any:
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(worker_handover.tempfile, "TemporaryFile", refused)
    with handed_over(FROZEN) as handed:
        assert handed == FROZEN


def test_a_file_that_cannot_be_written_whole_is_not_handed_over(
    folder: Path, monkeypatch: Any
) -> None:
    """A full disk: the write fails part-way and the bytes go down the pipe."""

    def full(*args: Any) -> None:
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(worker_handover, "_write_whole", full)
    with handed_over(FROZEN) as handed:
        assert handed == FROZEN


def test_a_file_that_cannot_be_written_whole_is_closed_at_once(
    folder: Path, monkeypatch: Any
) -> None:
    def full(*args: Any) -> None:
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(worker_handover, "_write_whole", full)
    before = _open_descriptors()
    with handed_over(FROZEN):
        assert _open_descriptors() == before


class _Sparing:
    """A file that takes 1,000 bytes a write at the most."""

    def __init__(self) -> None:
        self.taken = b""

    def write(self, data: Any) -> int:
        self.taken += bytes(data[:1000])
        return len(data[:1000])


def test_a_write_that_takes_less_than_given_is_written_on() -> None:
    file = _Sparing()
    worker_handover._write_whole(file, FROZEN)
    assert file.taken == FROZEN


def test_without_a_way_to_pass_a_descriptor_the_bytes_are_handed_over(
    folder: Path, monkeypatch: Any
) -> None:
    """``multiprocessing.reduction.DupFd`` is not in the library's documentation: a
    Python without it runs as Windows does, not at all."""
    monkeypatch.delattr(worker_handover.reduction, "DupFd")
    with handed_over(FROZEN) as handed:
        assert handed == FROZEN


def test_on_windows_the_bytes_are_handed_over(folder: Path, monkeypatch: Any) -> None:
    """Windows passes no descriptor this way."""
    monkeypatch.setattr(worker_handover.sys, "platform", "win32")
    with handed_over(FROZEN) as handed:
        assert handed == FROZEN


# --- the pool ----------------------------------------------------------------------------------


class _Recording:
    """Stands in for ``workers._pool``: keeps what each pool was started with, whether
    its file was open then and which file it was."""

    def __init__(self, *pools: _InProcess) -> None:
        self.pools = Pools(*pools)
        self.handed: list[Any] = []
        self.open: list[bool] = []
        self.files: list[int] = []

    def __call__(self, count: int, handed: Any, quiet: bool) -> Any:
        self.handed.append(handed)
        self.open.append(_is_open(handed.descriptor))
        self.files.append(os.fstat(handed.descriptor).st_ino)
        return self.pools(count, handed, quiet)


def test_a_pool_is_started_with_the_open_file_not_the_bytes(
    folder: Path, fasta: str, monkeypatch: Any
) -> None:
    pool = _Recording()
    classified([fasta], 2, monkeypatch, pool)  # type: ignore[arg-type]
    assert ([type(h) for h in pool.handed], pool.open) == ([Opened], [True])


def test_no_file_is_open_after_a_run(folder: Path, fasta: str, monkeypatch: Any) -> None:
    before = _open_descriptors()
    classified([fasta], 2, monkeypatch)
    assert _open_descriptors() == before


def test_no_file_is_open_after_a_pool_breaks(folder: Path, fasta: str, monkeypatch: Any) -> None:
    before = _open_descriptors()
    classified([fasta, fasta], 2, monkeypatch, Pools(_InProcess(fail_from=2)))
    assert _open_descriptors() == before


def test_the_pool_after_a_break_has_a_file_of_its_own(
    folder: Path, fasta: str, monkeypatch: Any
) -> None:
    pool = _Recording(_InProcess(fail_from=2))
    classified([fasta, fasta], 2, monkeypatch, pool)  # type: ignore[arg-type]
    assert (len(pool.files), pool.open) == (2, [True, True])


def test_no_file_is_open_after_an_interrupt(folder: Path, fasta: str, monkeypatch: Any) -> None:
    class Interrupted(_InProcess):
        def submit(self, unit: Any, *args: Any) -> Any:
            if self.submitted == 3:
                raise KeyboardInterrupt
            return super().submit(unit, *args)

    before = _open_descriptors()
    run = classified([fasta], 2, monkeypatch, Pools(Interrupted()))
    assert (run.interrupted_at, _open_descriptors()) == (fasta, before)


def test_no_file_is_open_when_a_unit_raises_in_the_parent(
    folder: Path, fasta: str, monkeypatch: Any
) -> None:
    class Failing(_InProcess):
        def submit(self, unit: Any, *args: Any) -> Any:
            raise MemoryError

    before = _open_descriptors()
    with pytest.raises(MemoryError):
        classified([fasta], 2, monkeypatch, Pools(Failing()))
    assert _open_descriptors() == before


def test_nothing_is_written_by_name_in_a_run(folder: Path, fasta: str, monkeypatch: Any) -> None:
    """At no pool's start is there anything in the temporary directory."""
    seen: list[list[Path]] = []

    class Looking(_Recording):
        def __call__(self, count: int, handed: Any, quiet: bool) -> Any:
            seen.append(list(folder.iterdir()))
            return super().__call__(count, handed, quiet)

    classified([fasta, fasta], 2, monkeypatch, Looking(_InProcess(fail_from=2)))  # type: ignore[arg-type]
    assert seen == [[], []]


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
    during = list(temp.iterdir())
    os.kill(_children(running.pid)[-1], signal.SIGKILL)
    running.communicate(timeout=120)
    assert (during, running.returncode, list(temp.iterdir())) == ([], 1, [])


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
