"""A worker ends when its parent is gone, and takes the hand-over file with it (TASKS.md
R30).

A parent killed alone (SIGKILL, SIGTERM or SIGHUP to its process id) left its workers
waiting for ever and its hand-over file in the temporary directory. No handler in the
parent can help (SIGKILL is not caught; R29 turned the others down), so each worker
watches for the parent's death itself (``evehap.worker_parent``).

The runs here are real ones, held where the first row is said (``tests.workers_held``),
and every wait is for a condition, with ``BOUND`` the longest a worker may outlive its
parent.
"""

from __future__ import annotations

import hashlib
import multiprocessing
import os
import pickle
import signal
import subprocess
import sys
import tempfile
import threading
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import Any, NamedTuple

import pytest

from evehap import worker_handover, worker_parent, workers
from evehap.worker_handover import Filed, handed_over, remove_as_a_worker
from tests.test_workers import RUN
from tests.workers_held import HELD_ROWS, Held, Left, hold, until, write_held_hsd

#: Seconds within which a started worker ends and the file is gone, from the parent's
#: death (``docs/design/workers.md``, R30)
BOUND = 10.0
FROZEN = pickle.dumps({"a classifier": list(range(5000))})

pytestmark = pytest.mark.skipif(sys.platform == "win32", reason="signals and process ids")


@pytest.fixture
def folder(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """An empty directory that temporary files of this test are made in."""
    path = tmp_path / "tmp"
    path.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(path))
    return path


# --- is the parent gone ---------------------------------------------------------------------------


class _Watched:
    """``_parent_gone`` running in a thread on a pipe of the test's, with the parent the
    test says it has."""

    def __init__(self) -> None:
        self.read, write = os.pipe()
        self.write: int | None = write
        self.parent = 100
        self.answers: list[bool] = []
        self.thread = threading.Thread(target=self._run, daemon=True)
        self.thread.start()

    def _run(self) -> None:
        self.answers.append(worker_parent._parent_gone(100, self.read, lambda: self.parent))

    def close_the_parent_s_end(self) -> None:
        if self.write is not None:
            os.close(self.write)
        self.write = None

    def answered(self, seconds: float) -> bool:
        self.thread.join(seconds)
        return not self.thread.is_alive()


@pytest.fixture
def watched() -> Iterator[_Watched]:
    made = _Watched()
    yield made
    made.parent = 1
    made.close_the_parent_s_end()
    made.thread.join(30)
    os.close(made.read)


def test_an_open_pipe_is_a_parent_alive(watched: _Watched) -> None:
    assert not watched.answered(0.3)


def test_another_parent_with_the_pipe_open_is_not_death(watched: _Watched) -> None:
    """The pipe is the first proof: nothing is looked at until it closes."""
    watched.parent = 1
    assert not watched.answered(0.3)


def test_a_closed_pipe_with_the_parent_still_there_is_not_death(watched: _Watched) -> None:
    watched.close_the_parent_s_end()
    assert not watched.answered(0.3)


def test_a_closed_pipe_and_another_parent_is_death(watched: _Watched) -> None:
    watched.close_the_parent_s_end()
    watched.parent = 1
    assert (watched.answered(30), watched.answers) == (True, [True])


def test_the_parent_is_looked_for_again_after_the_pipe_closes(watched: _Watched) -> None:
    """A kernel closes a dying process's files before it gives its children away."""
    watched.close_the_parent_s_end()
    watched.answered(0.3)
    watched.parent = 1
    assert (watched.answered(30), watched.answers) == (True, [True])


def test_a_sentinel_that_cannot_be_waited_on_is_not_death() -> None:
    assert worker_parent._parent_gone(100, -1, lambda: 1) is False


# --- the watching thread --------------------------------------------------------------------------


class _Calls:
    def __init__(self, monkeypatch: pytest.MonkeyPatch, gone: bool) -> None:
        self.made: list[tuple[str, Any]] = []
        monkeypatch.setattr(worker_parent, "_parent_gone", lambda *_: gone)
        monkeypatch.setattr(
            worker_parent, "remove_as_a_worker", lambda handed: self.made.append(("remove", handed))
        )
        monkeypatch.setattr(
            worker_parent.os, "_exit", lambda code: self.made.append(("exit", code))
        )


def test_with_the_parent_gone_the_file_is_removed_and_the_worker_ends(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls = _Calls(monkeypatch, gone=True)
    worker_parent._watch(100, 5, b"handed")
    assert calls.made == [("remove", b"handed"), ("exit", 1)]


def test_a_watch_that_cannot_be_kept_does_nothing(monkeypatch: pytest.MonkeyPatch) -> None:
    calls = _Calls(monkeypatch, gone=False)
    worker_parent._watch(100, 5, b"handed")
    assert calls.made == []


def test_a_process_that_is_no_worker_is_not_watched() -> None:
    """An in-process pool, a caller that runs ``_start`` itself: no parent, no thread."""
    before = threading.active_count()
    started = worker_parent.end_with_the_parent(b"handed")
    assert (started, threading.active_count()) == (False, before)


def test_a_worker_watches_before_it_reads_the_file(
    folder: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A worker started after its parent died must end, not fail on a file that another
    worker removed."""
    order: list[str] = []
    frozen = pickle.dumps("a classifier")

    def read(handed: Any) -> bytes:
        order.append("read")
        return frozen

    monkeypatch.setattr(workers, "end_with_the_parent", lambda handed: order.append("watch"))
    monkeypatch.setattr(workers, "handed_bytes", read)
    monkeypatch.setattr(workers, "_STATE", {})
    monkeypatch.setattr(workers.signal, "signal", lambda *_: None)
    monkeypatch.setattr(workers, "force_debug", lambda debug: None)
    workers._start(b"handed", False, True)
    assert order == ["watch", "read"]


# --- what a worker removes ------------------------------------------------------------------------


def _all(folder: Path) -> list[str]:
    return sorted(str(path.relative_to(folder)) for path in folder.rglob("*"))


def test_a_worker_removes_the_file_and_its_directory(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        remove_as_a_worker(handed)
        assert _all(folder) == []


def test_a_worker_handed_bytes_has_nothing_to_remove(folder: Path) -> None:
    (folder / "kept").write_bytes(FROZEN)
    remove_as_a_worker(FROZEN)
    assert _all(folder) == ["kept"]


def test_a_file_with_another_digest_is_left(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Filed)
        remove_as_a_worker(Filed(handed.path, "0" * 64))
        assert len(_all(folder)) == 2


def test_a_directory_others_can_enter_is_left(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Filed)
        os.chmod(os.path.dirname(handed.path), 0o755)
        remove_as_a_worker(handed)
        assert len(_all(folder)) == 2


def test_a_directory_in_a_setgid_one_is_removed(folder: Path) -> None:
    """A directory made in a setgid one (group scratch on a cluster) takes the bit on
    Linux: 02700 is as private as 0700."""
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Filed)
        os.chmod(os.path.dirname(handed.path), 0o2700)
        remove_as_a_worker(handed)
        assert _all(folder) == []


def test_a_directory_of_another_user_is_left(folder: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    with handed_over(FROZEN) as handed:
        uid = os.getuid()
        monkeypatch.setattr(worker_handover.os, "getuid", lambda: uid + 1)
        remove_as_a_worker(handed)
        assert len(_all(folder)) == 2


def test_a_directory_reached_by_a_link_is_left(folder: Path, tmp_path: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Filed)
        link = tmp_path / (worker_handover.PREFIX + "link")
        link.symlink_to(os.path.dirname(handed.path))
        linked = Filed(str(link / os.path.basename(handed.path)), handed.digest)
        remove_as_a_worker(linked)
        assert len(_all(folder)) == 2


def test_a_directory_with_another_name_is_left(tmp_path: Path) -> None:
    other = tmp_path / "another"
    other.mkdir(mode=0o700)
    (other / "file").write_bytes(FROZEN)
    digest = hashlib.sha256(FROZEN).hexdigest()
    remove_as_a_worker(Filed(str(other / "file"), digest))
    assert (other / "file").exists()


def test_the_directory_is_removed_after_another_worker_took_the_file(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Filed)
        os.unlink(handed.path)
        remove_as_a_worker(handed)
        assert _all(folder) == []


def test_nothing_but_the_file_is_removed_from_the_directory(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        assert isinstance(handed, Filed)
        beside = Path(handed.path).parent / "beside"
        beside.write_bytes(b"not the run's")
        remove_as_a_worker(handed)
        assert _all(folder) == [beside.parent.name, f"{beside.parent.name}/beside"]


def test_a_directory_that_is_gone_does_not_fail_the_worker(folder: Path) -> None:
    with handed_over(FROZEN) as handed:
        pass
    remove_as_a_worker(handed)
    assert _all(folder) == []


# --- the command: the parent killed alone ---------------------------------------------------------


@pytest.fixture(scope="module")
def held_file(tmp_path_factory: pytest.TempPathFactory) -> str:
    return write_held_hsd(tmp_path_factory.mktemp("orphans") / "held.hsd")


def _command(source: str, out: Path, count: int) -> list[str]:
    return [sys.executable, "-c", RUN, "classify", "--workers", str(count), "-o", str(out), source]


class Killed(NamedTuple):
    """A held run whose parent alone was sent ``sent``: how the parent ended (None if it
    was not the test's child), how many children it had, and what was left ``BOUND``
    seconds later at the most."""

    sent: int
    detached: bool
    code: int | None
    children: int
    left: Left


def _killed(run: Held, sent: int) -> Killed:
    os.kill(run.pid, sent)
    run.read_on()
    detached = run.started.pid != run.pid
    code = None if detached else run.started.wait()
    until(lambda: run.left() == Left([], []), BOUND)
    return Killed(sent, detached, code, len(run.children), run.left())


WORKERS = 2
#: The signal and whether the run is detached: under ``nohup`` (which ignores SIGHUP), in
#: its own session, stdin closed, its parent process 1
KILLS = [
    pytest.param((signal.SIGKILL, False), id="SIGKILL"),
    pytest.param((signal.SIGTERM, False), id="SIGTERM"),
    pytest.param((signal.SIGHUP, False), id="SIGHUP"),
    pytest.param((signal.SIGKILL, True), id="SIGKILL-detached", marks=pytest.mark.slow),
    pytest.param((signal.SIGTERM, True), id="SIGTERM-detached", marks=pytest.mark.slow),
]


@pytest.fixture(scope="module", params=KILLS)
def killed(
    request: pytest.FixtureRequest, held_file: str, tmp_path_factory: pytest.TempPathFactory
) -> Iterator[Killed]:
    sent, detached = request.param
    work = tmp_path_factory.mktemp("killed")
    run = hold(_command(held_file, work / "o.tsv", WORKERS), work, WORKERS, detached)
    try:
        yield _killed(run, sent)
    finally:
        run.end()


def test_the_run_had_its_workers_and_its_tracker(killed: Killed) -> None:
    """What the two tests below are about: there was something to outlive the parent."""
    assert killed.children == WORKERS + 1


def test_no_worker_outlives_a_killed_parent(killed: Killed) -> None:
    assert killed.left.alive == []


def test_a_killed_parent_s_hand_over_is_removed(killed: Killed) -> None:
    assert killed.left.files == []


def test_the_parent_dies_by_the_signal_as_before(killed: Killed) -> None:
    """No handler: a caller sees the signal, not an exit code. (A detached run's end is
    not the test's to see.)"""
    assert killed.code == (None if killed.detached else -killed.sent)


@pytest.fixture
def interrupt_ignored() -> Iterator[None]:
    """SIGINT ignored in the test's own process, as it is when a shell without job
    control starts pytest in the background (``(setsid nohup pytest ... &)``, the way a
    long job is started on a remote machine); what it starts inherits that."""
    before = signal.signal(signal.SIGINT, signal.SIG_IGN)
    yield
    signal.signal(signal.SIGINT, before)


@pytest.mark.slow
def test_a_held_run_takes_ctrl_c_though_the_tests_ignore_it(
    interrupt_ignored: None, held_file: str, tmp_path: Path
) -> None:
    """Python leaves an ignored SIGINT ignored, so such a run would end well, exit 0."""
    run = hold(_command(held_file, tmp_path / "o.tsv", WORKERS), tmp_path, WORKERS)
    try:
        os.kill(run.pid, signal.SIGINT)
        run.started.communicate(timeout=300)
        assert run.started.returncode == 130
    finally:
        run.end()


@pytest.fixture
def hangup_ignored() -> Iterator[None]:
    """SIGHUP ignored in the test's own process, as it is when pytest runs under
    ``nohup``; what it starts inherits that."""
    before = signal.signal(signal.SIGHUP, signal.SIG_IGN)
    yield
    signal.signal(signal.SIGHUP, before)


@pytest.mark.slow
def test_a_held_run_takes_a_hangup_though_the_tests_ignore_it(
    hangup_ignored: None, held_file: str, tmp_path: Path
) -> None:
    """The kill tests mean a run that dies of its signal, wherever pytest is run."""
    run = hold(_command(held_file, tmp_path / "o.tsv", WORKERS), tmp_path, WORKERS)
    try:
        assert _killed(run, signal.SIGHUP).code == -signal.SIGHUP
    finally:
        run.end()


# --- the command: under fork ----------------------------------------------------------------------


@pytest.fixture(scope="module")
def killed_under_fork(held_file: str, tmp_path_factory: pytest.TempPathFactory) -> Iterator[Killed]:
    """Under ``fork`` a later worker holds the parent's end of an earlier one's pipe."""
    if "fork" not in multiprocessing.get_all_start_methods():
        pytest.skip("no fork here")
    work = tmp_path_factory.mktemp("fork")
    script = work / "run.py"
    script.write_text(
        "import sys\nfrom evehap import workers\nfrom evehap.cli import main\n"
        "workers.START_METHOD = 'fork'\n"
        "if __name__ == '__main__':\n    sys.exit(main())\n"
    )
    command = [sys.executable, str(script), *_command(held_file, work / "o.tsv", WORKERS)[3:]]
    run = hold(command, work, WORKERS - 1)
    try:
        yield _killed(run, signal.SIGKILL)
    finally:
        run.end()


@pytest.mark.slow
def test_no_forked_worker_outlives_a_killed_parent(killed_under_fork: Killed) -> None:
    assert (killed_under_fork.children >= WORKERS, killed_under_fork.left.alive) == (True, [])


@pytest.mark.slow
def test_a_killed_parent_s_hand_over_is_removed_under_fork(killed_under_fork: Killed) -> None:
    assert killed_under_fork.left.files == []


# --- the command: what must go on as before -------------------------------------------------------


def _rows(out: Path) -> int:
    return len(out.read_text().splitlines()) - 1 if out.exists() else -1


@pytest.mark.slow
def test_a_run_under_nohup_goes_on_after_a_hangup(held_file: str, tmp_path: Path) -> None:
    """No handler was set for it: R29 turned one down because it stopped this run."""
    run = hold(_command(held_file, tmp_path / "o.tsv", WORKERS), tmp_path, WORKERS, detached=True)
    try:
        os.kill(run.pid, signal.SIGHUP)
        run.read_on().join(300)
        until(lambda: run.left() == Left([], []), 120)
        assert _rows(run.out) == HELD_ROWS
    finally:
        run.end()


class Ended(NamedTuple):
    code: int
    left: Left
    tsv: bytes


def _ended(held_file: str, work: Path, then: Callable[[Held], None]) -> Ended:
    """A held run after ``then`` and the reading of the rest of its stderr."""
    run = hold(_command(held_file, work / "o.tsv", WORKERS), work, WORKERS)
    try:
        then(run)
        run.started.communicate(timeout=300)
        until(lambda: run.left() == Left([], []), BOUND)
        tsv = run.out.read_bytes() if run.out.exists() else b""
        return Ended(run.started.returncode, run.left(), tsv)
    finally:
        run.end()


@pytest.fixture(scope="module")
def finished(held_file: str, tmp_path_factory: pytest.TempPathFactory) -> Ended:
    return _ended(held_file, tmp_path_factory.mktemp("finished"), lambda run: None)


@pytest.fixture(scope="module")
def interrupted(held_file: str, tmp_path_factory: pytest.TempPathFactory) -> Ended:
    work = tmp_path_factory.mktemp("interrupted")
    return _ended(held_file, work, lambda run: os.kill(run.pid, signal.SIGINT))


@pytest.mark.slow
def test_a_run_that_ends_well_exits_0(finished: Ended) -> None:
    assert finished.code == 0


@pytest.mark.slow
def test_a_run_that_ends_well_leaves_no_process_and_no_file(finished: Ended) -> None:
    assert finished.left == Left([], [])


@pytest.mark.slow
def test_a_run_that_ends_well_writes_what_one_worker_writes(
    finished: Ended, held_file: str, tmp_path: Path
) -> None:
    one = tmp_path / "one.tsv"
    subprocess.run(_command(held_file, one, 1), capture_output=True, check=True)
    assert finished.tsv == one.read_bytes()


@pytest.mark.slow
def test_ctrl_c_still_exits_130(interrupted: Ended) -> None:
    assert interrupted.code == 130


@pytest.mark.slow
def test_ctrl_c_leaves_no_process_and_no_file(interrupted: Ended) -> None:
    assert interrupted.left == Left([], [])
