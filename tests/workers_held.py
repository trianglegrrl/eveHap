"""A run of the command that cannot end until the test lets it (TASKS.md R29, R30).

A test that signals a run has to know the run is still going when the signal arrives. A
run long enough "for seconds" is a race: on a loaded machine the run ended first, once.
Here the run is held instead: its stderr is a pipe, it says several times more than a
pipe holds, and the test stops reading once the first row is said. The parent then waits
in its write, with rows still to give, until the test reads the rest
(``Popen.communicate``) or ends it.
"""

from __future__ import annotations

import contextlib
import os
import signal
import subprocess
import sys
import threading
import time
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import IO, NamedTuple

#: The most a pipe holds before a write to it waits: 64 KiB on Linux and on macOS
PIPE_HOLDS = 65536
#: Rows of the held HSD file. Each says about 250 bytes on stderr, a warning and its call
HELD_ROWS = 2000
#: A polymorphism no reader takes: every row warns of it, by the file's whole path
UNREAD = "unread"
#: What says on stderr that a row has been given
ROW_SAID = "→"


def write_held_hsd(path: Path) -> str:
    """An HSD file of ``HELD_ROWS`` rows, each of haplogroup H's variants and one
    polymorphism that is skipped with a warning. Made up: no one's genotypes."""
    variants = ["73G", "263G", "750G", "1438G", "4769G", "8860G", "15326G"]
    skipped = [f"{UNREAD}{number}" for number in range(12)]
    rows = ["SampleID\tRange\tHaplogroup\tPolymorphisms"]
    rows += [
        "\t".join([f"held{number:05d}", "1-16569", "?", *variants, *skipped])
        for number in range(HELD_ROWS)
    ]
    path.write_text("\n".join(rows) + "\n")
    return str(path)


def children(pid: int) -> list[int]:
    """The processes whose parent is ``pid``: a run's workers and its pool's tracker."""
    listed = subprocess.run(["pgrep", "-P", str(pid)], capture_output=True, text=True).stdout
    return [int(child) for child in listed.split()]


def alive(pid: int) -> bool:
    """Whether ``pid`` is a process that has not ended; one ended and not yet reaped by
    its parent has."""
    state = subprocess.run(["ps", "-o", "stat=", "-p", str(pid)], capture_output=True, text=True)
    return bool(state.stdout.strip()) and not state.stdout.strip().startswith("Z")


def until(condition: Callable[[], bool], seconds: float) -> bool:
    """Whether ``condition`` came true within ``seconds``, looked at every 50 ms."""
    deadline = time.monotonic() + seconds
    while not condition():
        if time.monotonic() > deadline:
            return False
        time.sleep(0.05)
    return True


#: Runs its arguments as a command, in this same process, with the signals the tests
#: send at their defaults. pytest under ``nohup`` ignores SIGHUP, and a shell that
#: starts it in the background without job control ignores SIGINT; a run would inherit
#: either, and a test of what a signal does would be of a run that never got it
DEFAULTS = (
    "import os, signal, sys\n"
    "for sent in (signal.SIGHUP, signal.SIGINT, signal.SIGTERM):\n"
    "    signal.signal(sent, signal.SIG_DFL)\n"
    "os.execv(sys.argv[1], sys.argv[1:])\n"
)


def with_default_signals(command: Sequence[str]) -> list[str]:
    """``command``, a Python command, started so that it takes the signals a test sends."""
    return [sys.executable, "-c", DEFAULTS, *command]


#: Starts its arguments as a command that outlives it and says the command's process id:
#: under ``nohup``, in a session of its own, stdin closed. This process then ends, so the
#: command's parent is process 1 (or the machine's reaper of orphans)
DETACH = (
    "import subprocess, sys\n"
    "print(subprocess.Popen(['nohup', *sys.argv[1:]], stdin=subprocess.DEVNULL,"
    " stdout=subprocess.DEVNULL, start_new_session=True).pid, flush=True)\n"
)


class Held(NamedTuple):
    """A run on ``workers`` workers, held where its first row is said."""

    pid: int
    #: The run's workers and the tracker, as they were when it was held
    children: list[int]
    stderr: IO[str]
    temp: Path
    out: Path
    #: The run itself, or what started it detached and has ended
    started: subprocess.Popen
    #: The thread that reads the rest of stderr, once there is one (``read_on``)
    readers: list[threading.Thread]

    def left(self) -> Left:
        return Left(
            [pid for pid in self.children if alive(pid)],
            sorted(str(path.relative_to(self.temp)) for path in self.temp.rglob("*")),
        )

    def read_on(self) -> threading.Thread:
        """Let go of the hold: read the rest of stderr, in a thread, to its end. For a
        run whose parent has been sent its signal. Without it a child that has something
        to say waits on the full pipe for as long as the test does not read: Python's
        resource tracker, which warns of the semaphores a killed parent left as it
        removes them."""
        if not self.readers:
            self.readers.append(threading.Thread(target=self.stderr.read, daemon=True))
            self.readers[0].start()
        return self.readers[0]

    def end(self) -> None:
        """Stop whatever of the run is left, so that no test leaves a process."""
        for pid in [self.pid, *self.children]:
            if alive(pid):
                with contextlib.suppress(ProcessLookupError):
                    os.kill(pid, signal.SIGKILL)
        self.started.wait()
        if not self.stderr.closed:
            self.read_on().join(60)
            self.stderr.close()


class Left(NamedTuple):
    """What of a run is still there: its children alive, and the files in its temporary
    directory."""

    alive: list[int]
    files: list[str]


def hold(
    command: Sequence[str],
    work: Path,
    workers: int,
    detached: bool = False,
    own_group: bool = False,
) -> Held:
    """Start ``command`` (which must write to ``work / "o.tsv"``) with a temporary
    directory of its own and hold it: its first row said, its workers and its tracker
    started. With ``own_group`` the run leads a process group of its own (its process id
    is the group's), so that a test can signal it and its workers at once, as ``timeout``
    and a closed terminal do."""
    temp = work / "tmp"
    temp.mkdir()
    env = {**os.environ, "TMPDIR": str(temp)}
    if detached:
        launch = [sys.executable, "-c", DETACH, *command]
        started = subprocess.Popen(
            launch, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
        )
        assert started.stdout is not None
        pid = int(started.stdout.readline())
        started.stdout.close()
    else:
        started = subprocess.Popen(
            with_default_signals(command),
            env=env,
            stderr=subprocess.PIPE,
            text=True,
            start_new_session=own_group,
        )
        pid = started.pid
    assert started.stderr is not None
    for line in started.stderr:
        if ROW_SAID in line:
            break
    until(lambda: len(children(pid)) > workers, 120)
    return Held(pid, children(pid), started.stderr, temp, work / "o.tsv", started, [])
