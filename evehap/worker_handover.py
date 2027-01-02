"""How the parent's classifier reaches a worker process: in a temporary file with no
name, whose open descriptor the worker is given when it starts (TASKS.md R29, R30).

A pool hands a worker its start-up arguments down a pipe, and the parent waits until all of
them are written. The classifier is 1.4 MB and a pipe holds 64 KiB, so the write waited for
the new worker's interpreter to start and read: 0.10 to 0.25 s a worker, one worker after
another, before the parent went on. Handed a descriptor instead, a worker is started
without being waited for, and the workers start side by side.

The parent writes the bytes once to a file that has no name (``tempfile.TemporaryFile``:
made without one on Linux; on macOS made with a random name, mode 0600, and unlinked in
the same call). What goes down the pipe is the descriptor's number, the size and the
SHA-256 of the bytes. ``multiprocessing`` passes the descriptor itself on to a worker it
is starting (``multiprocessing.reduction.DupFd``, the way a ``Pipe`` connection is sent
to a new process), and the worker reads the bytes as its arguments are unpickled and
closes it. A forked worker is sent nothing: it has the parent's descriptors and reads
from the same one (``handed_bytes``, from ``workers._start``).

Nothing is left however the run ends: a file with no name is gone when the last process
that has it open is, so a parent and workers killed together (``timeout``, a closed
terminal, SIGKILL) leave no file, and no process has anything to remove. On macOS a kill
in the instant between the file's making and its unlinking (about 0.1 ms) would leave it,
empty.

The bytes are unpickled by the workers. With no name there is no path for another
process to put a file at; the digest is kept all the same: a worker loads nothing that
does not have it, so a descriptor number that came to mean another file, or a file cut
short, is refused and not loaded.

Where no file can be made or written whole (no temporary directory that can be written
to, a full disk), and where a descriptor cannot be passed this way (Windows; a later
Python that has dropped ``DupFd``, which its documentation does not list), the bytes go
down the pipe as before, with no digest, as before R29 (the pipe is the worker's own):
the run is the same, its start slower, and nothing is said, since what a run says must
not depend on the hand-over. The temporary directory is Python's
(``tempfile.gettempdir``): TMPDIR, then the system's, then the current directory.
"""

from __future__ import annotations

import contextlib
import hashlib
import os
import sys
import tempfile
from collections.abc import Iterator
from multiprocessing import context, reduction
from typing import Any, NamedTuple


class Opened(NamedTuple):
    """A classifier handed over in an open file: its descriptor in the parent, how many
    bytes, and their SHA-256."""

    descriptor: int
    size: int
    digest: str

    def __reduce__(self) -> tuple[Any, ...]:
        """Pickled only into the start-up data of a worker being spawned, which is then
        given the descriptor and unpickles the bytes themselves (``_received``).

        Raises:
            RuntimeError: If pickled at any other time, when there is no process to
                give the descriptor to
        """
        if context.get_spawning_popen() is None:
            raise RuntimeError(
                "the classifier's open file is handed over only as a worker process starts"
            )
        return _received, (reduction.DupFd(self.descriptor), self.size, self.digest)


def _received(passed: Any, size: int, digest: str) -> bytes:
    """In a spawned worker, as its start-up arguments are unpickled: the classifier's
    bytes, read from the descriptor it was given, and the descriptor closed."""
    descriptor = passed.detach()
    try:
        return handed_bytes(Opened(descriptor, size, digest))
    finally:
        os.close(descriptor)


def _write_whole(file: Any, frozen: bytes) -> None:
    """Write all of ``frozen`` to the unbuffered ``file``, however little each write
    takes."""
    left = memoryview(frozen)
    while left:
        left = left[file.write(left) :]


@contextlib.contextmanager
def handed_over(frozen: bytes) -> Iterator[Opened | bytes]:
    """What to start a pool's workers with: while this is open, the open file that holds
    ``frozen``; ``frozen`` itself where no file can be written or no descriptor passed
    (Windows, a Python without ``multiprocessing.reduction.DupFd``). The file
    has no name and is closed on the way out, by a return or an exception; if the
    process is ended by a signal the kernel closes it."""
    if sys.platform == "win32" or not hasattr(reduction, "DupFd"):
        yield frozen
        return
    with contextlib.ExitStack() as stack:
        handed: Opened | bytes
        try:
            file = stack.enter_context(tempfile.TemporaryFile(buffering=0))
            _write_whole(file, frozen)
        except OSError:
            stack.close()
            handed = frozen
        else:
            handed = Opened(file.fileno(), len(frozen), hashlib.sha256(frozen).hexdigest())
        yield handed


def _read_whole(descriptor: int, size: int) -> bytes:
    """The first ``size`` bytes of the open file, or as many as it has. Read by position:
    the workers of a pool share the one file and its one offset."""
    parts: list[bytes] = []
    at = 0
    while at < size:
        part = os.pread(descriptor, size - at, at)
        if not part:
            break
        parts.append(part)
        at += len(part)
    return b"".join(parts)


def handed_bytes(handed: Opened | bytes) -> bytes:
    """In a worker: the classifier's bytes, from the open file or as they were sent.

    Raises:
        RuntimeError: If the file does not hold the bytes the parent wrote
        OSError: If it cannot be read
    """
    if isinstance(handed, bytes):
        return handed
    frozen = _read_whole(handed.descriptor, handed.size)
    if hashlib.sha256(frozen).hexdigest() != handed.digest:
        raise RuntimeError(
            "the classifier handed to this worker is not the one this run wrote: not loaded"
        )
    return frozen
