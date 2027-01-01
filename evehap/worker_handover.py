"""How the parent's classifier reaches a worker process: in a file the worker reads when
it starts (TASKS.md R29).

A pool hands a worker its start-up arguments down a pipe, and the parent waits until all of
them are written. The classifier is 1.4 MB and a pipe holds 64 KiB, so the write waited for
the new worker's interpreter to start and read: 0.10 to 0.25 s a worker, one worker after
another, before the parent went on. Handed a path instead, a worker is started without
being waited for, and the workers start side by side.

The file is unpickled by the workers, so it must be the parent's and no one else's:

- it is made with ``mkstemp`` (a name that cannot be guessed, opened exclusively, mode
  0600) inside a directory made with ``mkdtemp`` (mode 0700) for this pool alone;
- a worker is sent the SHA-256 of the bytes with the path and loads nothing that does
  not have it: not another file at the path, not one cut short, not an earlier pool's;
- the directory is removed when the pool ends: its units done, a worker killed, the
  pool broken, Ctrl-C, an exception in the parent.

A parent ended by a signal other than Ctrl-C (SIGTERM, SIGHUP, SIGKILL) removes nothing:
the directory and its file stay in the temporary directory, about 1.4 MB, mode 0600, the
tree's data and no sample's. No signal handler is set to prevent it: one would stop a run
under ``nohup``, and would change the process of a caller of the Python API.

The temporary directory is Python's (``tempfile.gettempdir``): TMPDIR, then the system's,
and the current directory when none of those can be written to, so the file can be made
there. Where it cannot be made or written at all (nowhere to write, a full disk) the bytes
go down the pipe as before: the run is the same, its start slower, and nothing is said,
since what a run says must not depend on the hand-over.
"""

from __future__ import annotations

import contextlib
import hashlib
import os
import shutil
import tempfile
from collections.abc import Iterator
from typing import NamedTuple

#: The start of the directory's name in the temporary directory; the rest is mkdtemp's
PREFIX = "evehap-workers-"


class Filed(NamedTuple):
    """A classifier handed over in a file: where it is and the SHA-256 of its bytes."""

    path: str
    digest: str


def _write(descriptor: int, frozen: bytes) -> None:
    """Write ``frozen`` whole to the open file and close it."""
    with os.fdopen(descriptor, "wb") as file:
        file.write(frozen)


def _filed(folder: str, frozen: bytes) -> Filed | bytes:
    """``frozen`` in a new file of ``folder``; ``frozen`` itself if the file cannot be
    made or written whole, and then no part of it is left."""
    try:
        descriptor, path = tempfile.mkstemp(dir=folder)
    except OSError:
        return frozen
    try:
        _write(descriptor, frozen)
    except OSError:
        with contextlib.suppress(OSError):
            os.unlink(path)
        return frozen
    return Filed(path, hashlib.sha256(frozen).hexdigest())


@contextlib.contextmanager
def handed_over(frozen: bytes) -> Iterator[Filed | bytes]:
    """What to start a pool's workers with: while this is open, the file that holds
    ``frozen``; ``frozen`` itself where no file can be written. The file and its
    directory are removed on the way out, by a return or an exception; not if the
    process is ended by a signal."""
    try:
        folder = tempfile.mkdtemp(prefix=PREFIX)
    except OSError:
        yield frozen
        return
    try:
        yield _filed(folder, frozen)
    finally:
        shutil.rmtree(folder, ignore_errors=True)


def handed_bytes(handed: Filed | bytes) -> bytes:
    """In a worker: the classifier's bytes, from the file or as they were sent.

    Raises:
        RuntimeError: If the file does not hold the bytes the parent wrote
        OSError: If it cannot be read
    """
    if isinstance(handed, bytes):
        return handed
    with open(handed.path, "rb") as file:
        frozen = file.read()
    if hashlib.sha256(frozen).hexdigest() != handed.digest:
        raise RuntimeError(
            f"{handed.path} is not the one this run wrote for its workers: not loaded"
        )
    return frozen
