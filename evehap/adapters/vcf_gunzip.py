"""A VCF compressed with plain gzip, decompressed into a pipe as it is read (TASKS.md B26).

htslib reads a gzip file from start to end but pysam (0.24.1) refuses one when it opens
it, because it asks every file it is given by path for its offset and htslib gives an
offset only in an uncompressed file or in BGZF blocks. pysam reads a VCF from a file
descriptor without that question, as it reads one from standard input. So a gzip file is
decompressed by a process of its own, which writes the text to a pipe, and pysam is
given the pipe's reading end (``gunzipped``).

Why a process and a pipe, and not a decompressed copy or a thread:

- nothing is written to disk, so nothing is left behind by a run that ends, fails, is
  interrupted or is killed, and nothing private has to be kept private;
- memory is bounded whatever the file holds: the process decompresses a piece at a
  time and stops when the pipe is full, so a file that expands a thousandfold is
  decompressed only as far as it is read;
- every pass over a VCF opens it anew (the sample list, each batch of samples, each
  worker), and none of them seeks in an unindexed file, so a pipe is all a pass needs;
- a thread that decompresses would have to take the interpreter's lock to feed a reader
  that may be holding it while it waits for the pipe: whether pysam lets the lock go
  there is pysam's own affair in each of its versions. A process needs no lock.

The process is this interpreter run in isolated mode (``-I``, so that no file beside the
run or in the environment is imported in place of ``gzip``) on ``_DECOMPRESS``. It ends
when it has written the file, when the reader closes the pipe, or when it is killed on
the way out of ``gunzipped``. Gzip data that is cut short or damaged makes it say so and
exit ``FAULT``: the text pysam was given then ended early, so whatever was read from it
is dropped and the file's row says what is wrong with the data (``Gunzipped.fault``).

Only a process that exited 0 wrote the whole file. The text of one that ended any other
way (killed for memory or by a signal, an I/O error, an interpreter that did not start)
stops early too, and may be a VCF that reads well with fewer records: once the text has
ended, any status but 0 is the file's error and nothing read from it is used. A reader
that leaves before the text ends is another matter: the process is then stopped by
``Gunzipped.end``, its status says nothing, and what was read is the start of the file
and is never taken for the whole of it. The process is in a session of its own, so that
a signal sent to the run's process group (Ctrl-C) ends the run, which stops the process
on its way out, and never the process first, which the run would take for a fault.
"""

from __future__ import annotations

import gzip
import os
import select
import shlex
import signal
import subprocess
import sys
import zlib
from collections.abc import Iterator
from contextlib import contextmanager

from evehap.adapters.fasta_reading import _gzip_fault

#: The exit code of the decompressing process for gzip data that cannot be read
FAULT = 3
#: Its exit code when the file could not be read to its end (an I/O error)
UNREADABLE = 4
#: Its exit code when the reader closed the pipe before the text ended
READER_LEFT = 5
#: How much text is read and dropped after a reader gave up on it, to learn whether the
#: gzip data was at fault (bytes, decompressed); past it the process is stopped unasked
DRAIN_BYTES = 1 << 28
#: How much of it is read at a time
PIECE_BYTES = 1 << 20
#: The exceptions gzip data that cannot be read raises, by the name the process gives
_FAULTS: dict[str, type[Exception]] = {
    "EOFError": EOFError,
    "BadGzipFile": gzip.BadGzipFile,
    "error": zlib.error,
}

#: What the decompressing process runs: the file named by its argument to its standard
#: output, a piece at a time. It exits 0 only when it has written the whole file. A reader
#: that has gone is READER_LEFT (standard output is turned away before each exit so that
#: the interpreter's own flush finds no closed pipe); the run holds the pipe open until
#: it has asked, so that code is never seen at the text's end unless something is wrong
_DECOMPRESS = f"""
import gzip, os, shutil, sys, zlib
try:
    with gzip.open(sys.argv[1], "rb") as data:
        shutil.copyfileobj(data, sys.stdout.buffer)
    sys.stdout.buffer.flush()
except BrokenPipeError:
    os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
    sys.exit({READER_LEFT})
except (EOFError, zlib.error, gzip.BadGzipFile) as error:
    sys.stderr.write(type(error).__name__ + "\\n" + str(error))
    os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
    sys.exit({FAULT})
except OSError as error:
    sys.stderr.write(error.strerror or str(error))
    os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
    sys.exit({UNREADABLE})
"""


class Gunzipped:
    """A gzip file being decompressed into a pipe by a process of its own."""

    def __init__(self, file_path: str) -> None:
        self.file_path = file_path
        self._process = subprocess.Popen(
            [sys.executable, "-I", "-c", _DECOMPRESS, file_path],
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            start_new_session=True,
        )

    def fileno(self) -> int:
        """The pipe's reading end: the decompressed bytes, in order, once."""
        assert self._process.stdout is not None
        return self._process.stdout.fileno()

    def fault(self, failed: bool) -> str | None:
        """Why the text the reader was given is not the whole file, in plain words: the
        gzip data is cut short or damaged, the file could not be read, or the process
        ended in any way but exit 0. None if it wrote the whole file, or if the reader
        left before the text ended (the process is then stopped, and nothing says the
        file was read whole). Asked once the reader has closed its own end; the process
        has ended when it returns.

        Whether the text ended is read off the pipe, not timed: at its end the process
        has closed it and is on its way out, and its exit code is waited for. ``failed``
        says that the reader gave up on the text: what is left of it is then read and
        dropped, up to ``DRAIN_BYTES``, to learn whether it was the data's fault."""
        if not (self._drained() if failed else self._at_end()):
            self.end()
            return None
        assert self._process.stderr is not None
        said = self._process.stderr.read().decode(errors="replace")
        code = self._process.wait()
        self.end()
        return self._ending(code, said)

    def _ending(self, code: int, said: str) -> str | None:
        """``fault`` for a process whose text ended, from its exit code and what it
        wrote to standard error; None only for exit 0."""
        if code == 0:
            return None
        name, _, message = said.partition("\n")
        if code == FAULT and name in _FAULTS:
            return (
                f"{self.file_path}: the gzip data {_gzip_fault(_FAULTS[name](message))}; "
                f"check it with gzip -t {shlex.quote(self.file_path)}, then download or "
                "compress the VCF again"
            )
        if code == UNREADABLE:
            return (
                f"{self.file_path}: could not be read to its end ({said or 'no reason given'}); "
                "check the disk or the network drive it is on, and classify it again"
            )
        how = f"was ended by {_signal_name(-code)}" if code < 0 else f"ended with status {code}"
        return (
            f"{self.file_path}: could not be decompressed (the decompressing process {how}); "
            f"nothing read from it is used. Classify it again; if it fails again, check it "
            f"with gzip -t {shlex.quote(self.file_path)} and the memory free on this machine"
        )

    def _at_end(self) -> bool:
        """Whether the pipe holds nothing more and never will: the reader read it out."""
        readable, _, _ = select.select([self.fileno()], [], [], 0)
        return bool(readable) and os.read(self.fileno(), 1) == b""

    def _drained(self) -> bool:
        """Read what is left in the pipe and drop it; whether its end was reached within
        ``DRAIN_BYTES``."""
        dropped = 0
        while dropped <= DRAIN_BYTES:
            piece = os.read(self.fileno(), PIECE_BYTES)
            if not piece:
                return True
            dropped += len(piece)
        return False

    def end(self) -> None:
        """Stop the process if it is still running, and close the pipes."""
        if self._process.poll() is None:
            self._process.kill()
        self._process.wait()
        for pipe in (self._process.stdout, self._process.stderr):
            if pipe is not None:
                pipe.close()


def _signal_name(number: int) -> str:
    """A signal's name (SIGKILL), or its number for one this platform does not name."""
    try:
        return signal.Signals(number).name
    except ValueError:
        return f"signal {number}"


def can_gunzip() -> bool:
    """Whether there is an interpreter to decompress with (an embedded one has none)."""
    return bool(sys.executable)


@contextmanager
def gunzipped(file_path: str) -> Iterator[Gunzipped]:
    """``file_path``, a gzip file, being decompressed into a pipe. On the way out the
    process has ended, however the block was left."""
    stream = Gunzipped(file_path)
    try:
        yield stream
    finally:
        stream.end()
