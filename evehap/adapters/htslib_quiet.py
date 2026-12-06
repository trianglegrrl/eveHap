"""htslib silenced while eveHap reads a file, its log level put back afterwards.

htslib logs to stderr whatever -q says, and its verbosity (``pysam.set_verbosity``) is
one per process. Each reader saved the level, set it to silent and restored what it
had saved, so two readers overlapping on threads left it silent for good: the second
saved the silence the first had set (review-aa: after 16 threads probing BAMs it stayed
0). The silence is counted instead, as the CRAM reference override is
(``alignments._LookupOverride``): the first reader in saves the user's level, the last
out restores it, in whatever order they end.
"""

import threading
from contextlib import contextmanager
from typing import Iterator

import pysam

#: htslib verbosity while a file is read (pysam.set_verbosity: 0 silent)
HTSLIB_SILENT = 0


class _Silence:
    """The count of readers silencing htslib, and the level the first one found. Its
    lock is held only to count, never while a file is read, so a reader inside another
    on one thread does not wait on itself."""

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._readers = 0
        self._saved = HTSLIB_SILENT

    def enter(self) -> None:
        with self._lock:
            if self._readers == 0:
                self._saved = pysam.set_verbosity(HTSLIB_SILENT)
            self._readers += 1

    def leave(self) -> None:
        with self._lock:
            self._readers -= 1
            if self._readers == 0:
                pysam.set_verbosity(self._saved)


_SILENCE = _Silence()


@contextmanager
def htslib_silenced() -> Iterator[None]:
    """htslib silent inside the block; the user's level back once no block is open."""
    _SILENCE.enter()
    try:
        yield
    finally:
        _SILENCE.leave()
