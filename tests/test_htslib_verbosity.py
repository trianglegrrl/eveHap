"""htslib's verbosity is the process's: eveHap silences it while it opens a BAM header,
reads a BAM or reads a VCF, and puts back the user's level once the last of those ends,
however they overlap on threads (review-aa: after 16 threads probing BAMs it stayed 0,
each thread restoring the level another had set)."""

from __future__ import annotations

import threading
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import Any

import pysam
import pytest

from evehap.adapters import alignments
from evehap.adapters.alignments import _bam_read_errors, _probe
from evehap.adapters.htslib_quiet import HTSLIB_SILENT, htslib_silenced

GOOD_BAM = str(Path(__file__).parent / "fixtures" / "ERR1341839.chrM.bam")
#: How long a slowed open takes, so the second starts inside the first and ends after
SLOW_OPEN_SECONDS = 0.2
#: A verbosity a user might set, other than the silence eveHap uses
USER_LEVEL = 3


@pytest.fixture
def user_level() -> Iterator[None]:
    saved = pysam.set_verbosity(USER_LEVEL)
    yield
    pysam.set_verbosity(saved)


def _overlap(first: Callable[[], None], second: Callable[[], None], started: Any) -> None:
    """Run ``first``, then ``second`` once ``first`` has started; both end."""
    one = threading.Thread(target=first)
    one.start()
    started.wait()
    two = threading.Thread(target=second)
    two.start()
    one.join()
    two.join()


def _slow_opens(monkeypatch: pytest.MonkeyPatch) -> threading.Event:
    real = pysam.AlignmentFile
    started = threading.Event()

    def slow(*args: Any, **kwargs: Any) -> Any:
        started.set()
        threading.Event().wait(SLOW_OPEN_SECONDS)
        return real(*args, **kwargs)

    monkeypatch.setattr(alignments.pysam, "AlignmentFile", slow)
    return started


def _probe_once() -> None:
    with _probe(GOOD_BAM):
        pass


def test_two_overlapping_probes_put_back_the_user_s_level(
    user_level: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    started = _slow_opens(monkeypatch)
    _overlap(_probe_once, _probe_once, started)
    assert pysam.get_verbosity() == USER_LEVEL


def test_a_probe_inside_a_read_puts_back_the_user_s_level(
    user_level: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A read that starts first and ends first, a probe that ends after it."""
    started = threading.Event()
    probing = _slow_opens(monkeypatch)

    def read() -> None:
        with _bam_read_errors(GOOD_BAM):
            started.set()
            probing.wait()

    _overlap(read, _probe_once, started)
    assert pysam.get_verbosity() == USER_LEVEL


def test_htslib_is_silent_while_a_probe_runs(
    user_level: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen = []
    real = pysam.AlignmentFile

    def opened(*args: Any, **kwargs: Any) -> Any:
        seen.append(pysam.get_verbosity())
        return real(*args, **kwargs)

    monkeypatch.setattr(alignments.pysam, "AlignmentFile", opened)
    _probe_once()
    assert seen == [HTSLIB_SILENT]


def test_htslib_stays_silent_while_another_reader_is_still_inside(user_level: None) -> None:
    """Review CC: a leave that put the user's level back on every exit (not only the
    last) survived, as the tests checked only the level at the end."""
    with htslib_silenced():
        with htslib_silenced():
            pass
        assert pysam.get_verbosity() == HTSLIB_SILENT
    assert pysam.get_verbosity() == USER_LEVEL
