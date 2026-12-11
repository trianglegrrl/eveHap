"""The hooks ``_no_dealloc_report`` swaps while a BAM header is opened: two
threads opening BAMs at once leave both hooks as they were, an error reported in another
thread meanwhile reaches the hooks it would have, and only an OSError of the opening
thread is dropped."""

from __future__ import annotations

import builtins
import sys
import threading
from collections.abc import Iterator
from pathlib import Path
from types import TracebackType
from typing import Any

import pysam
import pytest

from evehap.adapters import alignments
from evehap.adapters.alignments import _no_dealloc_report, _probe

GOOD_BAM = str(Path(__file__).parent / "fixtures" / "ERR1341839.chrM.bam")
#: How long an open takes, so the second thread starts inside the first's and ends
#: after it
SLOW_OPEN_SECONDS = 0.2


@pytest.fixture
def recorded() -> Iterator[list[str]]:
    """Hooks that record what reaches them, put back as they were afterwards."""
    seen: list[str] = []
    saved = sys.unraisablehook, sys.excepthook
    sys.unraisablehook = lambda unraisable: seen.append(f"unraisable {unraisable.exc_value}")
    sys.excepthook = lambda kind, value, tb: seen.append(f"except {value!r}")
    yield seen
    sys.unraisablehook, sys.excepthook = saved


def test_two_threads_opening_bams_at_once_leave_the_hooks_as_they_were(
    recorded: list[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    hooks = sys.unraisablehook, sys.excepthook
    real = pysam.AlignmentFile
    started = threading.Event()

    def slow(*args: Any, **kwargs: Any) -> Any:
        started.set()
        threading.Event().wait(SLOW_OPEN_SECONDS)
        return real(*args, **kwargs)

    monkeypatch.setattr(alignments.pysam, "AlignmentFile", slow)

    def open_one() -> None:
        with _probe(GOOD_BAM):
            pass

    first = threading.Thread(target=open_one)
    first.start()
    started.wait()
    second = threading.Thread(target=open_one)
    second.start()
    first.join()
    second.join()
    assert (sys.unraisablehook, sys.excepthook) == hooks


def test_an_error_of_another_thread_during_an_open_is_reported(recorded: list[str]) -> None:
    with _no_dealloc_report():
        other = threading.Thread(target=lambda: sys.excepthook(OSError, OSError("x"), None))
        other.start()
        other.join()
    assert recorded == ["except OSError('x')"]


def test_only_an_oserror_of_the_opening_thread_is_dropped(recorded: list[str]) -> None:
    with _no_dealloc_report():
        sys.excepthook(OSError, OSError("pysam closing"), None)
        sys.excepthook(RuntimeError, RuntimeError("a bug"), None)
    assert recorded == ["except RuntimeError('a bug')"]


class _Unraisable:
    """What sys.unraisablehook is given (``sys.UnraisableHookArgs``): here a pysam error
    closing the object being freed."""

    exc_type: type[BaseException]
    exc_value: BaseException | None
    exc_traceback: TracebackType | None
    err_msg: str | None
    object: builtins.object

    def __init__(self, obj: builtins.object) -> None:
        self.exc_type = OSError
        self.exc_value = OSError("Closing failed")
        self.exc_traceback = None
        self.err_msg = None
        self.object = obj


def test_a_pysam_free_error_of_another_thread_during_an_open_is_reported(
    recorded: list[str],
) -> None:
    """Only the opening thread's is dropped, not every
    thread's."""
    freed = alignments.PYSAM_DEALLOC
    with _no_dealloc_report():
        other = threading.Thread(target=lambda: sys.unraisablehook(_Unraisable(freed)))
        other.start()
        other.join()
        sys.unraisablehook(_Unraisable(freed))
    assert recorded == ["unraisable Closing failed"]
