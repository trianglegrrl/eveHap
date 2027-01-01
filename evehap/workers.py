"""``evehap classify --workers N``: a multi-sample VCF's batches read and classified in
worker processes, with the rows and the stderr text of a one-worker run (TASKS.md R3).

A unit is one batch of the VCF's samples (``VCFAdapter.batches``): a worker reads it and
classifies its samples. Workers are spawned, not forked, on every platform, and each is
given the parent's classifier as it was before its first sample, so no worker reads the
tree file again. A worker prints nothing: what it would have said on stderr comes back with
its rows, and the parent says it in the order of the samples.

Imported only when ``--workers`` is above 1.
"""

from __future__ import annotations

import contextlib
import io
import multiprocessing
import os
import pickle
import signal
import sys
import types
from collections import deque
from collections.abc import Iterator, Sequence
from concurrent.futures import Future, ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from typing import Any, NamedTuple

from evehap.adapters.samples import SelectedSample
from evehap.debug import debug_enabled, force_debug
from evehap.inputs import (
    _classify_sample,
    _failed,
    _warn_once,
    file_error_reason,
    get_adapter,
)
from evehap.messages import say
from evehap.output.result import HaplogroupResult

#: Units handed to the pool ahead of the one being written, for each worker: enough to keep
#: every worker busy, few enough that the parent holds little that is not yet written
UNITS_AHEAD_PER_WORKER = 2


class SampleAnswer(NamedTuple):
    """One sample of a unit: its file's notes, what classifying it said on stderr, its row."""

    notes: tuple[str, ...]
    said: str
    row: HaplogroupResult


class UnitAnswer(NamedTuple):
    """A unit's samples in order; ``file_error`` is why the file could not be read
    (``file_error_reason``) if reading the batch failed, with what that said on stderr."""

    samples: tuple[SampleAnswer, ...]
    file_error: str | None = None
    said: str = ""


#: A worker's classifier and whether the run is quiet, set once when it starts
_STATE: dict[str, Any] = {}


def frozen_classifier(classifier: Any) -> bytes:
    """``classifier`` for the workers. Taken before its first sample: the tables a sample
    builds are each worker's to build."""
    return pickle.dumps(classifier, protocol=pickle.HIGHEST_PROTOCOL)


def _start(frozen: bytes, debug: bool, quiet: bool) -> None:
    """Set a worker up: Ctrl-C is the parent's to act on (the terminal sends it to every
    process), ``--debug`` is passed on, and the classifier is the parent's."""
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    force_debug(debug)
    _STATE["classifier"] = pickle.loads(frozen)  # noqa: S301 - the parent's own bytes
    _STATE["quiet"] = quiet


def _pool(workers: int, frozen: bytes, quiet: bool) -> ProcessPoolExecutor:
    return ProcessPoolExecutor(
        max_workers=workers,
        mp_context=multiprocessing.get_context("spawn"),
        initializer=_start,
        initargs=(frozen, debug_enabled(), quiet),
    )


#: Set for the processes started here: Python then leaves the current directory off the
#: path a new interpreter starts with (Python 3.11 and later)
SAFE_PATH = "PYTHONSAFEPATH"


@contextlib.contextmanager
def _workers_start_clean() -> Iterator[None]:
    """While this is open, a process started here runs nothing but eveHap.

    ``spawn`` starts each worker with ``python -c``, which puts the directory the run was
    started in first on the import path until the parent's path is handed over: a
    ``multiprocessing.py`` lying among the data would be run. ``SAFE_PATH`` keeps that
    directory off it. ``spawn`` also imports the script that started the run in every
    worker, and a script that calls ``main()`` with no ``if __name__ == "__main__"`` guard
    would run the whole command again there; a stand-in main module with no file and no
    spec is imported from nowhere. A worker needs neither: its code is this module's.
    """
    main = sys.modules.get("__main__")
    safe = os.environ.get(SAFE_PATH)
    sys.modules["__main__"] = types.ModuleType("__main__")
    os.environ[SAFE_PATH] = "1"
    try:
        yield
    finally:
        if main is not None:
            sys.modules["__main__"] = main
        if safe is None:
            del os.environ[SAFE_PATH]
        else:
            os.environ[SAFE_PATH] = safe


@contextlib.contextmanager
def _running_pool(workers: int, frozen: bytes, quiet: bool) -> Iterator[Any]:
    """A pool of ``workers`` processes, started clean (``_workers_start_clean``, open from
    the pool's making, which starts its tracker process, to its end, since workers start as
    units are handed over). On the way out, Ctrl-C included, unstarted units are dropped
    and the workers stopped: one left to finish its unit would hold the run for seconds."""
    before = set(multiprocessing.active_children())
    with _workers_start_clean():
        pool = _pool(workers, frozen, quiet)
        try:
            yield pool
        finally:
            pool.shutdown(wait=False, cancel_futures=True)
            for child in set(multiprocessing.active_children()) - before:
                child.terminate()


def _vcf_unit(input_file: str, adapter_args: tuple, batch: Sequence[SelectedSample]) -> UnitAnswer:
    """Read one batch of ``input_file`` and classify its samples, saying nothing."""
    said = io.StringIO()
    with contextlib.redirect_stderr(said):
        try:
            read = get_adapter("vcf", *adapter_args).read_batch(input_file, batch)
        except Exception as e:  # the file: the parent ends it there, as one worker does
            return UnitAnswer((), file_error_reason(e), said.getvalue())
    samples = []
    for sample in read:
        said = io.StringIO()
        with contextlib.redirect_stderr(said):
            row = _classify_sample(input_file, sample, _STATE["classifier"], None, _STATE["quiet"])
        samples.append(SampleAnswer(tuple(sample.notes), said.getvalue(), row))
    return UnitAnswer(tuple(samples))


def _say_again(said: str) -> None:
    for line in said.splitlines():
        say(line)


def _answers(
    pool: Any, input_file: str, adapter_args: tuple, batches: Sequence, ahead: int
) -> Iterator[UnitAnswer | None]:
    """The batches' answers in file order, at most ``ahead`` of them handed to ``pool``
    before the one being given; None, and no more, once a worker has stopped. A pool whose
    worker has stopped refuses the next batch as it is handed over: no more are handed
    over then, and the batches already with it that were finished are still given."""
    waiting: deque[Future] = deque()
    todo = iter(batches)
    broken = False
    while True:
        while not broken and len(waiting) < ahead and (batch := next(todo, None)) is not None:
            try:
                waiting.append(pool.submit(_vcf_unit, input_file, adapter_args, batch))
            except BrokenProcessPool:
                broken = True
        if not waiting:
            if broken:
                yield None
            return
        try:
            yield waiting.popleft().result()
        except BrokenProcessPool:
            yield None
            return


def vcf_rows(
    input_file: str,
    adapter_args: tuple,
    batches: Sequence[Sequence[SelectedSample]],
    frozen: bytes,
    quiet: bool,
    workers: int,
) -> Iterator[HaplogroupResult]:
    """The rows of ``input_file``'s ``batches`` in file order, each batch read and
    classified by one of ``workers`` processes.

    A batch that cannot be read ends the file with a failed row, the rows before it kept,
    as with one worker. So does a worker that stops (killed, or a crash in a C library):
    the pool cannot say which unit it had, so the row names how many samples were finished.
    Ctrl-C stops the workers and is raised on, the rows already given kept by the caller.
    """
    ahead = UNITS_AHEAD_PER_WORKER * workers
    noted: frozenset = frozenset()
    finished = 0
    with _running_pool(min(workers, len(batches)), frozen, quiet) as pool:
        for answer in _answers(pool, input_file, adapter_args, batches, ahead):
            if answer is None:
                yield _failed(
                    "",
                    f"{input_file}: a worker process stopped; the samples after the first "
                    f"{finished} were not classified",
                )
                return
            for sample in answer.samples:
                noted = _warn_once(sample.notes, noted)
                _say_again(sample.said)
                finished += 1
                yield sample.row
            if answer.file_error is not None:
                _say_again(answer.said)
                reason = answer.file_error
                yield _failed("", reason if input_file in reason else f"{input_file}: {reason}")
                return
