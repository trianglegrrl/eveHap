"""``evehap classify --workers N``: the worker processes and what one does with a unit
(TASKS.md R3, R27). ``evehap.worker_run`` is the parent's side: which units a run is made
of, and their rows and stderr text given in the order of a one-worker run.

A unit is a batch of a VCF's samples (``VCFAdapter.batches``), a batch of a FASTA's
records or of an HSD file's rows (read by the parent and sent as text), or a whole input
file. Workers are spawned,
not forked, on every platform, and each is given the parent's classifier as it was before
its first sample, so no worker reads the tree file again. A worker prints nothing: what it
would have said on stderr comes back with its rows, and the parent says it in the order of
the samples.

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
import tempfile
import types
from collections.abc import Callable, Iterator, Sequence
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from typing import Any, NamedTuple

from evehap.adapters.samples import SelectedSample
from evehap.debug import debug_enabled, force_debug
from evehap.inputs import _classify_sample, _file_rows, file_error_reason, get_adapter
from evehap.messages import say
from evehap.output.result import HaplogroupResult
from evehap.worker_handover import Filed, handed_bytes, handed_over
from evehap.worker_parent import end_with_the_parent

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


def _start(handed: Filed | bytes, debug: bool, quiet: bool) -> None:
    """Set a worker up: Ctrl-C is the parent's to act on (the terminal sends it to every
    process), the worker ends if the parent is killed (``evehap.worker_parent``; watched
    from before the file is read, which a worker of a dead parent may no longer find),
    ``--debug`` is passed on, and the classifier is the parent's, read from the file it
    was handed over in (``evehap.worker_handover``)."""
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    end_with_the_parent(handed)
    force_debug(debug)
    frozen = handed_bytes(handed)
    _STATE["classifier"] = pickle.loads(frozen)  # noqa: S301 - the parent's own bytes
    _STATE["quiet"] = quiet


#: How workers are started, on every platform. ``fork`` would share the parent's tables
#: on Linux, but it is not safe on macOS, the two platforms would run different code, and
#: htslib and the aligners hold state a forked child should not inherit
START_METHOD = "spawn"


def _pool(workers: int, handed: Filed | bytes, quiet: bool) -> ProcessPoolExecutor:
    return ProcessPoolExecutor(
        max_workers=workers,
        mp_context=multiprocessing.get_context(START_METHOD),
        initializer=_start,
        initargs=(handed, debug_enabled(), quiet),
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
    with _workers_start_clean(), handed_over(frozen) as handed:
        pool = _pool(workers, handed, quiet)
        try:
            yield pool
        finally:
            pool.shutdown(wait=False, cancel_futures=True)
            for child in set(multiprocessing.active_children()) - before:
                child.terminate()


def vcf_unit(input_file: str, adapter_args: tuple, batch: Sequence[SelectedSample]) -> UnitAnswer:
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


def fasta_unit(
    input_file: str, adapter_args: tuple, records: Sequence[tuple[str, str, str | None]]
) -> UnitAnswer:
    """Read and classify some of a FASTA's records (``FASTAAdapter.chosen_records``, read
    by the parent), saying nothing."""
    adapter = _kept_adapter("fasta", adapter_args)
    return _records_unit(input_file, [partial(adapter.sample, *r) for r in records])


def hsd_unit(
    input_file: str, adapter_args: tuple, rows: Sequence[tuple[str, dict, str | None]]
) -> UnitAnswer:
    """Read and classify some of an HSD file's rows (``HSDAdapter.chosen_rows``, read by
    the parent), saying nothing. The file is not opened here."""
    adapter = _kept_adapter("hsd", adapter_args)
    return _records_unit(input_file, [partial(adapter.sample, input_file, *r) for r in rows])


def _kept_adapter(fmt: str, adapter_args: tuple) -> Any:
    """The worker's adapter for ``fmt``, kept for the run: a FASTA's reference is read
    once a worker, not once a unit."""
    kept = _STATE.get(fmt)
    if kept is None or kept[0] != adapter_args:
        kept = _STATE[fmt] = (adapter_args, get_adapter(fmt, *adapter_args))
    return kept[1]


def _records_unit(input_file: str, samples: Sequence[Callable[[], Any]]) -> UnitAnswer:
    """Classify each sample that ``samples`` reads, with what reading and classifying
    it said."""
    answers = []
    for read in samples:
        said = io.StringIO()
        with contextlib.redirect_stderr(said):
            sample = read()
            row = _classify_sample(input_file, sample, _STATE["classifier"], None, _STATE["quiet"])
        answers.append(SampleAnswer(tuple(sample.notes), said.getvalue(), row))
    return UnitAnswer(tuple(answers))


class FileAnswer(NamedTuple):
    """A whole file read by a worker: its rows and everything it said on stderr, what
    htslib wrote there itself included, in order."""

    rows: tuple[HaplogroupResult, ...]
    said: str


def file_unit(
    input_file: str, input_format: str, adapter_args: tuple, dmg_filter: Any
) -> FileAnswer:
    """Read and classify one input file as one process does (``inputs._file_rows``),
    saying nothing."""
    classifier, quiet = _STATE["classifier"], _STATE["quiet"]
    with _stderr_kept() as said:
        rows = tuple(
            _file_rows(input_file, input_format, adapter_args, classifier, dmg_filter, quiet)
        )
        text = said()
    return FileAnswer(rows, text)


@contextlib.contextmanager
def _stderr_kept() -> Iterator[Any]:
    """While this is open, what the process writes to stderr goes to a file, whether
    Python writes it or a C library does (htslib says a BAM is cut short on file
    descriptor 2 itself); what it yields gives the text so far. Where stderr is not a
    real file (a test that captures it), Python's stream alone is taken."""
    try:
        sys.stderr.flush()
        descriptor = sys.stderr.fileno()
    except (AttributeError, OSError, ValueError):
        text = io.StringIO()
        with contextlib.redirect_stderr(text):
            yield text.getvalue
        return
    with tempfile.TemporaryFile("w+b") as kept:
        saved = os.dup(descriptor)
        os.dup2(kept.fileno(), descriptor)
        try:
            yield lambda: _read_back(kept)
        finally:
            sys.stderr.flush()
            os.dup2(saved, descriptor)
            os.close(saved)


def _read_back(kept: Any) -> str:
    sys.stderr.flush()
    kept.seek(0)
    return str(kept.read().decode("utf-8", "surrogateescape"))


def say_again(said: str) -> None:
    """Say on the parent's stderr what a worker would have said."""
    for line in said.splitlines():
        say(line)
