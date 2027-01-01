"""``evehap classify --workers N``, the parent's side: the units a run is made of, and
their rows and stderr text in the order of a one-worker run (TASKS.md R27).

One pool serves the run. Each input file is either split or whole:

- a FASTA of two or more records to report is read by the parent, as one process reads
  it, and its records go out as text, UNIT_RECORDS or fewer to a unit and about UNIT_BASES
  bases at most. gzip, a record's line numbers, duplicate ids and ``--sample-id`` are the
  parent's as before; a worker places, aligns and classifies;
- a VCF of more than one batch of samples goes out a batch a unit (TASKS.md R3);
- any other file (a BAM or CRAM, an HSD, an array export, a file that cannot be read) is
  one unit, and so is a FASTA or a VCF in a run with the damage filter: a worker reads it
  whole with the code of a one-worker run.

The parent hands out at most UNITS_AHEAD_PER_WORKER units a worker ahead of the one whose
rows it is giving, across files, and gives every unit's stderr text and rows in the order
of the command line. A run that is one unit starts no pool.

A worker that stops (killed for memory, a crash in a C library) breaks its pool, and the
pool cannot say which unit it had. The file being given then ends with a failed row; the
units of later files that were not finished are handed to a new pool.

Imported only when ``--workers`` is above 1.
"""

from __future__ import annotations

import contextlib
import io
from collections import deque
from collections.abc import Callable, Iterator, Sequence
from concurrent.futures import Future
from concurrent.futures.process import BrokenProcessPool
from typing import Any, NamedTuple

from evehap import workers
from evehap.formats import detect_format
from evehap.inputs import (
    _failed,
    _file_rows,
    _warn_once,
    file_failure,
    get_adapter,
    not_a_file,
    say_notes,
    say_start,
)
from evehap.output.result import HaplogroupResult
from evehap.workers import FileAnswer, UnitAnswer, say_again

#: The most records of a FASTA in a unit. A unit has no cost of its own to spread (0.5 MB
#: and under 0.1 ms to hand over at 32 genomes), so it is small, and a file is cut into
#: UNITS_PER_WORKER units a worker or more so that no worker idles at its end
UNIT_RECORDS = 32
UNITS_PER_WORKER = 4

#: The bases at which a FASTA unit is closed, whatever its records: a file of long
#: records (padded, or not mtDNA) would else hold 32 of them a unit, twice over for each
#: worker, in the parent. A unit of genomes is 0.5 million
UNIT_BASES = 1_000_000


class RunOptions(NamedTuple):
    """What a run with workers is given, besides its files."""

    input_format: str
    adapter_args: tuple
    dmg_filter: Any
    quiet: bool
    workers: int
    #: The classifier for the workers (``workers.frozen_classifier``)
    frozen: bytes


class _Said(NamedTuple):
    """What the parent said of a file it splits, to be said when the file's turn comes."""

    file: int
    text: str


class _Work(NamedTuple):
    """A unit for a worker: a whole file, or some of a file's samples."""

    file: int
    whole: bool
    unit: Callable[..., Any]
    args: tuple


class _Raised(NamedTuple):
    """What reading a split file raised in the parent, to end the file in its turn."""

    file: int
    error: Exception


_Step = _Said | _Work | _Raised


class _Queued(NamedTuple):
    """A step handed out and not yet given; a unit's future is None if the pool refused it."""

    step: _Step
    future: Future | None = None


class _InHand(NamedTuple):
    """The file whose rows are being given: the notes said of it and its samples given."""

    file: int = -1
    noted: frozenset = frozenset()
    finished: int = 0


class _Given(NamedTuple):
    """What a step gave: its rows, whether it ends its file, whether the pool broke under
    it, and the file in hand after it."""

    rows: list[HaplogroupResult]
    ended: bool
    broke: bool
    hand: _InHand


def unit_records(records: int, count: int) -> int:
    """How many of a FASTA's ``records`` go in a unit for ``count`` workers."""
    return max(1, min(UNIT_RECORDS, -(-records // (UNITS_PER_WORKER * count))))


def run_rows(
    input_files: Sequence[str], options: RunOptions, classifier: Any
) -> Iterator[tuple[int, HaplogroupResult | None]]:
    """Each row of the run with the index of its input file, in the order of a one-worker
    run, and before a file's first row its index with None. The rows' ``input`` is not set.

    A run of one unit is read here, by ``classifier``, and starts no pool. Whether a
    single file is one unit is seen from its first step alone (a whole file is its only
    step), and the steps begun are the ones the run goes on with: a FASTA's records are
    not read to decide it, and the file is read no more often than by one process.
    """
    plan = _Plan(input_files, options)
    begun: Iterator[_Step] | None = None
    if len(input_files) == 1:
        rest = plan.steps_of(0)
        first = next(rest, None)
        if isinstance(first, _Work) and first.whole:
            rest.close()  # type: ignore[attr-defined]
            yield 0, None
            rows = _file_rows(
                input_files[0],
                options.input_format,
                options.adapter_args,
                classifier,
                options.dmg_filter,
                options.quiet,
            )
            for row in rows:
                yield 0, row
            return
        begun = _resumed(first, rest)
    pools = _Pools(options)
    steps = _Steps(len(input_files), plan.steps_of, begun)
    try:
        yield from _given(steps, pools, input_files, options)
    finally:
        pools.close()


def _resumed(first: _Step | None, rest: Iterator[_Step]) -> Iterator[_Step]:
    """Steps whose first was already taken, whole again; closing it closes ``rest``."""
    try:
        if first is not None:
            yield first
        yield from rest
    finally:
        rest.close()  # type: ignore[attr-defined]


class _Split(NamedTuple):
    """A file that is split: what the parent says of it before its first sample (the
    lines of ``inputs._file_rows``), and either a VCF's batches or the records of a
    FASTA or an HSD file: how many, the records themselves, read as they are asked for,
    the unit that classifies some of them and the size of one's text."""

    said: str
    batches: list | None = None
    chosen: int = 0
    records: Iterator[tuple] | None = None
    unit: Callable[..., Any] = workers.vcf_unit
    size: Callable[[tuple], int] = len

    @property
    def units(self) -> int:
        return len(self.batches) if self.batches is not None else self.chosen


def _fasta_bases(record: tuple) -> int:
    return len(record[1])


def _hsd_text(row: tuple) -> int:
    """The characters of an HSD row's range and polymorphisms."""
    return len(row[1]["range"]) + sum(len(poly) for poly in row[1]["polymorphisms"])


def _split_of(fmt: str, adapter: Any, path: str) -> _Split | None:
    """How a file of format ``fmt`` is split, before what the parent says of it is
    known; None for a format that is not split."""
    if fmt == "vcf":
        return _Split("", batches=adapter.batches(path))
    if fmt == "fasta":
        count, records = adapter.chosen_count(path), adapter.chosen_records(path)
        return _Split("", None, count, records, workers.fasta_unit, _fasta_bases)
    if fmt == "hsd":
        count, rows = adapter.chosen_rows(path)
        return _Split("", None, count, rows, workers.hsd_unit, _hsd_text)
    return None


#: The formats whose files are split into units; any other file is one unit
SPLIT_FORMATS = ("fasta", "hsd", "vcf")


class _Plan:
    """The steps each file of a run is read in."""

    def __init__(self, input_files: Sequence[str], options: RunOptions) -> None:
        self.files = input_files
        self.options = options

    def steps_of(self, file: int) -> Iterator[_Step]:
        """The steps of one file: what the parent said and a unit for each batch of a
        file that is split, else the whole file as one unit."""
        path, options = self.files[file], self.options
        split = None if options.dmg_filter is not None else self._split(path)
        if split is None:
            args = (path, options.input_format, options.adapter_args, options.dmg_filter)
            yield _Work(file, True, workers.file_unit, args)
            return
        yield _Said(file, split.said)
        if split.batches is not None:
            for batch in split.batches:
                yield _Work(file, False, workers.vcf_unit, (path, options.adapter_args, batch))
            return
        yield from self._record_steps(file, split)

    def _split(self, path: str) -> _Split | None:
        """How the file is split. None for a file that is one unit: not a FASTA, an HSD
        or a VCF, one with a single record, row or batch, or one that cannot be read,
        which the worker meets again and words as one process does."""
        options = self.options
        said = io.StringIO()
        try:
            with contextlib.redirect_stderr(said):
                if not_a_file(path) is not None:
                    return None
                fmt = options.input_format
                fmt = fmt if fmt != "auto" else detect_format(path)
                if fmt not in SPLIT_FORMATS:
                    return None
                say_start(path, options.quiet)
                adapter = get_adapter(fmt, *options.adapter_args)
                say_notes(adapter, path)
                split = _split_of(fmt, adapter, path)
        except Exception:  # noqa: BLE001 - the worker meets it again, and says it
            return None
        if split is None or split.units <= 1:
            return None
        return split._replace(said=said.getvalue())

    def _record_steps(self, file: int, split: _Split) -> Iterator[_Step]:
        """A FASTA's records or an HSD file's rows in units, read here as one process
        reads them; what the reading raises ends the file when its turn comes, after
        the rows before it. The file is closed when the steps are."""
        path, options = self.files[file], self.options
        size = unit_records(split.chosen, options.workers)
        source = iter(split.records or ())
        records: list[tuple] = []
        text = 0
        try:
            for record in source:
                records.append(record)
                text += split.size(record)
                if len(records) >= size or text >= UNIT_BASES:
                    yield _Work(file, False, split.unit, (path, options.adapter_args, records))
                    records, text = [], 0
        except Exception as error:  # noqa: BLE001 - the file's, said in its turn
            raised: _Raised | None = _Raised(file, error)
        else:
            raised = None
        finally:
            getattr(source, "close", lambda: None)()
        if records:  # those read before it raised are classified first, as by one process
            yield _Work(file, False, split.unit, (path, options.adapter_args, records))
        if raised is not None:
            yield raised


class _Steps:
    """The steps of every file in order, one at a time; a file can be dropped, and its
    remaining steps are then not made (its records not read). ``begun``, if given, is
    the first file's steps, already made by the caller, in place of ``steps_of(0)``."""

    def __init__(
        self,
        files: int,
        steps_of: Callable[[int], Iterator[_Step]],
        begun: Iterator[_Step] | None = None,
    ) -> None:
        self._files = iter(range(files))
        self._steps_of = steps_of
        self._file = -1
        self._now: Iterator[_Step] | None = None
        if begun is not None:
            self._file, self._now = next(self._files), begun

    def next(self) -> _Step | None:
        while True:
            if self._now is None:
                file = next(self._files, None)
                if file is None:
                    return None
                self._file, self._now = file, self._steps_of(file)
            step = next(self._now, None)
            if step is not None:
                return step
            self._now = None

    def drop(self, file: int) -> None:
        if self._file == file and self._now is not None:
            self._now.close()  # type: ignore[attr-defined]
            self._now = None


class _Pools:
    """The run's pool, started when the first unit is handed over, and the one that takes
    its place if it breaks."""

    def __init__(self, options: RunOptions) -> None:
        self._options = options
        self._open = contextlib.ExitStack()
        self._pool: Any = None

    def submit(self, step: _Work) -> Future | None:
        """The unit's future, or None if the pool is broken and refuses it."""
        options = self._options
        if self._pool is None:
            running = workers._running_pool(options.workers, options.frozen, options.quiet)
            self._pool = self._open.enter_context(running)
        try:
            future: Future = self._pool.submit(step.unit, *step.args)
        except BrokenProcessPool:
            return None
        return future

    def close(self) -> None:
        """Stop the pool's workers; the next unit starts a new pool."""
        self._open.close()
        self._pool = None


def _given(
    steps: _Steps, pools: _Pools, input_files: Sequence[str], options: RunOptions
) -> Iterator[tuple[int, HaplogroupResult | None]]:
    """The steps' rows in order (``run_rows``), units handed to the pool ahead."""
    ahead = workers.UNITS_AHEAD_PER_WORKER * options.workers
    waiting: deque[_Queued] = deque()
    hand = _InHand()
    while True:
        _hand_over(waiting, steps, pools, ahead)
        if not waiting:
            return
        queued = waiting.popleft()
        file = queued.step.file
        if file != hand.file:
            hand = _InHand(file)
            yield file, None
        given = _rows_of(queued, hand, input_files[file])
        hand = given.hand
        for row in given.rows:
            yield file, row
        if given.ended:
            steps.drop(file)
            waiting = deque(other for other in waiting if other.step.file != file)
        if given.broke:
            waiting = _handed_over_again(waiting, pools)


def _hand_over(waiting: deque[_Queued], steps: _Steps, pools: _Pools, ahead: int) -> None:
    """Hand units to the pool until ``ahead`` of them are waiting or no step is left."""
    units = sum(isinstance(queued.step, _Work) for queued in waiting)
    while units < ahead and (step := steps.next()) is not None:
        if isinstance(step, _Work):
            waiting.append(_Queued(step, pools.submit(step)))
            units += 1
        else:
            waiting.append(_Queued(step))


def _handed_over_again(waiting: deque[_Queued], pools: _Pools) -> deque[_Queued]:
    """After the pool broke: a new pool, and the waiting units the old one had not
    finished handed to it. The units it had finished keep their answers."""
    unfinished = [
        queued.step
        for queued in waiting
        if isinstance(queued.step, _Work) and _answer(queued.future) is None
    ]
    pools.close()
    again = {id(step): pools.submit(step) for step in unfinished}
    return deque(
        _Queued(queued.step, again[id(queued.step)]) if id(queued.step) in again else queued
        for queued in waiting
    )


def _answer(future: Future | None) -> Any:
    """A unit's answer; None if its pool broke before it had one (or refused the unit);
    the exception if the unit raised, which nothing it does should."""
    if future is None:
        return None
    try:
        return future.result()
    except BrokenProcessPool:
        return None
    except Exception as error:  # noqa: BLE001 - a bug in a unit: its file's failed row
        return error


def _rows_of(queued: _Queued, hand: _InHand, path: str) -> _Given:
    """Say what a step said and give its rows."""
    step = queued.step
    if isinstance(step, _Said):
        say_again(step.text)
        return _Given([], False, False, hand)
    if isinstance(step, _Raised):
        return _Given([file_failure(path, step.error)], True, False, hand)
    answer = _answer(queued.future)
    if answer is None:
        stopped = _failed("", _stopped(path, step.whole, hand.finished))
        return _Given([stopped], True, True, hand)
    if isinstance(answer, Exception):
        return _Given([file_failure(path, answer)], True, False, hand)
    if isinstance(answer, FileAnswer):
        say_again(answer.said)
        return _Given(list(answer.rows), False, False, hand)
    return _unit_rows(answer, hand, path)


def _unit_rows(answer: UnitAnswer, hand: _InHand, path: str) -> _Given:
    """The rows of some of a file's samples, with what each said; a batch that could not
    be read ends the file with a failed row, the rows before it kept, as with one worker."""
    rows = []
    noted = hand.noted
    for sample in answer.samples:
        noted = _warn_once(sample.notes, noted)
        say_again(sample.said)
        rows.append(sample.row)
    after = hand._replace(noted=noted, finished=hand.finished + len(answer.samples))
    if answer.file_error is None:
        return _Given(rows, False, False, after)
    say_again(answer.said)
    reason = answer.file_error
    failed = _failed("", reason if path in reason else f"{path}: {reason}")
    return _Given([*rows, failed], True, False, after)


def _stopped(path: str, whole: bool, finished: int) -> str:
    """Why a file ends when the pool broke as its unit was awaited. The pool cannot say
    which unit the worker that stopped had, this file's or another's."""
    if whole:
        return f"{path}: a worker process stopped; the file was not classified"
    return (
        f"{path}: a worker process stopped; the samples after the first {finished} were "
        "not classified"
    )
