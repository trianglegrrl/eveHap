"""The two VCF readers compared on what a pass over the records gives (TASKS.md R17).

A call can stay the same while the profile under it changes, so the readers
(``evehap.adapters.vcf_switch``) are held to each other on everything a pass leaves for a
sample (``describe_state``): every attribute of its ``AlleleProfile``, values and their
types, with the order of every dictionary and list (``fasta_engines.describe``), and what
the reader kept beside the profile: the count of called records, the depth that is not a
depth, the positions observed, the calls by position and the ALTs disputed. A sample that
fails must fail in both with the same words, and a pass that is refused must be refused by
both with the same exception type and message. ``comparing`` holds a run to that: while it
is open, every pass a ``VCFAdapter`` of this process makes is made by both readers, the
other one on the file opened again, and the tally counts what was compared and names what
differed. It changes no result.

The tally also counts the passes that reached each line of the fast reader's code
(``Tally.paths``; Python 3.12 or later), so that a proof set can be shown to reach all of
it: ``unreached``.

Used by ``tests/test_vcf_engines.py`` and ``scripts/compare_vcf_engines.py``. Nothing on
the calling path imports it.
"""

from __future__ import annotations

import contextlib
import copy
import os
from collections import Counter
from collections.abc import Callable, Iterator, Sequence
from typing import Any, NamedTuple

from evehap.adapters import engine_lines, vcf_cells
from evehap.adapters.fasta_engines import _described, describe
from evehap.adapters.vcf import VCFAdapter, _SampleState
from evehap.adapters.vcf_records import _open_vcf
from evehap.adapters.vcf_switch import FAST, REFERENCE

#: What a sample's description holds beside its profile's attributes
ERROR = "error"
ODD_DEPTH = "odd_depth"
KEPT = ("called", "called_in_bed", "observed", "variant_positions", "disputed")
#: The kind of a pass one reader refuses and the other makes, or both refuse differently
REFUSAL = "refusal"

#: The fast reader's code, each line of which a proof set has to reach
_FAST_CODE: tuple[Callable[..., Any], ...] = (
    VCFAdapter._read_records,
    VCFAdapter._reference_cells,
    vcf_cells.plain_cells,
    vcf_cells.ReferenceCells.__init__,
    vcf_cells.ReferenceCells.to_visit,
    vcf_cells.ReferenceCells.settle,
)


class Reading(NamedTuple):
    """What one reader gives for a pass: each sample's description, or a refusal."""

    #: The reader: ``FAST`` or ``REFERENCE``
    engine: str
    #: ``describe_state`` of each sample; None if the pass was refused
    samples: list[dict[str, Any]] | None
    #: The exception's type and message; None if the pass was made
    refusal: tuple[str, str] | None
    #: The samples' states or the exception itself, to hand back to the caller
    outcome: list[_SampleState] | Exception


class Tally:
    """What a comparison covered and what it found."""

    def __init__(self) -> None:
        #: Passes made by both readers
        self.passes = 0
        #: Passes both refused, with the same exception type and message
        self.refusals_equal = 0
        #: Samples read by both readers
        self.samples = 0
        #: Samples both read, to equal profiles and equal notes beside them
        self.profiles_equal = 0
        #: Samples that failed in both readers with the same words
        self.errors_equal = 0
        #: Each sample or pass that differs, as ``sample: attribute, attribute`` or
        #: ``pass of N samples: refusal: reference (...) fast (...)``
        self.differing: list[str] = []
        #: The differences by kind: an attribute's name, ``ERROR`` or ``REFUSAL``
        self.kinds: Counter[str] = Counter()
        #: The readers compared
        self.engines: set[str] = set()
        #: The readers of the adapters the run itself read with (``comparing``)
        self.calling: set[str] = set()
        #: For each line of the fast reader's code (``module:function:line``), the
        #: passes that reached it; None where lines cannot be counted (Python 3.11)
        self.paths: Counter[str] | None = Counter() if engine_lines.can_count() else None


def describe_state(state: _SampleState) -> dict[str, Any]:
    """Everything a pass leaves for a sample, by name, in a form that is equal only for
    equal values in one order: its error and the depth that is not a depth; and for a
    sample that did not fail, what the reader kept (``KEPT``) and every attribute of its
    profile (``fasta_engines.describe``). The ALTs refused are not compared as a set: the
    fast reader keeps only those the sample also calls, which are the ones disputed."""
    found: dict[str, Any] = {ERROR: state.error, ODD_DEPTH: state.odd_depth}
    if state.error is not None:
        return found
    positions, insertions = state.alts.disputed()
    found["called"] = state.called
    found["called_in_bed"] = state.called_in_bed
    found["observed"] = bytes(state.observed)
    found["variant_positions"] = _described(state.variant_positions)
    found["disputed"] = (tuple(sorted(positions)), tuple(sorted(insertions)))
    profile = describe(state.profile)
    clash = sorted(set(found) & set(profile))
    if clash:
        raise TypeError(f"a profile attribute has the name of a state's: {', '.join(clash)}")
    return {**found, **profile}


def differing_names(ours: dict[str, Any], theirs: dict[str, Any]) -> list[str]:
    """The names two descriptions differ in, by value or by a value's type (``1`` is not
    ``1.0``: the two are written differently), or that only one has."""
    return [
        name
        for name in dict.fromkeys([*ours, *theirs])
        if name not in ours
        or name not in theirs
        or ours[name] != theirs[name]
        or repr(ours[name]) != repr(theirs[name])
    ]


#: ``VCFAdapter._read_profiles`` itself, whatever ``comparing`` has put in its place
_unwrapped_profiles = VCFAdapter._read_profiles


def read(
    adapter: VCFAdapter, engine: str, vcf: Any, targets: Sequence[tuple[int, str]], tally: Tally
) -> Reading:
    """What a pass over ``vcf`` for ``targets`` gives with the reader ``engine`` and
    ``adapter``'s other settings; the lines the fast reader reaches go to ``tally``."""
    twin = copy.copy(adapter)
    twin.engine = engine
    with _counting_lines(tally, engine == FAST):
        try:
            states = _unwrapped_profiles(twin, vcf, targets)
        except Exception as error:  # noqa: BLE001 - a refusal of any type is compared
            return Reading(engine, None, (type(error).__qualname__, str(error)), error)
    return Reading(engine, [describe_state(state) for state in states], None, states)


def compare_pass(
    adapter: VCFAdapter, vcf: Any, targets: Sequence[tuple[int, str]], tally: Tally
) -> Reading:
    """Add to ``tally`` the comparison of the two readers on one pass over ``vcf`` (open,
    at its first record) for ``targets``; the reading of ``adapter``'s own reader, which
    is the one made from ``vcf``. The other reader reads the file opened again."""
    other = REFERENCE if adapter.engine == FAST else FAST
    own = read(adapter, adapter.engine, vcf, targets, tally)
    with _open_vcf(os.fsdecode(vcf.filename)) as again:
        theirs = read(adapter, other, again, targets, tally)
    by_reference, by_fast = (own, theirs) if own.engine == REFERENCE else (theirs, own)
    tally.passes += 1
    tally.engines.update((own.engine, theirs.engine))
    if by_reference.samples is None or by_fast.samples is None:
        if by_reference.refusal == by_fast.refusal:
            tally.refusals_equal += 1
        else:
            tally.kinds[REFUSAL] += 1
            ours, theirs_shown = _shown(by_reference), _shown(by_fast)
            tally.differing.append(
                f"pass of {len(targets)} samples: {REFUSAL}: reference {ours} fast {theirs_shown}"
            )
        return own
    pairs = zip(targets, by_reference.samples, by_fast.samples, strict=True)
    for (_, sample_id), ours_, theirs_ in pairs:
        _compare_sample(sample_id, ours_, theirs_, tally)
    return own


def _compare_sample(
    sample_id: str, by_reference: dict[str, Any], by_fast: dict[str, Any], tally: Tally
) -> None:
    """Add one sample's comparison to ``tally``."""
    tally.samples += 1
    names = differing_names(by_reference, by_fast)
    if names:
        tally.kinds.update(names)
        tally.differing.append(f"{sample_id}: {', '.join(names)}")
    elif by_fast[ERROR] is None:
        tally.profiles_equal += 1
    else:
        tally.errors_equal += 1


def _shown(reading: Reading) -> str:
    return "(a pass)" if reading.refusal is None else str(reading.refusal)


@contextlib.contextmanager
def comparing() -> Iterator[Tally]:
    """While open, every pass a ``VCFAdapter`` of this process makes over a VCF's records
    is made by both readers and compared, and the tally given counts it; the states or
    the refusal of the adapter's own reader are what the caller gets. Not for use from
    several threads, and it does not reach the processes of ``--workers``."""
    tally = Tally()

    def compared(
        self: VCFAdapter, vcf: Any, targets: Sequence[tuple[int, str]]
    ) -> list[_SampleState]:
        tally.calling.add(self.engine)
        reading = compare_pass(self, vcf, targets, tally)
        if isinstance(reading.outcome, Exception):
            raise reading.outcome
        return reading.outcome

    # the reader that is there now, not ``_unwrapped_profiles``: a test patches that name
    before = VCFAdapter._read_profiles
    VCFAdapter._read_profiles = compared  # type: ignore[method-assign]
    try:
        yield tally
    finally:
        VCFAdapter._read_profiles = before  # type: ignore[method-assign]


# --- which lines of the fast reader a pass reached --------------------------------------------


def fast_lines() -> dict[str, str]:
    """Every line of the fast reader's code that can be reached, as ``Tally.paths`` names
    it, with its source text."""
    return engine_lines.lines_of(engine_lines.codes_of(_FAST_CODE))


def unreached(tally: Tally) -> list[str]:
    """The lines of the fast reader's code that no pass of ``tally`` reached.

    Raises:
        RuntimeError: If the tally could not count lines (Python 3.11)
    """
    if tally.paths is None:
        raise RuntimeError("lines reached are counted on Python 3.12 or later")
    return [f"{name}  {text}" for name, text in fast_lines().items() if not tally.paths[name]]


@contextlib.contextmanager
def _counting_lines(tally: Tally, wanted: bool) -> Iterator[None]:
    """While open, count once in ``tally.paths`` each line of the fast reader reached,
    if ``wanted`` and lines can be counted."""
    if tally.paths is None or not wanted:
        yield
        return
    with engine_lines.counting(engine_lines.codes_of(_FAST_CODE), "evehap vcf_engines") as reached:
        yield
    tally.paths.update(reached)
