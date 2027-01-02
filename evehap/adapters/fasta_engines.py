"""The two FASTA readers compared on what a record gives (TASKS.md R13).

A call can stay the same while the profile under it changes, so the readers
(``evehap.adapters.fasta_switch``) are held to each other on the whole ``AlleleProfile``:
for every record, either both refuse it with the same exception type and message, or both
read it and every attribute of the two profiles is equal, values and their types, with the
order of every dictionary and list (``describe``). No attribute is left out: an attribute
``describe`` does not know stops the comparison. ``comparing`` holds a run to that: while
it is open, every record a ``FASTAAdapter`` of this process reads is read by both readers
and the tally counts what was compared and names what differed. It changes no result.

The tally also counts, for each line of the fast reader's code, the records that reached
it (``Tally.paths``; Python 3.12 or later), so that a proof set can be shown to reach all
of it: ``unreached``.

Used by ``tests/test_fasta_engines.py`` and ``scripts/compare_fasta_engines.py``. Nothing
on the calling path imports it.
"""

from __future__ import annotations

import contextlib
import copy
import inspect
import sys
from collections import Counter
from collections.abc import Callable, Iterator
from types import CodeType
from typing import Any, NamedTuple

from evehap.adapters import fasta_alignment, fasta_columns, fasta_placement, fasta_profile
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_switch import FAST, REFERENCE
from evehap.core.profile import AlleleObservation, AlleleProfile

#: Every attribute an ``AlleleProfile`` has; ``describe`` refuses a profile with another
ATTRIBUTES = (
    "sample_id",
    "source_format",
    "assumes_full_coverage",
    "observations",
    "covered_positions",
    "unobserved_positions",
    "heteroplasmic_sites",
    "mixed_site_warning",
    "insertions",
    "observes_insertions",
    "unknown_insertions",
    "unknown_insertion_anchors",
    "deletion_placements",
    "coverage_is_measured",
    "input_warnings",
    "metadata",
)
#: What is asked of an adapter for a record: its profile
Call = Callable[[FASTAAdapter], AlleleProfile]
#: The kind of a record one reader refuses and the other reads, or both refuse differently
REFUSAL = "refusal"


def _is_own(function: Callable[..., Any]) -> bool:
    return function.__module__ == fasta_profile.__name__


#: The fast reader's code, each line of which a proof set has to reach: all of
#: ``fasta_profile``, the strand and the agreeing anchors, the chain's anchors (found, or
#: taken from the placement's) and the test for a rising chain, the cuts, and the placing
#: of insertions, which both readers use
_FAST_CODE: tuple[Callable[..., Any], ...] = (
    *(f for _, f in inspect.getmembers(fasta_profile, inspect.isfunction) if _is_own(f)),
    fasta_alignment._lone_anchors,
    fasta_alignment._placed_anchors,
    fasta_alignment._without_copies,
    fasta_alignment._chain,
    fasta_alignment._cuts_by_ends,
    fasta_placement._found_anchors,
    fasta_placement.placed,
    fasta_placement._strand,
    fasta_placement._agreeing_by_start,
    fasta_columns._add_insertions,
)


class Reading(NamedTuple):
    """What one reader gives for a record: a profile's description or a refusal."""

    #: The reader: ``FAST`` or ``REFERENCE``
    engine: str
    #: ``describe`` of the profile; None if the record was refused
    profile: dict[str, Any] | None
    #: The exception's type and message; None if the record was read
    refusal: tuple[str, str] | None
    #: The profile or the exception itself, to hand back to the caller
    outcome: AlleleProfile | Exception


class Tally:
    """What a comparison covered and what it found."""

    def __init__(self) -> None:
        #: Records read by both readers
        self.records = 0
        #: Records both read, to equal profiles
        self.profiles_equal = 0
        #: Records both refused, with the same exception type and message
        self.refusals_equal = 0
        #: Each record that differs, as ``sample: attribute, attribute`` or
        #: ``sample: refusal: reference (...) fast (...)``
        self.differing: list[str] = []
        #: The differences by kind: a profile attribute's name, or ``REFUSAL``
        self.kinds: Counter[str] = Counter()
        #: The readers compared
        self.engines: set[str] = set()
        #: The readers of the adapters the run itself read with (``comparing``)
        self.calling: set[str] = set()
        #: For each line of the fast reader's code (``module:function:line``), the
        #: records that reached it; None where lines cannot be counted (Python 3.11)
        self.paths: Counter[str] | None = Counter() if _can_count_lines() else None


def _described(value: Any) -> Any:
    """``value`` as nested tuples that are equal only for equal values in one order."""
    if isinstance(value, AlleleObservation):
        return (
            value.position,
            value.ref_allele,
            tuple(value.alleles.items()),
            value.depth,
            value.quality,
            value.source,
            value.read_end_distance,
            value.other_states,
            value.major_allele,
        )
    if value is None or isinstance(value, (str, int, float)):
        return value
    if isinstance(value, dict):
        return tuple((key, _described(item)) for key, item in value.items())
    if isinstance(value, (set, frozenset)):
        return ("set", tuple(sorted(value)))
    if isinstance(value, (list, tuple)):
        return (type(value).__name__, tuple(_described(item) for item in value))
    raise TypeError(f"describe does not know a {type(value).__name__}")


def describe(profile: AlleleProfile) -> dict[str, Any]:
    """Every attribute of ``profile`` by name, in a form that is equal only for equal
    values in one order (an observation: each field and its major allele).

    Raises:
        TypeError: If the profile has an attribute not in ``ATTRIBUTES``, or lacks one
    """
    if set(vars(profile)) != set(ATTRIBUTES):
        other = sorted(set(vars(profile)) ^ set(ATTRIBUTES))
        raise TypeError(f"describe does not know the profile attribute(s) {', '.join(other)}")
    return {name: _described(getattr(profile, name)) for name in ATTRIBUTES}


def differing_attributes(ours: dict[str, Any], theirs: dict[str, Any]) -> list[str]:
    """The attributes two descriptions differ in, by value or by a value's type (``1``
    is not ``1.0``: the two are written differently)."""
    return [
        name
        for name in ATTRIBUTES
        if ours[name] != theirs[name] or repr(ours[name]) != repr(theirs[name])
    ]


def read(adapter: FASTAAdapter, engine: str, call: Call) -> Reading:
    """What ``call`` gives with the reader ``engine`` and ``adapter``'s other settings."""
    twin = copy.copy(adapter)
    twin.engine = engine
    try:
        profile = call(twin)
    except Exception as error:  # noqa: BLE001 - a refusal of any type is compared
        return Reading(engine, None, (type(error).__qualname__, str(error)), error)
    return Reading(engine, describe(profile), None, profile)


#: ``FASTAAdapter._profile`` itself, whatever ``comparing`` has put in its place
_unwrapped_profile = FASTAAdapter._profile


def compare(adapter: FASTAAdapter, sample_id: str, sequence: str, tally: Tally) -> Reading:
    """Add the comparison of the two readers on a record to ``tally``; the reading of
    ``adapter``'s own reader."""
    return compare_call(
        adapter, sample_id, lambda twin: _unwrapped_profile(twin, sample_id, sequence), tally
    )


def compare_call(adapter: FASTAAdapter, sample_id: str, call: Call, tally: Tally) -> Reading:
    """Add to ``tally`` the comparison of what ``call`` gives with each reader (an
    adapter as ``adapter`` but for its reader); the reading of ``adapter``'s own."""
    by_reference = read(adapter, REFERENCE, call)
    with _counting_lines(tally):
        by_fast = read(adapter, FAST, call)
    tally.records += 1
    tally.engines.update((by_reference.engine, by_fast.engine))
    if by_reference.profile is None or by_fast.profile is None:
        if by_reference.refusal == by_fast.refusal:
            tally.refusals_equal += 1
        else:
            tally.kinds[REFUSAL] += 1
            ours, theirs = _shown(by_reference), _shown(by_fast)
            tally.differing.append(f"{sample_id}: {REFUSAL}: reference {ours} fast {theirs}")
    else:
        names = differing_attributes(by_reference.profile, by_fast.profile)
        if names:
            tally.kinds.update(names)
            tally.differing.append(f"{sample_id}: {', '.join(names)}")
        else:
            tally.profiles_equal += 1
    return by_fast if adapter.engine == FAST else by_reference


def _shown(reading: Reading) -> str:
    return "(a profile)" if reading.refusal is None else str(reading.refusal)


@contextlib.contextmanager
def comparing() -> Iterator[Tally]:
    """While open, every record a ``FASTAAdapter`` of this process reads is read by both
    readers and compared, and the tally given counts it; the adapter's own reader's
    profile or refusal is what the caller gets. Not for use from several threads."""
    tally = Tally()

    def compared(self: FASTAAdapter, sample_id: str, sample_sequence: str) -> AlleleProfile:
        tally.calling.add(self.engine)
        reading = compare(self, sample_id, sample_sequence, tally)
        if isinstance(reading.outcome, Exception):
            raise reading.outcome
        return reading.outcome

    FASTAAdapter._profile = compared  # type: ignore[method-assign]
    try:
        yield tally
    finally:
        FASTAAdapter._profile = _unwrapped_profile  # type: ignore[method-assign]


# --- which lines of the fast reader a record reached ------------------------------------------


def _can_count_lines() -> bool:
    return hasattr(sys, "monitoring")


def _codes(code: CodeType) -> Iterator[CodeType]:
    """``code`` and every code object nested in it (a generator expression's)."""
    yield code
    for constant in code.co_consts:
        if isinstance(constant, CodeType):
            yield from _codes(constant)


def _fast_codes() -> dict[CodeType, str]:
    """Each code object of the fast reader, with its ``module:function``."""
    found: dict[CodeType, str] = {}
    for function in _FAST_CODE:
        where = f"{function.__module__.rsplit('.', 1)[-1]}:{function.__name__}"
        for code in _codes(function.__code__):
            found[code] = where
    return found


def fast_lines() -> dict[str, str]:
    """Every line of the fast reader's code that can be reached, as ``Tally.paths`` names
    it, with its source text."""
    lines: dict[str, str] = {}
    for code, where in _fast_codes().items():
        source = inspect.getsourcelines(inspect.getmodule(code))[0]  # type: ignore[arg-type]
        for _, _, line in code.co_lines():
            if line is not None and line != code.co_firstlineno:
                lines[f"{where}:{line}"] = source[line - 1].strip()
    return lines


def unreached(tally: Tally) -> list[str]:
    """The lines of the fast reader's code that no record of ``tally`` reached.

    Raises:
        RuntimeError: If the tally could not count lines (Python 3.11)
    """
    if tally.paths is None:
        raise RuntimeError("lines reached are counted on Python 3.12 or later")
    return [f"{name}  {text}" for name, text in fast_lines().items() if not tally.paths[name]]


@contextlib.contextmanager
def _counting_lines(tally: Tally) -> Iterator[None]:
    """While open, count once in ``tally.paths`` each line of the fast reader reached."""
    if tally.paths is None:
        yield
        return
    monitoring: Any = getattr(sys, "monitoring")  # noqa: B009 - not in Python 3.11
    tool = monitoring.PROFILER_ID
    codes = _fast_codes()
    reached: set[str] = set()

    def line(code: CodeType, number: int) -> object:
        if number != code.co_firstlineno:
            reached.add(f"{codes[code]}:{number}")
        return monitoring.DISABLE

    monitoring.use_tool_id(tool, "evehap fasta_engines")
    monitoring.register_callback(tool, monitoring.events.LINE, line)
    for code in codes:
        monitoring.set_local_events(tool, code, monitoring.events.LINE)
    monitoring.restart_events()
    try:
        yield
    finally:
        for code in codes:
            monitoring.set_local_events(tool, code, 0)
        monitoring.register_callback(tool, monitoring.events.LINE, None)
        monitoring.free_tool_id(tool)
        tally.paths.update(reached)
