"""Which anchors a BAM's reads can tell an insertion at (TASKS.md A21).

A read shows whether bases are inserted after an anchor only if it shows every place
the insertion may be written: from the anchor of its 5'-most placement in rCRS (the
start of the repeat it would lengthen) to the base after the anchor. A read that ends
or starts inside the run of Cs at 16184-16188 shows the same bases whether or not the
run has one C more, so it says nothing about an insertion there, in either direction.

Where enough reads carry an indel, its region is read from the reads spanning it
(``evehap.adapters.bam_indels``). Elsewhere, the insertion after a covered anchor is
unknown when fewer than ``min_depth`` reads span the anchor's window.

The genome is circular (TASKS.md H9): the window of anchor 16569 runs on to 1, and a G
inserted after 1 may be written after 16568 (16569 and 1 are both G). A window across the
origin is spanned only by reads aligned past 16569 (CircularMapper's), not by reads
clipped at either end of the contig.
"""

from bisect import bisect_left, bisect_right
from collections.abc import Iterable, Mapping
from functools import lru_cache
from typing import Optional

from evehap.core.indels import right_align_insertion, wrap_position
from evehap.core.roots import rcrs_sequence

#: Longest repeat unit an insertion is looked for in (523-524's AC repeat is 2)
MAX_REPEAT_UNIT = 4

#: Aligned reference stretch of a read, 0-based (first, last)
Segment = tuple[int, int]


@lru_cache(maxsize=1)
def stored_units() -> tuple[tuple[str, ...], ...]:
    """For each anchor (index ``anchor - 1``), the copies of the 1 to MAX_REPEAT_UNIT
    bases before it (across the origin: 16569 is before 1) whose insertion is stored
    there (whose 3'-most placement in rCRS it is)."""
    reference = rcrs_sequence()
    turned = reference + reference
    length = len(reference)
    return tuple(
        tuple(
            unit
            for unit in (
                turned[anchor - size + length : anchor + length]
                for size in range(1, MAX_REPEAT_UNIT + 1)
            )
            if right_align_insertion(anchor, unit, reference)[0] == anchor
        )
        for anchor in range(1, length + 1)
    )


def _left_anchor(anchor: int, unit: str, reference: str) -> int:
    """The anchor of ``unit`` inserted after ``anchor`` at its 5'-most placement on the
    circular genome: 0 is 16569, -1 is 16568."""
    length = len(reference)
    start = anchor
    while anchor > start - length and reference[(anchor - 1) % length] == unit[-1]:
        unit, anchor = unit[-1] + unit[:-1], anchor - 1
    return anchor


@lru_cache(maxsize=1)
def window_starts() -> tuple[int, ...]:
    """For each anchor (index ``anchor - 1``), the 1-based first position of its
    window in rCRS: the 5'-most anchor of an insertion stored there (``stored_units``),
    0 or below where it lies before the origin (0 is 16569)."""
    reference = rcrs_sequence()
    return tuple(
        min([anchor, *(_left_anchor(anchor, u, reference) for u in units)])
        for anchor, units in enumerate(stored_units(), start=1)
    )


def _sample_window(anchor: int, bases: Mapping[int, str]) -> tuple[int, int]:
    """The anchor's window (1-based first, last) in the sample's own sequence: rCRS's,
    widened over runs the sample's substitutions lengthen (A5b's 961C makes the Cs at
    956-960 run to 965, so an insertion stored at 960 may be written up to 965). The
    genome is circular: a run may be widened across the origin, ``first`` below 1 or
    ``last`` past 16569 (TASKS.md H9)."""
    reference = rcrs_sequence()
    length = len(reference)

    def base(position: int) -> str:
        wrapped = wrap_position(position, length)
        return bases.get(wrapped, reference[wrapped - 1])

    first, last = window_starts()[anchor - 1], anchor + 1
    for unit in stored_units()[anchor - 1]:
        size = len(unit)
        low = anchor - size
        while low > anchor - length and base(low) == unit[(low - anchor - 1) % size]:
            low -= 1
        high = anchor + 1
        while high < anchor + length and base(high) == unit[(high - anchor - 1) % size]:
            high += 1
        first, last = min(first, low), max(last, high)
    return first, last


def _windows(anchors: Iterable[int], bases: Mapping[int, str]) -> list[tuple[int, int]]:
    """Each anchor's window, 0-based: rCRS's, or the sample's where it has a
    substitution beside it (``_sample_window``)."""
    length = len(rcrs_sequence())
    near = {wrap_position(p + d, length) for p in bases for d in (-1, 0, 1)}
    starts = window_starts()
    windows: list[tuple[int, int]] = []
    for anchor in anchors:
        first, last = starts[anchor - 1], anchor + 1
        if near.intersection(wrap_position(p, length) for p in range(first - 1, last + 1)):
            first, last = _sample_window(anchor, bases)
        windows.append((first - 1, last - 1))
    return windows


def unspanned_anchors(
    segments: Mapping[Segment, int],
    anchors: Iterable[int],
    min_depth: int,
    bases: Mapping[int, str],
    across: Optional[Mapping[Segment, int]] = None,
) -> set[int]:
    """The ``anchors`` (1-based) fewer than ``min_depth`` read segments span the window
    of: from its first position to the base after the last anchor an insertion stored
    there may be written at, in the sample's own sequence (``_windows``; ``bases``: the
    sample's called bases that differ from rCRS). ``segments``: each distinct segment
    and the reads aligning to it, wrapped at the contig's end; ``across``: the segments
    running past the end, not wrapped (positions past 16569 from 16569 on), which alone
    span a window across the origin."""
    length = len(rcrs_sequence())
    firsts, first_reads = _cumulative(segments, 0)
    lasts, last_reads = _cumulative(segments, 1)
    anchors = list(anchors)
    windows = _windows(anchors, bases)
    longest = max((high - low for low, high in windows), default=0) + 1
    short = [(s, n) for s, n in segments.items() if s[1] - s[0] < longest]
    unspanned: set[int] = set()
    for anchor, (low, high) in zip(anchors, windows, strict=True):
        if low < 0 or high >= length:
            turn = length if low < 0 else 0
            spans = sum(
                n for (a, b), n in (across or {}).items() if a <= low + turn and b >= high + turn
            )
            if spans < min_depth:
                unspanned.add(anchor)
            continue
        # reads starting by low, less those ending before high (a read inside the
        # window is in both counts only if it starts after low: added back)
        inside = sum(n for (first, last), n in short if first > low and last < high)
        started = first_reads[bisect_right(firsts, low)]
        ended = last_reads[bisect_left(lasts, high)]
        if started - ended + inside < min_depth:
            unspanned.add(anchor)
    return unspanned


def _cumulative(segments: Mapping[Segment, int], end: int) -> tuple[list[int], list[int]]:
    """The segments' distinct firsts (``end`` 0) or lasts (1), sorted, and for each
    index k the reads whose segment's value is among the first k."""
    reads: dict[int, int] = {}
    for segment, n in segments.items():
        reads[segment[end]] = reads.get(segment[end], 0) + n
    values = sorted(reads)
    totals = [0]
    for value in values:
        totals.append(totals[-1] + reads[value])
    return values, totals
