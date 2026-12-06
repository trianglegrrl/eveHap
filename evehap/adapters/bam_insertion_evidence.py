"""Which anchors a BAM's reads can tell an insertion at (TASKS.md A21).

A read shows whether bases are inserted after an anchor only if it shows every place
the insertion may be written: from the anchor of its 5'-most placement in rCRS (the
start of the repeat it would lengthen) to the base after the anchor. A read that ends
or starts inside the run of Cs at 16184-16188 shows the same bases whether or not the
run has one C more, so it says nothing about an insertion there, in either direction.

Where enough reads carry an indel, its region is read from the reads spanning it
(``evehap.adapters.bam_indels``). Elsewhere, the insertion after a covered anchor is
unknown when fewer than ``min_depth`` reads span the anchor's window.
"""

from bisect import bisect_left, bisect_right
from functools import lru_cache
from typing import Dict, Iterable, List, Mapping, Set, Tuple

from evehap.core.indels import left_align_anchor, right_align_insertion
from evehap.core.roots import rcrs_sequence

#: Longest repeat unit an insertion is looked for in (523-524's AC repeat is 2)
MAX_REPEAT_UNIT = 4

#: Aligned reference stretch of a read, 0-based (first, last)
Segment = Tuple[int, int]


@lru_cache(maxsize=1)
def stored_units() -> Tuple[Tuple[str, ...], ...]:
    """For each anchor (index ``anchor - 1``), the copies of the 1 to MAX_REPEAT_UNIT
    bases before it whose insertion is stored there (whose 3'-most placement in rCRS
    it is)."""
    reference = rcrs_sequence()
    return tuple(
        tuple(
            reference[anchor - size : anchor]
            for size in range(1, min(MAX_REPEAT_UNIT, anchor) + 1)
            if right_align_insertion(anchor, reference[anchor - size : anchor], reference)[0]
            == anchor
        )
        for anchor in range(1, len(reference) + 1)
    )


@lru_cache(maxsize=1)
def window_starts() -> Tuple[int, ...]:
    """For each anchor (index ``anchor - 1``), the 1-based first position of its
    window in rCRS: the 5'-most anchor of an insertion stored there (``stored_units``)."""
    reference = rcrs_sequence()
    return tuple(
        max(min([anchor, *(left_align_anchor(anchor, u, reference) for u in units)]), 1)
        for anchor, units in enumerate(stored_units(), start=1)
    )


def _sample_window(anchor: int, bases: Mapping[int, str]) -> Tuple[int, int]:
    """The anchor's window (1-based first, last) in the sample's own sequence: rCRS's,
    widened over runs the sample's substitutions lengthen (A5b's 961C makes the Cs at
    956-960 run to 965, so an insertion stored at 960 may be written up to 965)."""
    reference = rcrs_sequence()

    def base(position: int) -> str:
        return bases.get(position, reference[position - 1])

    first, last = window_starts()[anchor - 1], anchor + 1
    for unit in stored_units()[anchor - 1]:
        size = len(unit)
        low = anchor - size
        while low >= 1 and base(low) == unit[(low - anchor - 1) % size]:
            low -= 1
        high = anchor + 1
        while high <= len(reference) and base(high) == unit[(high - anchor - 1) % size]:
            high += 1
        first, last = min(first, max(low, 1)), max(last, min(high, len(reference)))
    return first, last


def _windows(anchors: Iterable[int], bases: Mapping[int, str]) -> List[Tuple[int, int]]:
    """Each anchor's window, 0-based: rCRS's, or the sample's where it has a
    substitution beside it (``_sample_window``)."""
    near = {p + d for p in bases for d in (-1, 0, 1)}
    starts = window_starts()
    windows: List[Tuple[int, int]] = []
    for anchor in anchors:
        first, last = starts[anchor - 1], anchor + 1
        if near.intersection(range(first - 1, last + 1)):
            first, last = _sample_window(anchor, bases)
        windows.append((first - 1, last - 1))
    return windows


def unspanned_anchors(
    segments: Mapping[Segment, int],
    anchors: Iterable[int],
    min_depth: int,
    bases: Mapping[int, str],
) -> Set[int]:
    """The ``anchors`` (1-based) fewer than ``min_depth`` read segments span the window
    of: from its first position to the base after the last anchor an insertion stored
    there may be written at, in the sample's own sequence (``_windows``; ``bases``: the
    sample's called bases that differ from rCRS). ``segments``: each distinct segment
    and the reads aligning to it."""
    firsts, first_reads = _cumulative(segments, 0)
    lasts, last_reads = _cumulative(segments, 1)
    anchors = list(anchors)
    windows = _windows(anchors, bases)
    longest = max((high - low for low, high in windows), default=0) + 1
    short = [(s, n) for s, n in segments.items() if s[1] - s[0] < longest]
    unspanned: Set[int] = set()
    for anchor, (low, high) in zip(anchors, windows, strict=True):
        # reads starting by low, less those ending before high (a read inside the
        # window is in both counts only if it starts after low: added back)
        inside = sum(n for (first, last), n in short if first > low and last < high)
        started = first_reads[bisect_right(firsts, low)]
        ended = last_reads[bisect_left(lasts, high)]
        if started - ended + inside < min_depth:
            unspanned.add(anchor)
    return unspanned


def _cumulative(segments: Mapping[Segment, int], end: int) -> Tuple[List[int], List[int]]:
    """The segments' distinct firsts (``end`` 0) or lasts (1), sorted, and for each
    index k the reads whose segment's value is among the first k."""
    reads: Dict[int, int] = {}
    for segment, n in segments.items():
        reads[segment[end]] = reads.get(segment[end], 0) + n
    values = sorted(reads)
    totals = [0]
    for value in values:
        totals.append(totals[-1] + reads[value])
    return values, totals
