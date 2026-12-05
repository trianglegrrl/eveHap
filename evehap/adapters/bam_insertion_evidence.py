"""Which anchors a BAM's reads can tell an insertion at (TASKS.md A21).

A read shows whether bases are inserted after an anchor only if it shows every place
the insertion may be written: from the anchor of its 5'-most placement in rCRS (the
start of the repeat it would lengthen) to the base after the anchor. A read that ends
or starts inside the run of Cs at 16184-16188 shows the same bases whether or not the
run has one C more, so it says nothing about an insertion there, in either direction.

Where a read carries an indel, its region is read from the reads spanning it
(``evehap.adapters.bam_indels``). Elsewhere, the insertion after a covered anchor is
unknown when fewer than ``min_depth`` reads span the anchor's window.
"""

from bisect import bisect_left, bisect_right
from functools import lru_cache
from typing import Iterable, List, Set, Tuple

from evehap.core.indels import left_align_anchor, right_align_insertion
from evehap.core.roots import rcrs_sequence

#: Longest repeat unit an insertion is looked for in (523-524's AC repeat is 2)
MAX_REPEAT_UNIT = 4

#: Aligned reference stretch of a read, 0-based (first, last)
Segment = Tuple[int, int]


@lru_cache(maxsize=1)
def window_starts() -> Tuple[int, ...]:
    """For each anchor (index ``anchor - 1``), the 1-based first position of its
    window: the 5'-most anchor of an insertion of a copy of the 1 to MAX_REPEAT_UNIT
    bases before it that is stored there (whose 3'-most placement it is)."""
    reference = rcrs_sequence()
    starts: List[int] = []
    for anchor in range(1, len(reference) + 1):
        start = anchor
        for size in range(1, min(MAX_REPEAT_UNIT, anchor) + 1):
            unit = reference[anchor - size : anchor]
            if right_align_insertion(anchor, unit, reference)[0] == anchor:
                start = min(start, left_align_anchor(anchor, unit, reference))
        starts.append(max(start, 1))
    return tuple(starts)


def unspanned_anchors(
    segments: Iterable[Segment], anchors: Iterable[int], min_depth: int
) -> Set[int]:
    """The ``anchors`` (1-based) fewer than ``min_depth`` read segments span the window
    of: from its first position (``window_starts``) to the base after the anchor."""
    spans = list(segments)
    firsts = sorted(first for first, _ in spans)
    lasts = sorted(last for _, last in spans)
    starts = window_starts()
    longest = max(anchor + 1 - start for anchor, start in enumerate(starts, start=1))
    short = [(first, last) for first, last in spans if last - first < longest]
    unspanned: Set[int] = set()
    for anchor in anchors:
        low, high = starts[anchor - 1] - 1, anchor  # 0-based window
        # reads starting by low, less those ending before high (a read inside the
        # window is in both counts only if it starts after low: added back)
        inside = sum(1 for first, last in short if first > low and last < high)
        spanning = bisect_right(firsts, low) - bisect_left(lasts, high) + inside
        if spanning < min_depth:
            unspanned.add(anchor)
    return unspanned
