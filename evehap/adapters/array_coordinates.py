"""The coordinate systems a consumer-array export may give mtDNA positions in, and the
choice among them by the export's own bases (TASKS.md A12).

Exports made on build 36 (and some later ones) give mtDNA on the Yoruba sequence
(NC_001807, the chrM of hg18 and hg19, 16571 bp), not rCRS. The header's build does not
say which: the table under which most genotyped bases equal the rCRS base does. Most
mtDNA positions are the same in any person, so the right table matches nearly every base
and a shifted one about a quarter of them.
"""

from collections.abc import Iterable
from typing import Optional

from evehap.core.profile import MTDNA_LENGTH
from evehap.core.roots import rcrs_sequence

#: (first position, offset to add to reach rCRS), in position order; an offset of None
#: marks positions with no rCRS counterpart (bases the other sequence has and rCRS lacks)
Table = tuple[tuple[int, Optional[int]], ...]

RCRS = "rCRS"
YORUBA = "Yoruba"
SHIFT_ABOVE_310 = "build-36 shift (-1 above 310)"

COORDINATE_TABLES: dict[str, Table] = {
    RCRS: ((1, 0),),
    # NC_001807.4 against rCRS (sequence and UCSC's hg19ToHg38 chrM chain agree): Yoruba
    # 303-318 is CCCCCCCC T CCCCCC G where rCRS 303-316 is CCCCCCC T CCCCC G, so each C
    # run has a C more (310, 312) and the T at 311 is rCRS 310; no base for rCRS's 3107
    # placeholder; a C more in the run at 16184
    YORUBA: (
        (1, 0),
        (310, None),
        (311, -1),
        (312, None),
        (313, -2),
        (3109, -1),
        (16184, None),
        (16185, -2),
    ),
    # Every position above 310 one higher than rCRS: the shift eveHap applied before to an
    # export whose header named build 36
    SHIFT_ABOVE_310: ((1, 0), (311, -1)),
}

#: Bases with one call needed before a table other than rCRS can be chosen
MIN_FIT_BASES = 20
#: How much more of the bases another table must match than rCRS to be chosen
FIT_MARGIN = 0.10
#: Below this share of bases matching rCRS under the chosen table, the export is flagged
MIN_MATCH = 0.80


def to_rcrs(table: Table, position: int) -> Optional[int]:
    """``position`` under ``table`` as an rCRS position; None if rCRS has no counterpart
    (it may still lie outside 1-16569)."""
    offset: Optional[int] = 0
    for start, step in table:
        if position < start:
            break
        offset = step
    return None if offset is None else position + offset


def match_fractions(calls: Iterable[tuple[int, str]]) -> dict[str, Optional[float]]:
    """For each table, the share of ``calls`` (position, base) whose base is the rCRS base
    at the position it maps to; None if no call maps inside 1-16569."""
    reference = rcrs_sequence()
    calls = tuple(calls)
    fractions: dict[str, Optional[float]] = {}
    for name, table in COORDINATE_TABLES.items():
        mapped = [(to_rcrs(table, position), base) for position, base in calls]
        inside = [(p, base) for p, base in mapped if p is not None and 1 <= p <= MTDNA_LENGTH]
        matches = sum(1 for p, base in inside if reference[p - 1] == base)
        fractions[name] = matches / len(inside) if inside else None
    return fractions


def choose_table(fractions: dict[str, Optional[float]], bases: int) -> str:
    """The table whose mapping matches rCRS best, if it beats rCRS by FIT_MARGIN on at
    least MIN_FIT_BASES bases; rCRS otherwise."""
    if bases < MIN_FIT_BASES:
        return RCRS
    rcrs_share = fractions[RCRS] or 0.0
    best = max(fractions, key=lambda name: fractions[name] or 0.0)
    if (fractions[best] or 0.0) - rcrs_share >= FIT_MARGIN:
        return best
    return RCRS
