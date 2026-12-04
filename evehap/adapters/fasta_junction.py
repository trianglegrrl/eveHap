"""Where a cut genome's own start and end meet in its alignment (TASKS.md B4, review-r).

A complete genome that does not start at the origin is cut at an anchor (``place``), so
its own start and end meet inside the alignment. Bases there may be junk before or
after the genome rather than part of it, and the aligner may swap a junk base for an
identical genome base beside it. Bases inserted outside the record's trusted span (from
the start of its first run of ANCHOR_LENGTH aligned matching bases to the end of its
last) are therefore not known to be the genome's, and are reported unobserved: junk
there is never an insertion, at the price of a real insertion within about
ANCHOR_LENGTH bases of the record's own start or end (315.1C in a record starting at
298-315) being unobserved too. Whether the record runs across the origin is read
leaving out as many aligned bases at each end as there are such inserted bases.
"""

from typing import FrozenSet, List, NamedTuple, Tuple

from evehap.adapters.fasta_placement import ANCHOR_LENGTH


class Junction(NamedTuple):
    """Whether a cut genome runs across the origin, and the anchors of the bases
    inserted where its end meets its start that are not known to be the genome's."""

    crosses: bool
    insertions: FrozenSet[int]


class Column(NamedTuple):
    """A record base in its alignment: its offset in the record as given, the 1-based
    reference position it is aligned to (an inserted base: the one before it), and
    whether it is inserted or matches the reference."""

    offset: int
    position: int
    inserted: bool
    matches: bool


def junction(aligned_ref: str, aligned_sample: str, rotation: int, start: int) -> Junction:
    """Read where a cut genome, aligned to the reference started at index ``rotation``,
    has its own start: index ``start`` of its aligned sample."""
    columns = _columns(aligned_ref, aligned_sample, rotation, start)
    first, last = _trusted_span(columns)
    outside = [c for c in columns if c.inserted and not first <= c.offset <= last]
    skip = len(outside)
    aligned = [c for c in columns if not c.inserted]
    inner = [c.position for c in aligned[skip : len(aligned) - skip]]
    crosses = bool(inner) and inner[0] > inner[-1]
    return Junction(crosses, frozenset(c.position for c in outside))


def _columns(aligned_ref: str, aligned_sample: str, rotation: int, start: int) -> List[Column]:
    """Each record base's column, in the order of the record as given."""
    length = len(aligned_ref) - aligned_ref.count("-")
    bases = len(aligned_sample) - aligned_sample.count("-")
    columns: List[Column] = []
    ref_pos = sample_pos = 0
    for ref_base, sample_base in zip(aligned_ref.upper(), aligned_sample.upper(), strict=True):
        ref_pos += ref_base != "-"
        if sample_base == "-":
            continue
        index = (sample_pos - start) % bases
        position = (ref_pos - 1 + rotation) % length + 1
        columns.append(Column(index, position, ref_base == "-", ref_base == sample_base))
        sample_pos += 1
    return sorted(columns)


def _trusted_span(columns: List[Column]) -> Tuple[int, int]:
    """The record indices from the start of its first run of ANCHOR_LENGTH consecutive
    aligned matching bases to the end of its last; every index if it has none."""
    ends = []
    run = 0
    for previous, column in zip([None, *columns], columns, strict=False):
        consecutive = previous is not None and column.offset == previous.offset + 1
        run = (run + 1 if consecutive else 1) if column.matches else 0
        if run >= ANCHOR_LENGTH:
            ends.append(column.offset)
    if not ends:
        return columns[0].offset, columns[-1].offset
    return ends[0] - ANCHOR_LENGTH + 1, ends[-1]
