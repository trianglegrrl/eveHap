"""Where a cut genome's own start and end meet in its alignment (TASKS.md B4).

A complete genome that does not start at the origin is cut at an anchor (``place``), so
its own start and end meet inside the alignment. Bases there may be junk before or
after the genome rather than part of it, and the aligner may swap a junk base for an
identical genome base beside it. Bases inserted outside the record's trusted span (from
the start of its first run of ANCHOR_LENGTH aligned matching bases to the end of its
last) are therefore not known to be the genome's, and are reported unobserved: junk
there is never an insertion, at the price of a real insertion within about
ANCHOR_LENGTH bases of the record's own start or end (315.1C in a record starting at
298-315) being unobserved too. The record runs across the origin when the reference
positions of its aligned bases fall back by more than half the genome, and neither side
of that fall can be read as well on the other side of it, by the reference or by those
untrusted bases (a genome without its first base, whose last base G aligns to
position 1 as well as to 16569, does not; a genome rotated by 9 with 13 junk bases does).
"""

from typing import NamedTuple

from evehap.adapters.fasta_placement import ANCHOR_LENGTH
from evehap.core.letter_case import upper_case


class Junction(NamedTuple):
    """Whether a cut genome runs across the origin, and the anchors of the bases
    inserted where its end meets its start that are not known to be the genome's."""

    crosses: bool
    insertions: frozenset[int]


class Column(NamedTuple):
    """A record base in its alignment: its offset in the record as given, the 1-based
    reference position it is aligned to (an inserted base: the one before it), whether
    it is inserted or matches the reference, and the base."""

    offset: int
    position: int
    inserted: bool
    matches: bool
    base: str


def junction(aligned_ref: str, aligned_sample: str, rotation: int, start: int) -> Junction:
    """Read where a cut genome, aligned to the reference started at index ``rotation``,
    has its own start: index ``start`` of its aligned sample."""
    columns = _columns(aligned_ref, aligned_sample, rotation, start)
    first, last = _trusted_span(columns)
    outside = [c for c in columns if c.inserted and not first <= c.offset <= last]
    head = "".join(c.base for c in outside if c.offset < first)
    tail = "".join(c.base for c in outside if c.offset > last)
    aligned = [c for c in columns if not c.inserted]
    reference = _reference(aligned_ref, rotation)
    crosses = _crosses(aligned, reference, head, tail)
    return Junction(crosses, frozenset(c.position for c in outside))


def _reference(aligned_ref: str, rotation: int) -> str:
    """The unrotated reference of an alignment to the reference started at ``rotation``."""
    rotated = aligned_ref.replace("-", "").upper()
    turn = len(rotated) - rotation
    return rotated[turn:] + rotated[:turn]


def _crosses(aligned: list[Column], reference: str, head: str, tail: str) -> bool:
    """Whether the aligned bases, in record order, run across the origin: their position
    falls back by more than half the genome, and neither side of the fall can be read
    on the other side as well: by the reference just across the fall, or by the
    untrusted bases inserted at the record's other end (``head`` before the trusted span,
    ``tail`` after it), which an aligner may swap for identical genome bases."""
    falls = [
        i
        for i in range(1, len(aligned))
        if aligned[i].position < aligned[i - 1].position - len(reference) // 2
    ]
    if not falls:
        return False
    before = "".join(c.base for c in aligned[: falls[0]])
    after = "".join(c.base for c in aligned[falls[0] :])
    end, start = aligned[falls[0] - 1].position, aligned[falls[0]].position
    after_fits = after == reference[end : end + len(after)] or head.endswith(after)
    before_fits = before == reference[max(start - 1 - len(before), 0) : start - 1]
    return not (after_fits or before_fits or tail.startswith(before))


def _columns(aligned_ref: str, aligned_sample: str, rotation: int, start: int) -> list[Column]:
    """Each record base's column, in the order of the record as given."""
    length = len(aligned_ref) - aligned_ref.count("-")
    bases = len(aligned_sample) - aligned_sample.count("-")
    columns: list[Column] = []
    ref_pos = sample_pos = 0
    for ref_base, sample_base in zip(aligned_ref.upper(), upper_case(aligned_sample), strict=True):
        ref_pos += ref_base != "-"
        if sample_base == "-":
            continue
        index = (sample_pos - start) % bases
        position = (ref_pos - 1 + rotation) % length + 1
        inserted, matches = ref_base == "-", ref_base == sample_base
        columns.append(Column(index, position, inserted, matches, sample_base))
        sample_pos += 1
    return sorted(columns)


def _trusted_span(columns: list[Column]) -> tuple[int, int]:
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
