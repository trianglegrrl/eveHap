"""One placement for an insertion or deletion inside a repeat, shared by the tree and every input.

Deleting one C from the run CCCCC, or inserting one, gives the same molecule wherever in
the run it is written, so the same event has several spellings: PhyloTree writes
``8281-8289d`` and ``60.1T``, while ``bcftools norm`` and GATK write the first copy of
the repeat (``8271-8279``) and an aligner may write any position in between. Comparing
those spellings position by position counts a carried event as missing.

Every indel is therefore moved to its 3'-most equivalent placement against rCRS before
it is compared, in the tree's expected states and in each sample. The 3' end is chosen
because PhyloTree, Haplogrep and the HGVS nomenclature write there: the tree's own
notation is nearly always already in that place, so its weights and the mutations
reported to the user keep the names users know. Normalised VCFs (5' end) move instead.
"""

from collections.abc import Iterable
from typing import Optional


def right_align_insertion(anchor: int, bases: str, reference: str) -> tuple[int, str]:
    """Move bases inserted after ``anchor`` to the 3'-most equivalent anchor.

    Inserting ``bases`` after ``anchor`` gives the same sequence as inserting them,
    rotated by one, after ``anchor + 1`` whenever the next reference base equals the
    first inserted base. The genome is circular: the base after 16569 is position 1, so
    a G inserted after 16569 (rCRS 16569 and 1 are both G) is placed after 1, as
    ``16569d`` is placed at 1 (``right_align_deletion``).

    Args:
        anchor: 1-based reference position the bases are inserted after
        bases: Inserted bases (upper case)
        reference: Reference sequence (rCRS)

    Returns:
        (anchor, bases) at the 3'-most placement, the anchor in 1..len(reference)
    """
    length = len(reference)
    for _ in range(length):  # never a whole turn
        if reference[anchor % length] != bases[0]:
            break
        bases = bases[1:] + bases[0]
        anchor += 1
    return wrap_position(anchor, length), bases


def insertion_anchors(anchor: int, bases: str, reference: str) -> tuple[int, ...]:
    """Every anchor bases inserted after ``anchor`` may be stored at, a base other than
    A, C, G or T (N, an ambiguity code) standing for any base.

    ``right_align_insertion`` moves the bases one anchor at a time while the next
    reference base equals the first inserted base, rotating them: after k steps the
    reference bases passed are the inserted bases repeated. An unknown base matches any
    reference base, but the same one each time it comes round. Over all readings of the
    unknown bases, the stored anchor is any from ``anchor`` to the furthest such step,
    past 16569 to 1 onwards (the genome is circular, as for ``right_align_insertion``).

    Args:
        anchor: 1-based reference position the bases are inserted after
        bases: Inserted bases (upper case)
        reference: Reference sequence (rCRS)
    """
    length = len(reference)
    reading = list(bases)
    end = anchor
    while end - anchor < length - 1:
        i = (end - anchor) % len(bases)
        following = reference[end % length]
        if reading[i] not in "ACGT":
            reading[i] = following
        elif reading[i] != following:
            break
        end += 1
    return tuple(wrap_position(stored, length) for stored in range(anchor, end + 1))


def wrap_position(position: int, length: int) -> int:
    """A 1-based position on the circular genome: ``length + 1`` is 1."""
    return (position - 1) % length + 1


def right_align_deletion(first: int, last: int, reference: str) -> tuple[int, int]:
    """Move the deletion of reference positions ``first..last`` to its 3'-most placement.

    Deleting ``first..last`` gives the same sequence as deleting ``first+1..last+1``
    whenever the base at ``first`` equals the base after ``last``. The genome is
    circular, so the base after the last one is position 1: rCRS 16569 and 1 are both
    G, and ``16569d`` is placed at 1 (TASKS.md A24, owner decision). A placement past
    the end comes back as ``len(reference) + k``; ``wrap_position`` maps it to ``k``.

    Args:
        first: First deleted 1-based position
        last: Last deleted 1-based position
        reference: Reference sequence (rCRS)

    Returns:
        (first, last) at the 3'-most placement, possibly past ``len(reference)``
    """
    length = len(reference)
    turn = first + length - (last - first + 1)  # never move a whole turn
    while first < turn and reference[(first - 1) % length] == reference[last % length]:
        first, last = first + 1, last + 1
    return first, last


def left_align_deletion(first: int, last: int, reference: str) -> tuple[int, int]:
    """The deletion of ``first..last`` at its 5'-most placement (not across position 1)."""
    while first > 1 and reference[first - 2] == reference[last - 1]:
        first, last = first - 1, last - 1
    return first, last


def deletion_span(first: int, last: int, reference: str) -> tuple[int, int]:
    """The positions the deletion of ``first..last`` (``last`` past ``len(reference)`` for
    a run across the origin, ``deletion_runs``) may be written at on the circular genome:
    the first of its 5'-most placement to the last of its 3'-most, as (low, high) with
    ``low`` in 1..len(reference) and ``high`` past the end where the span runs across the
    origin. rCRS 16569 and 1 are both G: ``1d`` may be written ``16569d`` (16569, 16570),
    and 16568-16569 + 1-2 deleted (TASKS.md H4) may be written 16566-16569d."""
    length = len(reference)
    low, high = first, last
    while (
        low > last - length + 1 and reference[(low - 2) % length] == reference[(high - 1) % length]
    ):
        low, high = low - 1, high - 1
    _, right = right_align_deletion(first, last, reference)
    turn = length if low < 1 else 0
    return low + turn, right + turn


def left_align_anchor(anchor: int, bases: str, reference: str) -> int:
    """The anchor of bases inserted after ``anchor`` at their 5'-most placement."""
    while anchor > 0 and reference[anchor - 1] == bases[-1]:
        bases, anchor = bases[-1] + bases[:-1], anchor - 1
    return anchor


def deletion_footprint(first: int, last: int, reference: str) -> tuple[int, int]:
    """The reference positions the deletion of ``first..last`` may be written at: the
    first of its 5'-most placement to the last of its 3'-most (not past the end)."""
    left_first, _ = left_align_deletion(first, last, reference)
    _, right_last = right_align_deletion(first, last, reference)
    return left_first, min(right_last, len(reference))


def insertion_footprint(anchor: int, bases: str, reference: str) -> tuple[int, int]:
    """The reference positions bases inserted after ``anchor`` may be written between:
    the anchor of their 5'-most placement to the position after their 3'-most anchor."""
    left_anchor = left_align_anchor(anchor, bases, reference)
    right_anchor, _ = right_align_insertion(anchor, bases, reference)
    if right_anchor < anchor:  # placed past 16569: the footprint stops at the end
        right_anchor = len(reference)
    return max(left_anchor, 1), min(right_anchor + 1, len(reference))


def insertion_span(anchor: int, bases: str, reference: str) -> tuple[int, int]:
    """The positions bases inserted after ``anchor`` may be written between on the
    circular genome: the anchor of their 5'-most placement to the position after their
    3'-most anchor, as (low, high) with ``low`` in 1..len(reference) and ``high`` past
    the end where the span runs across the origin. T inserted after 16569 is (16569,
    16570); G inserted after 1 may be written after 16568, (16568, 16571)."""
    length = len(reference)
    low, rotated = anchor, bases
    while low > anchor - length and reference[(low - 1) % length] == rotated[-1]:
        rotated, low = rotated[-1] + rotated[:-1], low - 1
    right, _ = right_align_insertion(anchor, bases, reference)
    right += length if right < anchor else 0
    turn = length if low < 1 else 0
    return low + turn, right + 1 + turn


def deletion_runs(
    positions: Iterable[int], length: Optional[int] = None
) -> tuple[tuple[int, int], ...]:
    """Group deleted positions into (first, last) runs of consecutive positions.

    With the genome's ``length``, a run ending at ``length`` and one starting at 1 are
    one run across the origin (the genome is circular), last in the result as
    ``(first, length + k)`` with ``k`` its last position after the origin;
    ``wrap_position`` maps the positions past ``length`` back.
    """
    runs: list[tuple[int, int]] = []
    for position in sorted(set(positions)):
        if runs and runs[-1][1] == position - 1:
            runs[-1] = (runs[-1][0], position)
        else:
            runs.append((position, position))
    if length is not None and len(runs) > 1 and runs[0][0] == 1 and runs[-1][1] == length:
        runs = runs[1:-1] + [(runs[-1][0], length + runs[0][1])]
    return tuple(runs)


def trim_alleles(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Drop the bases REF and ALT share at the start (the VCF padding base), then at the end.

    ``(8270, "CACCCCCTCT", "C")`` becomes ``(8271, "ACCCCCTCT", "")``; a pure insertion
    comes back with an empty REF and ``pos`` one past its anchor.
    """
    ref, alt = ref.upper(), alt.upper()
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return pos, ref, alt


def inserted_after(pos: int, ref: str, alt: str, length: int) -> Optional[tuple[int, str]]:
    """(anchor, bases) inserted by trimmed alleles that lengthen REF, else None.

    The extra ALT bases are read as inserted after the last REF base (after
    ``pos - 1`` for an empty REF). The genome of ``length`` bases is circular: bases
    inserted before position 1 (``1 G TG``) are inserted after ``length`` (TASKS.md H9).
    """
    if len(alt) <= len(ref):
        return None
    return wrap_position(pos + len(ref) - 1, length), alt[len(ref) :]
