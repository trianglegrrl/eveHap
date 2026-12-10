"""How a sequence the reads show across an indel region reads against rCRS (TASKS.md A21).

Reads of one molecule show one sequence across a region (from the base before the
region's first indel placement to the base after its last), whatever their CIGARs say:
an aligner writes an indel in a repeat at any of its equivalent placements. So each
distinct sequence is read once, in one canonical way, and reads with the same sequence
are the same allele.

The commonest sequence (the major) is aligned to rCRS as FASTA input is: the aligner's
best global alignment with its own placement of each gap, each deletion then moved 3'
across bases the sequence shows as rCRS's (``evehap.adapters.deletions``), and each
insertion stored at its 3'-most placement in rCRS (``AlleleProfile.add_insertion``). So
the major reads as the same sequence does from FASTA: A5b's 961C with 960.1C, not 965.1C
as a gap at the 3' end of the sample's own run of Cs would give
(``tests/test_adapters/test_bam_fasta_agreement.py`` checks every indel cluster of both
trees). Indels close together are read in one region (``bam_indels.JOINED_REGION_GAP``),
as FASTA's whole-genome alignment reads them.

Every other sequence is aligned to the major, and that alignment composed with the
major's. Its gaps are placed at the major's own gaps where they can be, so a sequence
without the major's insertion reads as rCRS there; else 3'-most in the major's sequence,
but an insertion not past a base that differs from rCRS (as FASTA stores it). A sequence
that differs from the major only by a run one base shorter is thus read as deleting the
run's last base, beside the major's own bases: it agrees with the major everywhere else,
even when the major carries a substitution inside the run (``16189C`` in a run of ten
Cs), and one a base longer as inserting it where FASTA would (16188.1C there).

Bases a sequence has where the major deletes reference positions fill those positions
from the 5' end (what is left over is inserted after them, or the rest deleted at their
3' end), so a sequence without the major's deletion shows the reference bases there.
"""

from dataclasses import dataclass
from functools import lru_cache
from typing import Any, Callable, Dict, FrozenSet, List, Optional, Sequence, Set, Tuple

#: Alignment scores against rCRS, for FASTA records (``FASTAAdapter._get_aligner``) and
#: for reads across an indel region. Chosen with the FASTA aligner (0ddd658), not tuned:
#: gaps cost far more than mismatches, as indels are rarer than substitutions in mtDNA
#: (TASKS.md I13)
MATCH_SCORE = 2
MISMATCH_SCORE = -1
OPEN_GAP_SCORE = -10
EXTEND_GAP_SCORE = -0.5
#: Two sequences of one length differing at no more positions are aligned base to base
MAX_GAPLESS_MISMATCHES = 3
#: What a deleted position shows
DELETED = "-"

#: An alignment column: (index in the first sequence, index in the second), None for a gap
Column = Tuple[Optional[int], Optional[int]]


@dataclass(frozen=True)
class RegionAllele:
    """A sequence read against the region's rCRS bases.

    ``shown`` holds, for each region position (0-based offset), the base the sequence
    shows there or ``-``, and an index into the sequence: the base's, or for ``-`` that
    of the base after the deletion. ``inserted`` holds, for each offset after which the
    sequence inserts bases (-1: before the region's first position), their indices.
    """

    shown: Tuple[Tuple[int, str, int], ...]
    inserted: Tuple[Tuple[int, Tuple[int, ...]], ...]


@lru_cache(maxsize=1)
def _aligner() -> Any:
    from Bio.Align import PairwiseAligner

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = MATCH_SCORE
    aligner.mismatch_score = MISMATCH_SCORE
    aligner.open_gap_score = OPEN_GAP_SCORE
    aligner.extend_gap_score = EXTEND_GAP_SCORE
    return aligner


def _raw_columns(first: str, second: str) -> List[Column]:
    """A best global alignment of two sequences, as columns."""
    if len(first) == len(second):
        mismatches = sum(a != b for a, b in zip(first, second, strict=True))
        if mismatches <= MAX_GAPLESS_MISMATCHES:
            return [(i, i) for i in range(len(first))]
    best = next(iter(_aligner().align(first, second)))
    columns: List[Column] = []
    i = j = 0
    blocks = zip(best.aligned[0].tolist(), best.aligned[1].tolist(), strict=True)
    for (start1, end1), (start2, end2) in blocks:
        columns += [(k, None) for k in range(i, start1)]
        columns += [(None, k) for k in range(j, start2)]
        columns += [(start1 + k, start2 + k) for k in range(end1 - start1)]
        i, j = end1, end2
    columns += [(k, None) for k in range(i, len(first))]
    columns += [(None, k) for k in range(j, len(second))]
    return columns


def _is_pair(column: Column) -> bool:
    return column[0] is not None and column[1] is not None


def _rotated(
    columns: Sequence[Column], i: int, j: int, first: str, second: str, as_fasta: bool
) -> Optional[List[Column]]:
    """Columns ``i..j`` with the gap run ``i..j-1`` moved one column 3' across the pair
    at ``j``, if the second sequence's base there equals the run's first base (the
    same sequences, no more mismatches); None otherwise. ``as_fasta``: a deletion moves
    only across a pair that matches (FASTA input's rule, ``right_align_deleted``), and
    an insertion not at all (it is stored at its 3'-most placement in rCRS, as FASTA's)."""
    pair_first, pair_second = _pair(columns[j])
    run_first, run_second = columns[i]
    if run_second is None:  # the second sequence deletes first[run_first..]
        if run_first is None or second[pair_second] != first[run_first]:
            return None
        if as_fasta and second[pair_second] != first[pair_first]:
            return None
        deleted: List[Column] = [(c[0], None) for c in columns[i + 1 : j]]
        return [(run_first, pair_second), *deleted, (pair_first, None)]
    if as_fasta or second[pair_second] != second[run_second]:
        return None
    inserted: List[Column] = [(None, c[1]) for c in columns[i + 1 : j]]
    return [(pair_first, run_second), *inserted, (None, pair_second)]


def _index(index: Optional[int]) -> int:
    """An index from an alignment column that must hold a base."""
    if index is None:
        raise ValueError("Alignment column holds no base on either side")
    return index


def _pair(column: Column) -> Tuple[int, int]:
    """The indices of an aligned pair of bases."""
    first, second = column
    if first is None or second is None:
        raise ValueError(f"Alignment column {column} is not a pair of bases")
    return first, second


#: Whether a gap run (columns ``i..j-1``) stays where it is instead of moving 3'
Keep = Callable[[Sequence[Column], int, int], bool]


def _three_prime(
    columns: Sequence[Column],
    first: str,
    second: str,
    as_fasta: bool = False,
    keep: Optional[Keep] = None,
) -> List[Column]:
    """The alignment with each gap run moved 3' as far as it goes (``_rotated``), or
    until ``keep`` says it stays."""
    out = list(columns)
    i = 0
    while i < len(out):
        if _is_pair(out[i]):
            i += 1
            continue
        deletion = out[i][1] is None
        j = i
        while j < len(out) and not _is_pair(out[j]) and (out[j][1] is None) == deletion:
            j += 1
        moved = None
        if j < len(out) and _is_pair(out[j]) and not (keep is not None and keep(out, i, j)):
            moved = _rotated(out, i, j, first, second, as_fasta)
        if moved is None:
            i = j
        else:
            out[i : j + 1] = moved
            i += 1
    return out


def _reversed(columns: Sequence[Column], first: str, second: str) -> List[Column]:
    """The alignment of the two sequences read backwards."""

    def back(index: Optional[int], length: int) -> Optional[int]:
        return None if index is None else length - 1 - index

    return [(back(a, len(first)), back(b, len(second))) for a, b in reversed(columns)]


def _five_prime(columns: Sequence[Column], first: str, second: str) -> List[Column]:
    """The alignment with each gap run moved 5' as far as it goes."""
    backwards = _three_prime(_reversed(columns, first, second), first[::-1], second[::-1])
    return _reversed(backwards, first[::-1], second[::-1])


def align(first: str, second: str, as_fasta: bool = False) -> Tuple[Column, ...]:
    """The canonical alignment of ``second`` to ``first``: a best global alignment with
    each gap at its 3'-most placement; ``as_fasta``, with gaps moved only as FASTA input
    moves them (``_rotated``)."""
    if first == second:
        return tuple((i, i) for i in range(len(first)))
    return tuple(_three_prime(_raw_columns(first, second), first, second, as_fasta))


@dataclass(frozen=True)
class _MajorShape:
    """How the major reads against rCRS: its bases inserted (``free``), its bases with
    rCRS positions deleted just before them (``slots``), and its bases that differ from
    the rCRS base they align to (``changed``)."""

    free: FrozenSet[int]
    slots: FrozenSet[int]
    changed: FrozenSet[int]

    def keeps(self, columns: Sequence[Column], i: int, j: int) -> bool:
        """Whether a sequence's gap run (columns ``i..j-1`` of its alignment to the
        major, followed by the pair at ``j``) stays: it sits at the major's own gap
        (deleting a base the major inserted, inserting beside one, or where the major
        deletes rCRS positions), or it is an insertion that would move across a base
        that is not rCRS's (FASTA input stores an insertion at its 3'-most placement in
        rCRS: A5b's 961C stops 960.1C)."""
        if columns[i][1] is None:
            return any(c[0] in self.free for c in columns[i:j])
        at = columns[j][0]
        if at is None:
            return False
        return at in self.slots or at in self.free or at in self.changed or at - 1 in self.free


def _major_shape(reference: str, major: str, against_reference: Sequence[Column]) -> _MajorShape:
    free: Set[int] = set()
    slots: Set[int] = set()
    changed: Set[int] = set()
    deleting = False
    for offset, in_major in against_reference:
        if in_major is None:
            deleting = True
            continue
        if offset is None:
            free.add(in_major)
        elif reference[offset] != major[in_major]:
            changed.add(in_major)
        if deleting:
            slots.add(in_major)
        deleting = False
    return _MajorShape(frozenset(free), frozenset(slots), frozenset(changed))


def _against_major(
    major: str, sequence: str, shape: _MajorShape
) -> Tuple[List[Optional[int]], List[List[int]]]:
    """For each base of the major, the sequence's base aligned to it (None: deleted),
    and for each gap before a base of the major (the last: after it), the sequence's
    bases inserted there. A gap is placed at the major's own gap where it can be
    (``_MajorShape.keeps``: the sequence then reads as rCRS there), else 3'-most."""
    at: List[Optional[int]] = [None] * len(major)
    before: List[List[int]] = [[] for _ in range(len(major) + 1)]
    pending: List[int] = []
    columns: Sequence[Column] = [(i, i) for i in range(len(major))]
    if major != sequence:
        leftmost = _five_prime(_raw_columns(major, sequence), major, sequence)
        columns = _three_prime(leftmost, major, sequence, keep=shape.keeps)
    for in_major, in_sequence in columns:
        if in_major is None:
            pending = [*pending, _index(in_sequence)]
        else:
            before[in_major], pending = pending, []
            at[in_major] = in_sequence
    before[len(major)] = pending
    return at, before


@dataclass
class _Reading:
    """A RegionAllele as it is built, walking the region 5' to 3'."""

    sequence: str
    shown: List[Tuple[int, str, int]]
    inserted: Dict[int, List[int]]
    last_offset: int = -1
    last_index: int = -1

    def base(self, offset: int, index: int) -> None:
        self.shown.append((offset, self.sequence[index], index))
        self.last_offset, self.last_index = offset, index

    def deletion(self, offset: int) -> None:
        self.shown.append((offset, DELETED, self.last_index + 1))
        self.last_offset = offset

    def insertion(self, indices: Sequence[int]) -> None:
        if indices:
            self.inserted.setdefault(self.last_offset, []).extend(indices)
            self.last_index = indices[-1]

    def slot(self, deleted: Sequence[int], extra: Sequence[int]) -> None:
        """Reference positions the major deletes, and the sequence's bases inserted
        beside them: the bases fill the positions from the 5' end."""
        for k, offset in enumerate(deleted):
            if k < len(extra):
                self.base(offset, extra[k])
            else:
                self.deletion(offset)
        self.insertion(extra[len(deleted) :])


def read_allele(
    reference: str,
    major: str,
    sequence: str,
    major_columns: Optional[Sequence[Column]] = None,
) -> RegionAllele:
    """``sequence`` read against the region's rCRS bases ``reference`` through the
    region's major sequence (see the module docstring); ``major_columns``: the major's
    alignment to ``reference``, if known (else the aligner's, as FASTA's)."""
    against_reference = (
        tuple(major_columns) if major_columns is not None else align(reference, major, True)
    )
    shape = _major_shape(reference, major, against_reference)
    at, before = _against_major(major, sequence, shape)
    reading = _Reading(sequence, [], {})
    deleted: List[int] = []
    for offset, in_major in against_reference:
        if in_major is None:
            deleted = [*deleted, _index(offset)]
            continue
        reading.slot(deleted, before[in_major])
        deleted = []
        index = at[in_major]
        if offset is None:
            reading.insertion([] if index is None else [index])
        elif index is None:
            reading.deletion(offset)
        else:
            reading.base(offset, index)
    reading.slot(deleted, before[len(major)])
    return RegionAllele(
        shown=tuple(reading.shown),
        inserted=tuple((k, tuple(v)) for k, v in sorted(reading.inserted.items())),
    )
