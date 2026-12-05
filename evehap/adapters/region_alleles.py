"""How a sequence the reads show across an indel region reads against rCRS (TASKS.md A21).

Reads of one molecule show one sequence across a region (from the base before the
region's first indel placement to the base after its last), whatever their CIGARs say:
an aligner writes an indel in a repeat at any of its equivalent placements. So each
distinct sequence is read once, in one canonical way, and reads with the same sequence
are the same allele.

The commonest sequence (the major) is aligned to rCRS, and every other sequence to the
major. Both alignments put each gap at its 3'-most placement in the sequence itself
(the placement FASTA and VCF input reach, ``evehap.adapters.deletions``), and the
alignment to rCRS is composed with the alignment to the major. A sequence that differs
from the major only by a run one base shorter is thus read as deleting the run's last
base, beside the major's own bases: it agrees with the major everywhere else, even when
the major carries a substitution inside the run (``16189C`` in a run of ten Cs).

Bases a sequence has where the major deletes reference positions fill those positions
from the 5' end (what is left over is inserted after them, or the rest deleted at their
3' end), so a sequence without the major's deletion shows the reference bases there.
"""

from dataclasses import dataclass
from functools import lru_cache
from typing import Any, Dict, List, Optional, Sequence, Tuple

#: Alignment scores, as for FASTA input (``FASTAAdapter._get_aligner``)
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
    columns: Sequence[Column], i: int, j: int, first: str, second: str
) -> Optional[List[Column]]:
    """Columns ``i..j`` with the gap run ``i..j-1`` moved one column 3' across the pair
    at ``j``, if the second sequence's base there equals the run's first base (the
    same sequences, no more mismatches); None otherwise."""
    pair_first, pair_second = columns[j]
    assert pair_first is not None and pair_second is not None
    run_first, run_second = columns[i]
    if run_second is None:  # the second sequence deletes first[run_first..]
        assert run_first is not None
        if second[pair_second] != first[run_first]:
            return None
        deleted: List[Column] = [(c[0], None) for c in columns[i + 1 : j]]
        return [(run_first, pair_second), *deleted, (pair_first, None)]
    if second[pair_second] != second[run_second]:
        return None
    inserted: List[Column] = [(None, c[1]) for c in columns[i + 1 : j]]
    return [(pair_first, run_second), *inserted, (None, pair_second)]


def _three_prime(columns: Sequence[Column], first: str, second: str) -> List[Column]:
    """The alignment with each gap run moved 3' as far as it goes (``_rotated``)."""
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
        moved = _rotated(out, i, j, first, second) if j < len(out) and _is_pair(out[j]) else None
        if moved is None:
            i = j
        else:
            out[i : j + 1] = moved
            i += 1
    return out


def align(first: str, second: str) -> Tuple[Column, ...]:
    """The canonical alignment of ``second`` to ``first``: a best global alignment with
    each gap at its 3'-most placement."""
    if first == second:
        return tuple((i, i) for i in range(len(first)))
    return tuple(_three_prime(_raw_columns(first, second), first, second))


def _against_major(major: str, sequence: str) -> Tuple[List[Optional[int]], List[List[int]]]:
    """For each base of the major, the sequence's base aligned to it (None: deleted),
    and for each gap before a base of the major (the last: after it), the sequence's
    bases inserted there."""
    at: List[Optional[int]] = [None] * len(major)
    before: List[List[int]] = [[] for _ in range(len(major) + 1)]
    pending: List[int] = []
    for in_major, in_sequence in align(major, sequence):
        if in_major is None:
            assert in_sequence is not None
            pending = [*pending, in_sequence]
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


def read_allele(reference: str, major: str, sequence: str) -> RegionAllele:
    """``sequence`` read against the region's rCRS bases ``reference`` through the
    region's major sequence (see the module docstring)."""
    at, before = _against_major(major, sequence)
    reading = _Reading(sequence, [], {})
    deleted: List[int] = []
    for offset, in_major in align(reference, major):
        if in_major is None:
            assert offset is not None
            deleted = [*deleted, offset]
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
