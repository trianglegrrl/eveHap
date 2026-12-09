"""A FASTA record's global alignment to the reference, in pieces (TASKS.md F1).

Aligned whole, a genome took 1.7-5.7 s and about 780 MB for a 1-bp length difference:
Biopython's aligner fills a table of the two lengths' product. The record and the
reference share exact ANCHOR_LENGTH-base stretches that occur once in the reference
(``fasta_placement``'s anchors); the alignment is cut in the middle of anchors at least
SPLIT_SPACING record bases apart, and each piece is aligned with the same scoring. An
optimal alignment runs through an exact unique 20-base match, so the pieces join into the
alignment the whole would give: on the 70,400-sample simulation and the real FASTA
validation sets no call changed. A record without anchors (masked base by base) is one
piece, as before. A piece larger than MAX_ALIGNED_CELLS is refused before it is aligned
(TASKS.md B5).
"""

from bisect import bisect_left
from functools import lru_cache
from typing import Any, Callable, Dict, List, Tuple

from evehap.adapters.fasta_placement import ANCHOR_LENGTH
from evehap.errors import InputError

#: Record bases at least between two cuts. A piece of about this many bases on both
#: sides is a table of about a million cells: a genome is aligned in about 0.1 s
SPLIT_SPACING = 1000

#: The largest table (the product of a piece's lengths on the record and the reference)
#: aligned: about 850 MB and 2-5 s. The largest human record that cannot be cut, a genome
#: masked base by base, needs at most 16,637 x 16,569 = 276 million; a record that needed
#: more (a masked genome with 10 kb of N on each side, 2 GB) is refused
MAX_ALIGNED_CELLS = 300_000_000

#: Which of the reference's ends are free (not penalised when left unaligned)
NO_FREE_ENDS = "none"
FREE_LEFT_END = "left"
FREE_RIGHT_END = "right"
FREE_ENDS = "both"


def align(
    aligner_for: Callable[[str], Any], ref: str, sample: str, fragment: bool
) -> Tuple[str, str]:
    """``ref`` and ``sample`` aligned end to end (for a ``fragment``, the reference's
    ends free), with "-" for gaps, joined from the pieces between ``cuts``. Each piece
    is aligned by ``aligner_for(ends)``, the aligner with those of the reference's ends
    free: the first piece of a fragment its left end, the last its right.

    Raises:
        InputError: If a piece is larger than MAX_ALIGNED_CELLS (checked before any
            piece is aligned)
    """
    points = [(0, 0)] + cuts(ref, sample) + [(len(sample), len(ref))]
    _check_pieces(points)
    aligned_ref: List[str] = []
    aligned_sample: List[str] = []
    for piece, ((s0, r0), (s1, r1)) in enumerate(zip(points, points[1:], strict=False)):
        ends = _free_ends(fragment, first=piece == 0, last=piece == len(points) - 2)
        piece_ref, piece_sample = _align_piece(aligner_for(ends), ref[r0:r1], sample[s0:s1])
        aligned_ref.append(piece_ref)
        aligned_sample.append(piece_sample)
    return "".join(aligned_ref), "".join(aligned_sample)


def _check_pieces(points: List[Tuple[int, int]]) -> None:
    """Refuse an alignment with a piece larger than MAX_ALIGNED_CELLS between two of
    ``points`` (sample, reference)."""
    for (s0, r0), (s1, r1) in zip(points, points[1:], strict=False):
        if (s1 - s0) * (r1 - r0) > MAX_ALIGNED_CELLS:
            raise InputError(
                f"too costly to align: {s1 - s0:,} of its bases lie between exact "
                f"{ANCHOR_LENGTH}-base matches to the reference, and aligning them to its "
                f"{r1 - r0:,} bases there takes a table of {(s1 - s0) * (r1 - r0):,} cells, "
                f"more than {MAX_ALIGNED_CELLS:,} (a genome masked base by base needs "
                "at most 276 million; Ns at its ends count)"
            )


def _free_ends(fragment: bool, first: bool, last: bool) -> str:
    """The reference ends free for a piece: none for a complete genome; for a fragment,
    the ends of the whole that the piece holds."""
    if not fragment or not (first or last):
        return NO_FREE_ENDS
    if first and last:
        return FREE_ENDS
    return FREE_LEFT_END if first else FREE_RIGHT_END


def cuts(ref: str, sample: str) -> List[Tuple[int, int]]:
    """The (sample, reference) indices the alignment is cut at, in order: the middle of
    an anchor at least SPLIT_SPACING sample bases after the last cut, taken from the
    longest chain of anchors in order on both sequences, and only where the anchor is
    followed by another on the same diagonal (21 or more bases in a row the same)."""
    chain = _longest_chain(_anchors(ref.upper(), sample.upper()))
    following = set(chain)
    found: List[Tuple[int, int]] = []
    middle = ANCHOR_LENGTH // 2
    last = 0
    for i, r in chain:
        if (i + 1, r + 1) not in following or i + middle - last < SPLIT_SPACING:
            continue
        if len(sample) - (i + middle) < SPLIT_SPACING:
            break
        found.append((i + middle, r + middle))
        last = i + middle
    return found


@lru_cache(maxsize=4)
def _unique_stretches(ref: str) -> Dict[str, int]:
    """Each ANCHOR_LENGTH-base stretch that occurs once in the linear ``ref``, and its
    0-based start."""
    starts: Dict[str, List[int]] = {}
    for start in range(len(ref) - ANCHOR_LENGTH + 1):
        starts.setdefault(ref[start : start + ANCHOR_LENGTH], []).append(start)
    return {kmer: found[0] for kmer, found in starts.items() if len(found) == 1}


def _anchors(ref: str, sample: str) -> List[Tuple[int, int]]:
    """Each (sample index, reference index) of a stretch of ``sample`` that occurs once
    in ``ref``, in sample order."""
    index = _unique_stretches(ref)
    found = []
    for i in range(len(sample) - ANCHOR_LENGTH + 1):
        r = index.get(sample[i : i + ANCHOR_LENGTH])
        if r is not None:
            found.append((i, r))
    return found


def _longest_chain(anchors: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """The longest run of ``anchors`` (in sample order) whose reference indices rise."""
    tails: List[int] = []  # reference index ending the best chain of each length
    tail_at: List[int] = []  # the anchor ending it
    before: List[int] = []  # each anchor's predecessor in its chain, -1 for none
    for k, (_, r) in enumerate(anchors):
        length = bisect_left(tails, r)
        if length == len(tails):
            tails.append(r)
            tail_at.append(k)
        else:
            tails[length] = r
            tail_at[length] = k
        before.append(tail_at[length - 1] if length else -1)
    chain: List[Tuple[int, int]] = []
    k = tail_at[-1] if tail_at else -1
    while k >= 0:
        chain.append(anchors[k])
        k = before[k]
    return chain[::-1]


def _align_piece(aligner: Any, ref: str, sample: str) -> Tuple[str, str]:
    """The first optimal alignment of ``sample`` to ``ref``, with "-" for gaps. Not
    len(alignments): that counts every optimal alignment, and raised OverflowError past
    2**63 for a reverse complement (B4)."""
    if not ref or not sample:
        return ref + "-" * len(sample), "-" * len(ref) + sample
    best = next(iter(aligner.align(ref.upper(), sample.upper())), None)
    if best is None:
        raise ValueError("Failed to align sequences")
    aligned_ref: List[str] = []
    aligned_sample: List[str] = []
    ref_pos = sample_pos = 0
    for (ref_start, ref_end), (sample_start, sample_end) in zip(
        best.aligned[0], best.aligned[1], strict=True
    ):
        # reference bases before the block are deleted, then sample bases inserted
        aligned_ref.append(ref[ref_pos:ref_start] + "-" * (sample_start - sample_pos))
        aligned_sample.append("-" * (ref_start - ref_pos) + sample[sample_pos:sample_start])
        aligned_ref.append(ref[ref_start:ref_end])
        aligned_sample.append(sample[sample_start:sample_end])
        ref_pos, sample_pos = ref_end, sample_end
    aligned_ref.append(ref[ref_pos:] + "-" * (len(sample) - sample_pos))
    aligned_sample.append("-" * (len(ref) - ref_pos) + sample[sample_pos:])
    return "".join(aligned_ref), "".join(aligned_sample)
