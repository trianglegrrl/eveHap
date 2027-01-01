"""A FASTA record's global alignment to the reference, in pieces (TASKS.md F1).

Aligned whole, a genome took 1.7-5.7 s and about 780 MB for a 1-bp length difference:
Biopython's aligner fills a table of the two lengths' product. The record and the
reference share exact ANCHOR_LENGTH-base stretches (anchors) that occur once in the
reference and recur in the record only a whole genome away; the alignment is cut in the
middle of a long run of them on one diagonal, cuts at least SPLIT_SPACING record bases
apart, and each piece is aligned with the same scoring.

A cut is not proved to lie on an optimal alignment of the whole. Cut at any anchor, it
did not always: near a tandem duplication the chain took an anchor in the duplicated
copy, the pieces scored lower than the whole and read the duplication elsewhere (38 of
2,500 windows with two events within 25 bases of a cut changed a call). Cutting only
inside CUT_RUN anchors in a row on one diagonal, none recurring in the record other than
a whole genome away, left none of those windows (nor 3,000 more, nor 300 with 1.5-5 kb
duplications) aligning otherwise than the whole, and keeps nearly every cut of a genome.
The same trials were run again with cuts 500 bases apart, and 3,000 more with the two
events beside any of a window's cuts: none aligns otherwise than the whole (TASKS.md R18).
On the 70,400-sample simulation and the real FASTA validation sets (6,724 rows) no
call changed from aligning whole, on these sets. A record without anchors (masked base by base) is one piece, as before. A piece larger
than MAX_ALIGNED_CELLS is refused before it is aligned (TASKS.md B5).
"""

from bisect import bisect_left, bisect_right
from collections.abc import Callable
from functools import lru_cache
from itertools import islice
from operator import lt
from typing import Any

from evehap.adapters.fasta_placement import ANCHOR_LENGTH, COMPLETE_GENOME_SLACK, Anchors
from evehap.adapters.fasta_switch import FAST, REFERENCE
from evehap.adapters.region_alleles import MATCH_SCORE, MISMATCH_SCORE, OPEN_GAP_SCORE
from evehap.core.letter_case import upper_case
from evehap.errors import InputError

#: Record bases at least between two cuts. A piece of about this many bases on both
#: sides is a table of about a quarter of a million cells. 1,000 until R18: the aligner's
#: time is the tables' cells, and a piece half as long is a table a quarter the size and
#: more often one with so few mismatches that it is not aligned at all
#: (UNGAPPED_MAX_MISMATCHES). The rule for where a cut may lie is CUT_RUN's, not this
SPLIT_SPACING = 500

#: The largest table (the product of a piece's lengths on the record and the reference)
#: aligned: about 850 MB and 2-5 s. The largest human record that cannot be cut, a genome
#: masked base by base, needs at most 16,637 x 16,569 = 276 million; a record that needed
#: more (a masked genome with 10 kb of N on each side, 2 GB) is refused
MAX_ALIGNED_CELLS = 300_000_000

#: Anchors in a row on one diagonal (CUT_RUN // 2 on each side of it, each the next base
#: of the record and the reference) that a cut lies in the middle of: 140 bases the same.
#: With fewer, a cut beside a tandem duplication could fall in the duplicated copy
CUT_RUN = 121

#: Copies of the genome a record may hold one after another (a genome written twice or
#: three times, as some circular assemblers write it) whose 20-mers recur in it and are
#: still anchors: a recurrence a whole number of genomes away, within
#: COMPLETE_GENOME_SLACK. Any other recurrence (a tandem duplication's copy, of any
#: length) stops the stretch being an anchor
GENOME_COPIES = 3

#: The most mismatches at which two pieces of one length, no end free, have one best
#: alignment, the one with no gap, and are not handed to the aligner (TASKS.md R6). With no
#: gap, L bases with m mismatches score MATCH * (L - m) + MISMATCH * m. Any other alignment
#: has a gap in each piece: at most L - 1 aligned pairs and two gap openings, so at most
#: MATCH * (L - 1) + 2 * OPEN_GAP. No gap is strictly better while
#: m * (MATCH - MISMATCH) < MATCH - 2 * OPEN_GAP: 3m < 22, so 7
UNGAPPED_MAX_MISMATCHES = (MATCH_SCORE - 2 * OPEN_GAP_SCORE - 1) // (MATCH_SCORE - MISMATCH_SCORE)

#: Which of the reference's ends are free (not penalised when left unaligned)
NO_FREE_ENDS = "none"
FREE_LEFT_END = "left"
FREE_RIGHT_END = "right"
FREE_ENDS = "both"

#: What the placement found of a record (``fasta_placement.Placed``): its anchors on the
#: circular reference as written, and the index the reference handed here starts at
Found = tuple[Anchors, int]


def align(
    aligner_for: Callable[[str], Any],
    ref: str,
    sample: str,
    fragment: bool,
    engine: str = FAST,
    found: Found | None = None,
) -> tuple[str, str]:
    """``ref`` and ``sample`` aligned end to end (for a ``fragment``, the reference's
    ends free), with "-" for gaps, joined from the pieces between ``cuts``. Each piece
    is aligned by ``aligner_for(ends)``, the aligner with those of the reference's ends
    free: the first piece of a fragment its left end, the last its right. ``engine`` is
    the reader that finds the chain, ``found`` what the placement found of the record
    (``anchor_chain``).

    Raises:
        InputError: If a piece is larger than MAX_ALIGNED_CELLS (checked before any
            piece is aligned)
    """
    points = [(0, 0)] + cuts(ref, sample, engine, found) + [(len(sample), len(ref))]
    _check_pieces(points)
    aligned_ref: list[str] = []
    aligned_sample: list[str] = []
    for piece, ((s0, r0), (s1, r1)) in enumerate(zip(points, points[1:], strict=False)):
        ends = _free_ends(fragment, first=piece == 0, last=piece == len(points) - 2)
        piece_ref, piece_sample = ref[r0:r1], sample[s0:s1]
        if not (ends == NO_FREE_ENDS and _has_one_ungapped_optimum(piece_ref, piece_sample)):
            piece_ref, piece_sample = _align_piece(aligner_for(ends), piece_ref, piece_sample)
        aligned_ref.append(piece_ref)
        aligned_sample.append(piece_sample)
    return "".join(aligned_ref), "".join(aligned_sample)


def _has_one_ungapped_optimum(ref: str, sample: str) -> bool:
    """Whether two pieces with no free end are best aligned base to base and in no other
    way: one length, and no more than UNGAPPED_MAX_MISMATCHES mismatches, counted as the
    aligner counts them (any two different characters, whatever their case)."""
    if len(ref) != len(sample) or not ref:
        return False
    upper_ref, upper_sample = ref.upper(), upper_case(sample)
    if upper_ref == upper_sample:
        return True
    mismatches = sum(a != b for a, b in zip(upper_ref, upper_sample, strict=True))
    return mismatches <= UNGAPPED_MAX_MISMATCHES


def _check_pieces(points: list[tuple[int, int]]) -> None:
    """Refuse an alignment with a piece larger than MAX_ALIGNED_CELLS between two of
    ``points`` (sample, reference): the record's whole length if it has no cut."""
    for (s0, r0), (s1, r1) in zip(points, points[1:], strict=False):
        cells = (s1 - s0) * (r1 - r0)
        if cells <= MAX_ALIGNED_CELLS:
            continue
        if len(points) == 2:
            what = (
                f"it has no run of exact {ANCHOR_LENGTH}-base matches to the reference to "
                f"cut its alignment at, and aligning its {s1 - s0:,} bases whole"
            )
        else:
            what = (
                f"aligning the {s1 - s0:,} of its bases between two cuts (runs of exact "
                f"{ANCHOR_LENGTH}-base matches to the reference)"
            )
        raise InputError(
            f"too costly to align: {what} to the reference's {r1 - r0:,} bases there "
            f"takes a table of {cells:,} cells, more than {MAX_ALIGNED_CELLS:,} (a genome "
            "masked base by base, the longest record that cannot be cut, needs at most "
            "276 million); give a VCF of the calls instead, or a shorter sequence"
        )


def _free_ends(fragment: bool, first: bool, last: bool) -> str:
    """The reference ends free for a piece: none for a complete genome; for a fragment,
    the ends of the whole that the piece holds."""
    if not fragment or not (first or last):
        return NO_FREE_ENDS
    if first and last:
        return FREE_ENDS
    return FREE_LEFT_END if first else FREE_RIGHT_END


def cuts(
    ref: str, sample: str, engine: str = FAST, found: Found | None = None
) -> list[tuple[int, int]]:
    """The (sample, reference) indices the alignment is cut at, in order: the middle of
    an anchor of the longest chain (anchors in order on both sequences) at the centre of
    CUT_RUN chain anchors in a row on its diagonal, at least SPLIT_SPACING sample bases
    after the last cut and before the sample's end. The fast reader knows such a run by
    its two ends (``_cuts_by_ends``)."""
    chain = anchor_chain(ref, sample, engine, found)
    if engine == REFERENCE:
        return _cuts_by_lookup(chain, len(sample))
    return _cuts_by_ends(chain, len(sample))


def _cuts_by_lookup(chain: Anchors, sample_length: int) -> list[tuple[int, int]]:
    """``cuts`` of a chain, each anchor of a run looked up."""
    linked = set(chain)
    side = CUT_RUN // 2
    found: list[tuple[int, int]] = []
    middle = ANCHOR_LENGTH // 2
    last = 0
    for i, r in chain:
        if i + middle - last < SPLIT_SPACING:
            continue
        if sample_length - (i + middle) < SPLIT_SPACING:
            break
        if all((i + t, r + t) in linked for t in range(-side, side + 1)):
            found.append((i + middle, r + middle))
            last = i + middle
    return found


def _cuts_by_ends(chain: Anchors, sample_length: int) -> list[tuple[int, int]]:
    """What ``_cuts_by_lookup`` gives. A chain rises from each anchor to the next by at
    least one in the sample and in the reference, so the anchor 60 places on is at least
    60 further in both, and exactly 60 in both only if the 59 between rise by one each:
    the run is there if the anchors 60 places before and after are 60 bases away. The
    anchors too near the last cut are stepped over, not each looked at."""
    side, middle = CUT_RUN // 2, ANCHOR_LENGTH // 2
    found: list[tuple[int, int]] = []
    place, last = side, 0
    while True:
        # the first anchor at least SPLIT_SPACING after the last cut (no index is below 0)
        place = max(place, bisect_left(chain, (last + SPLIT_SPACING - middle, -1)))
        if place >= len(chain) - side:
            return found
        i, r = chain[place]
        if sample_length - (i + middle) < SPLIT_SPACING:
            return found
        before, after = (i - side, r - side), (i + side, r + side)
        if chain[place - side] == before and chain[place + side] == after:
            found.append((i + middle, r + middle))
            last = i + middle
        place += 1


def anchor_chain(
    ref: str, sample: str, engine: str = FAST, found: Found | None = None
) -> list[tuple[int, int]]:
    """The longest chain of anchors (sample index, reference index) in order on both
    sequences (``_anchors``). The fast reader (``fasta_switch``) finds the same anchors
    without a list for every stretch (``_lone_anchors``), or takes them from those the
    placement ``found`` (``_placed_anchors``), and does not search for the chain where
    every anchor is on it (``_chain``)."""
    if engine == REFERENCE:
        return _longest_chain(_anchors(ref.upper(), upper_case(sample)))
    if found is not None:
        return _chain(_placed_anchors(found[0], found[1], len(ref)))
    return _chain(_lone_anchors(ref.upper(), upper_case(sample)))


def _placed_anchors(anchors: Anchors, rotation: int, genome: int) -> Anchors:
    """What ``_lone_anchors`` gives for a record against the reference started at
    ``rotation``, from the record's ``anchors`` on the circular reference as written,
    where every stretch of that circle occurs once (``fasta_placement.stretches_sound``).
    The rotated text's stretches are then the circle's that do not run over the text's
    end, each once; so those of the record's anchors that lie within the text are the
    stretches of it found in the reference, and what is left is to drop the copies."""
    if rotation:
        anchors = [(i, (r - rotation) % genome) for i, r in anchors]
    last = genome - ANCHOR_LENGTH
    refs = [r for _, r in anchors]
    if all(map(lt, refs, islice(refs, 1, None))):  # they rise: no copy, and the end is last
        return anchors[: bisect_right(refs, last)]
    return _without_copies([(i, r) for i, r in anchors if r <= last], genome)


@lru_cache(maxsize=4)
def _unique_stretches(ref: str) -> dict[str, int]:
    """Each ANCHOR_LENGTH-base stretch that occurs once in the linear ``ref``, and its
    0-based start."""
    starts: dict[str, list[int]] = {}
    for start in range(len(ref) - ANCHOR_LENGTH + 1):
        starts.setdefault(ref[start : start + ANCHOR_LENGTH], []).append(start)
    return {kmer: found[0] for kmer, found in starts.items() if len(found) == 1}


def _anchors(ref: str, sample: str) -> list[tuple[int, int]]:
    """Each (sample index, reference index) of a stretch of ``sample`` that occurs once
    in ``ref`` and recurs in ``sample`` only a whole number of reference lengths away
    (``_alone``), in sample order."""
    index = _unique_stretches(ref)
    stretches = [sample[i : i + ANCHOR_LENGTH] for i in range(len(sample) - ANCHOR_LENGTH + 1)]
    starts: dict[str, list[int]] = {}
    for i, kmer in enumerate(stretches):
        if kmer in index:
            starts.setdefault(kmer, []).append(i)
    return [
        (i, index[kmer])
        for i, kmer in enumerate(stretches)
        if kmer in index and _alone(starts[kmer], i, len(ref))
    ]


def _lone_anchors(ref: str, sample: str) -> list[tuple[int, int]]:
    """What ``_anchors`` gives. A stretch that occurs once in ``ref`` is known by its
    reference index, so the stretches of ``sample`` found in ``ref`` recur in ``sample``
    only if two of them have one reference index. Where none does, each is the only start
    of its stretch, which ``_alone`` passes, and all are anchors."""
    index = _unique_stretches(ref)
    stretches = [sample[i : i + ANCHOR_LENGTH] for i in range(len(sample) - ANCHOR_LENGTH + 1)]
    found = [(i, r) for i, r in enumerate(map(index.get, stretches)) if r is not None]
    if len({r for _, r in found}) == len(found):
        return found
    return _without_copies(found, len(ref))


def _without_copies(found: list[tuple[int, int]], genome: int) -> list[tuple[int, int]]:
    """Those of ``found`` (sample index, reference index) whose stretch recurs in the
    sample only a whole number of genomes away (``_alone``), in sample order."""
    starts: dict[int, list[int]] = {}
    for i, r in found:
        starts.setdefault(r, []).append(i)
    return [(i, r) for i, r in found if _alone(starts[r], i, genome)]


def _alone(starts: list[int], i: int, genome: int) -> bool:
    """Whether every start of ``starts`` but ``i`` lies a whole number of genomes (1 to
    GENOME_COPIES - 1, within COMPLETE_GENOME_SLACK) from it: a copy of the genome, not
    of a duplication."""
    return all(
        start == i
        or any(
            abs(abs(start - i) - copies * genome) <= COMPLETE_GENOME_SLACK
            for copies in range(1, GENOME_COPIES)
        )
        for start in starts
    )


def _chain(anchors: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """What ``_longest_chain`` gives. Where the reference indices of ``anchors`` already
    rise from each to the next, the longest run that rises is all of them and there is no
    other of that length, so it is not searched for."""
    refs = [r for _, r in anchors]
    if all(map(lt, refs, islice(refs, 1, None))):
        return anchors
    return _longest_chain(anchors)


def _longest_chain(anchors: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """The longest run of ``anchors`` (in sample order) whose reference indices rise."""
    tails: list[int] = []  # reference index ending the best chain of each length
    tail_at: list[int] = []  # the anchor ending it
    before: list[int] = []  # each anchor's predecessor in its chain, -1 for none
    for k, (_, r) in enumerate(anchors):
        length = bisect_left(tails, r)
        if length == len(tails):
            tails.append(r)
            tail_at.append(k)
        else:
            tails[length] = r
            tail_at[length] = k
        before.append(tail_at[length - 1] if length else -1)
    chain: list[tuple[int, int]] = []
    k = tail_at[-1] if tail_at else -1
    while k >= 0:
        chain.append(anchors[k])
        k = before[k]
    return chain[::-1]


def _align_piece(aligner: Any, ref: str, sample: str) -> tuple[str, str]:
    """The first optimal alignment of ``sample`` to ``ref``, with "-" for gaps. Not
    len(alignments): that counts every optimal alignment, and raised OverflowError past
    2**63 for a reverse complement (B4)."""
    if not ref or not sample:
        return ref + "-" * len(sample), "-" * len(ref) + sample
    best = next(iter(aligner.align(ref.upper(), upper_case(sample))), None)
    if best is None:
        raise ValueError("Failed to align sequences")
    aligned_ref: list[str] = []
    aligned_sample: list[str] = []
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
