"""Where a FASTA record lies on the circular reference, and on which strand (TASKS.md B4).

A record may be the reverse complement of the genome, or start elsewhere on the circle
than position 1 (a rotated genome, or a control-region fragment read across the origin,
16024-16569 then 1-576). Aligned as given, a reverse complement made the aligner fail
(it counted its optimal alignments past 2**63) and a rotated genome gave a wrong call.

Each ANCHOR_LENGTH-base stretch of the record that occurs once in the reference says
where the record's first base would be; the strand with more such anchors is the
record's, and its first anchor gives the start. The record is rotated when its anchors
show that it runs across the origin, however close to it it starts. A record with fewer
than MIN_ANCHORS anchors on both strands is refused as not human mtDNA if it has at least
NOT_MITOCHONDRIAL_WINDOWS stretches free of N and ambiguity codes; one with fewer (short
or heavily masked) is read as given.
"""

from collections import Counter
from functools import lru_cache
from typing import Dict, List, NamedTuple, Tuple

#: Bases in an anchor. Every 16-base stretch of rCRS already occurs once in it (at 12
#: bases, 58 do not); 20 leaves room, and a 20-base stretch of random DNA matches one by
#: chance with probability 16,569 / 4**20 = 1.5e-8, so a random genome has none
ANCHOR_LENGTH = 20
#: Anchors a strand needs before the record is turned or rotated by it: with chance
#: anchors that rare, 10 is little more than an error-free 29-base stretch. A record
#: with fewer, too short or too masked to hold them, is read as given
MIN_ANCHORS = 10
#: ANCHOR_LENGTH-base stretches of A, C, G and T a record needs before too few anchors
#: mean it is not human mtDNA. Most stretches of a human record are anchors: at least
#: 89% for every genome of both trees (L0f2b fewest), 63% over 300 bp of L0's HVS-I; so
#: 100 stretches with fewer than MIN_ANCHORS anchors are not human. Random DNA,
#: reversed rCRS and rCRS with 40% of its bases substituted have none; rCRS with 25%
#: substituted still has 35-66, and is read as given
NOT_MITOCHONDRIAL_WINDOWS = 100
#: Bases of leeway for indels between anchors: an anchor whose start is within this of
#: the most common start agrees with it. The indels between a record's first anchor and
#: most of the others sum to far less: the largest common one, 8281-8289d, is 9 bases,
#: and the control-region C-tract length variants a few more
INDEL_SLACK = 50

#: Warning code: the record was the reverse complement of the genome, and was read turned
REVERSE_COMPLEMENTED = "REVERSE_COMPLEMENTED"
#: Warning code: the record started elsewhere than position 1 and was read around the origin
ROTATED = "ROTATED"

_COMPLEMENT = str.maketrans("ACGTUNRYKMSWBDHVacgtunrykmswbdhv", "TGCAANYRMKSWVHDBtgcaanyrmkswvhdb")


class Placement(NamedTuple):
    """A record as it is read: on the reference's strand, starting at reference index
    ``rotation`` (0-based), and the warning codes saying what was done to it."""

    sequence: str
    rotation: int
    warnings: Tuple[str, ...]


def reverse_complement(sequence: str) -> str:
    """The reverse complement, IUPAC codes included; other characters kept as they are."""
    return sequence.translate(_COMPLEMENT)[::-1]


@lru_cache(maxsize=4)
def _anchor_index(reference: str) -> Dict[str, int]:
    """Each ANCHOR_LENGTH-base stretch occurring once on the circular ``reference``, and
    its 0-based start."""
    circular = reference.upper() + reference[: ANCHOR_LENGTH - 1].upper()
    starts: Dict[str, List[int]] = {}
    for start in range(len(reference)):
        starts.setdefault(circular[start : start + ANCHOR_LENGTH], []).append(start)
    return {kmer: found[0] for kmer, found in starts.items() if len(found) == 1}


def _anchors(sequence: str, reference: str) -> List[Tuple[int, int]]:
    """For each anchor of ``sequence`` in record order, its index in the record and in
    the reference."""
    index = _anchor_index(reference)
    upper = sequence.upper()
    return [
        (i, index[upper[i : i + ANCHOR_LENGTH]])
        for i in range(len(upper) - ANCHOR_LENGTH + 1)
        if upper[i : i + ANCHOR_LENGTH] in index
    ]


def place(sequence: str, reference: str) -> Placement:
    """How to read ``sequence`` against the circular ``reference``: as given, turned to
    the reference's strand, and/or rotated so that it is read around the origin."""
    forward = _anchors(sequence, reference)
    turned = reverse_complement(sequence)
    backward = _anchors(turned, reference)
    anchors = max(len(forward), len(backward))
    if anchors < MIN_ANCHORS:
        _refuse_if_not_mitochondrial(sequence, anchors)
        return Placement(sequence, 0, ())
    reverse = len(backward) > len(forward)
    read = turned if reverse else sequence
    rotation = _rotation(backward if reverse else forward, len(reference))
    warnings = (REVERSE_COMPLEMENTED,) * reverse + (ROTATED,) * bool(rotation)
    return Placement(read, rotation, warnings)


def _refuse_if_not_mitochondrial(sequence: str, anchors: int) -> None:
    """Raise ValueError if ``sequence`` has NOT_MITOCHONDRIAL_WINDOWS clean stretches
    but only ``anchors`` (fewer than MIN_ANCHORS) of them occur in the reference."""
    windows = _clean_windows(sequence)
    if windows >= NOT_MITOCHONDRIAL_WINDOWS:
        raise ValueError(
            f"does not look like human mtDNA: {anchors} of its {windows:,} "
            f"{ANCHOR_LENGTH}-base stretches occur once in the reference on either strand "
            f"(at least {MIN_ANCHORS} needed; a human sequence has most of them)"
        )


def _clean_windows(sequence: str) -> int:
    """How many ANCHOR_LENGTH-base stretches of ``sequence`` hold only A, C, G and T."""
    windows = run = 0
    for base in sequence.upper():
        run = run + 1 if base in "ACGT" else 0
        windows += run >= ANCHOR_LENGTH
    return windows


def _rotation(anchors: List[Tuple[int, int]], reference_length: int) -> int:
    """Where to start the reference so that the record does not cross its end: the
    record's start, from its first anchor agreeing with most of the others, if those
    anchors run across the origin; else 0."""
    starts = [(ref - i) % reference_length for i, ref in anchors]
    common, _ = Counter(starts).most_common(1)[0]
    agreeing = [
        (start, ref)
        for start, (_, ref) in zip(starts, anchors, strict=True)
        if _distance(start, common, reference_length) <= INDEL_SLACK
    ]
    if not _crosses_origin([ref for _, ref in agreeing], reference_length):
        return 0
    return agreeing[0][0]


def _crosses_origin(positions: List[int], reference_length: int) -> bool:
    """Whether anchors at these reference indices, in record order, run across the
    origin: one spans it, or one lies far before the one ahead of it in the record. Two
    agreeing anchors fall back by at most twice INDEL_SLACK (a short duplication) unless
    the record crosses the origin between them; then they fall back by most of the
    genome, so half of it tells the two apart."""
    spans = any(ref + ANCHOR_LENGTH > reference_length for ref in positions)
    fall = reference_length // 2
    return spans or any(b < a - fall for a, b in zip(positions, positions[1:], strict=False))


def _distance(a: int, b: int, length: int) -> int:
    """Distance between two indices on a circle of ``length``."""
    gap = abs(a - b) % length
    return min(gap, length - gap)
