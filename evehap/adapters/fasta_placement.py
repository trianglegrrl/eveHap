"""Where a FASTA record lies on the circular reference, and on which strand (TASKS.md B4).

A record may be the reverse complement of the genome, or start elsewhere on the circle
than position 1 (a rotated genome, or a control-region fragment read across the origin,
16024-16569 then 1-576). Aligned as given, a reverse complement made the aligner fail
(it counted its optimal alignments past 2**63) and a rotated genome gave a wrong call.

Each ANCHOR_LENGTH-base stretch of the record that occurs once in the reference says
where the record's first base would be; the strand with more such anchors is the
record's, and its first anchor gives the start. The record is rotated when its anchors
show that it runs across the origin, however close to it it starts. A record with fewer
than MIN_ANCHORS anchors on both strands (heavily masked, or not mtDNA) is read as given,
as before.
"""

from collections import Counter
from functools import lru_cache
from typing import Dict, List, NamedTuple, Tuple

#: Bases in an anchor: long enough that almost every stretch of rCRS occurs once in it
ANCHOR_LENGTH = 20
#: Anchors a strand needs before the record is turned or rotated by it
MIN_ANCHORS = 10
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
    if max(len(forward), len(backward)) < MIN_ANCHORS:
        return Placement(sequence, 0, ())
    reverse = len(backward) > len(forward)
    read = turned if reverse else sequence
    rotation = _rotation(backward if reverse else forward, len(reference))
    warnings = (REVERSE_COMPLEMENTED,) * reverse + (ROTATED,) * bool(rotation)
    return Placement(read, rotation, warnings)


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
