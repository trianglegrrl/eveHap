"""Where a FASTA record lies on the circular reference, and on which strand (TASKS.md B4).

A record may be the reverse complement of the genome, or start elsewhere on the circle
than position 1 (a rotated genome, or a control-region fragment read across the origin,
16024-16569 then 1-576). Aligned as given, a reverse complement made the aligner fail
(it counted its optimal alignments past 2**63) and a rotated genome gave a wrong call.

Each ANCHOR_LENGTH-base stretch of the record that occurs once in the reference says
where the record's first base would be; the strand with more such anchors is the
record's, and its first anchor gives the start. A record with fewer than MIN_ANCHORS
anchors on both strands (heavily masked, or not mtDNA) is read as given, as before.
"""

from collections import Counter
from functools import lru_cache
from typing import Dict, List, NamedTuple, Tuple

#: Bases in an anchor: long enough that almost every stretch of rCRS occurs once in it
ANCHOR_LENGTH = 20
#: Anchors a strand needs before the record is turned or rotated by it
MIN_ANCHORS = 10
#: Bases of leeway at the origin for indels and overhangs: a record starting within this
#: of position 1, or ending within this past the last position, is not rotated
ORIGIN_SLACK = 50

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


def _anchors(sequence: str, reference: str) -> List[int]:
    """For each anchor of ``sequence`` in record order, the reference index at which the
    record's first base would lie."""
    index = _anchor_index(reference)
    upper = sequence.upper()
    length = len(reference)
    return [
        (index[upper[i : i + ANCHOR_LENGTH]] - i) % length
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
    rotation = _rotation(backward if reverse else forward, len(read), len(reference))
    warnings = (REVERSE_COMPLEMENTED,) * reverse + (ROTATED,) * bool(rotation)
    return Placement(read, rotation, warnings)


def _rotation(starts: List[int], record_length: int, reference_length: int) -> int:
    """Where to start the reference so that the record does not cross its end: the
    record's start, from its first anchor agreeing with most of the others, if the record
    runs past the reference's last position; else 0."""
    common, _ = Counter(starts).most_common(1)[0]
    start = next(s for s in starts if _distance(s, common, reference_length) <= ORIGIN_SLACK)
    if _distance(start, 0, reference_length) <= ORIGIN_SLACK:
        return 0
    if start + record_length <= reference_length + ORIGIN_SLACK:
        return 0
    return start


def _distance(a: int, b: int, length: int) -> int:
    """Distance between two indices on a circle of ``length``."""
    gap = abs(a - b) % length
    return min(gap, length - gap)
