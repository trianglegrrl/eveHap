"""Insertions and deletions read from the reads of a BAM/CRAM (TASKS.md A21).

An aligner writes an indel in a repeat at one of several equivalent places (BWA: its 5'
end; PhyloTree: its 3' end), and a read that starts or ends inside the repeat cannot tell
how long the repeat is. So wherever a read carries an insertion or deletion, the region
the event may be written in (its footprint, from its 5'-most to its 3'-most placement on
rCRS, and one position either side) is counted again from the reads that span all of it,
and only from them: a read that does not span it says nothing there, neither its bases
nor the absence of an insertion.

A spanning read gives each position in the region a base or a deletion (``-``, counted as
a fifth allele beside A, C, G, T and called by the same majority rule and depth floor as
bases, ``evehap.adapters.consensus``), and each insertion anchor in the region the bases
it inserts there, ``""`` for none, every insertion moved to its 3'-most placement as
``AlleleProfile.add_insertion`` stores it.

What filters apply: the read filters of the bases (flags and mapping quality); base
quality for each base and for every inserted base (a deletion has no quality); with the
read-end filter, a deletion or insertion within ``read_end_length`` bases of a read end;
with the damage filter, an inserted base it would mask. A filtered base is not counted; a
filtered insertion takes the read out of the vote at its anchor.
"""

from collections import Counter
from dataclasses import dataclass, field
from typing import (
    TYPE_CHECKING,
    Callable,
    Dict,
    FrozenSet,
    Iterable,
    List,
    Mapping,
    Optional,
    Set,
    Tuple,
)

import pysam

from evehap.adapters.consensus import major_base
from evehap.core.indels import deletion_footprint, insertion_footprint, right_align_insertion
from evehap.core.roots import rcrs_sequence

if TYPE_CHECKING:
    from evehap.core.damage import DamageFilter

#: Alleles counted per position: the four bases and a deletion
ALLELES = "ACGT-"
DELETION = ALLELES.index("-")
#: Placeholder distance for an allele no read showed
NO_READ = 1 << 30
# CIGAR operations (SAM specification)
_MATCH_OPS = frozenset({0, 7, 8})  # M, =, X
_INS, _DEL, _REF_SKIP, _SOFT_CLIP = 1, 2, 3, 4
_INDEL_OPS = frozenset({_INS, _DEL})


@dataclass(frozen=True)
class ReadFilters:
    """What a read and its bases must pass to be counted (as for the bases)."""

    is_vote: Callable[[pysam.AlignedSegment], bool]
    min_base_quality: int
    read_end_length: Optional[int] = None
    damage_filter: Optional["DamageFilter"] = None


@dataclass(frozen=True)
class _Walk:
    """A read's alignment: (0-based reference position, query index) of each aligned
    base and deleted position (the query index of the base after the deletion), and
    (0-based anchor, first query index, end query index) of each insertion. ``plain``
    is False if an insertion or deletion is not between two aligned bases."""

    bases: Tuple[Tuple[int, int], ...]
    deletions: Tuple[Tuple[int, int], ...]
    insertions: Tuple[Tuple[int, int, int], ...]
    plain: bool


@dataclass
class IndelCounts:
    """Counts of the regions around indels, built by ``count_indel_regions``.

    ``counts`` and ``end_distances`` hold, for each 0-based position in a region, reads
    per allele of ALLELES and the fewest bases to a read end per allele. ``insertions``
    holds, for each 1-based anchor where a read inserts bases, reads by inserted bases
    (``""``: none); ``filtered_anchors`` the anchors where a read's insertion was filtered.
    ``regions`` are the regions counted, 1-based (first, last).
    """

    regions: List[Tuple[int, int]] = field(default_factory=list)
    counts: Dict[int, List[int]] = field(default_factory=dict)
    end_distances: Dict[int, List[int]] = field(default_factory=dict)
    insertions: Dict[int, Counter] = field(default_factory=dict)
    filtered_anchors: Set[int] = field(default_factory=set)


def _walk(read: pysam.AlignedSegment) -> _Walk:
    """The read's aligned bases, deletions and insertions from its CIGAR (soft and hard
    clips and reference skips (``N``) are neither)."""
    ops = read.cigartuples or []
    bases: List[Tuple[int, int]] = []
    deletions: List[Tuple[int, int]] = []
    insertions: List[Tuple[int, int, int]] = []
    plain = True
    ref, query = read.reference_start, 0
    for i, (op, length) in enumerate(ops):
        if op in _INDEL_OPS and not _between_bases(ops, i):
            plain = False
        elif op == _INS:
            insertions.append((ref - 1, query, query + length))
        elif op == _DEL:
            deletions.extend((ref + k, query) for k in range(length))
        elif op in _MATCH_OPS:
            bases.extend((ref + k, query + k) for k in range(length))
        ref += length if op in _MATCH_OPS or op in (_DEL, _REF_SKIP) else 0
        query += length if op in _MATCH_OPS or op in (_INS, _SOFT_CLIP) else 0
    return _Walk(tuple(bases), tuple(deletions), tuple(insertions), plain)


def _between_bases(ops: List[Tuple[int, int]], i: int) -> bool:
    return 0 < i < len(ops) - 1 and ops[i - 1][0] in _MATCH_OPS and ops[i + 1][0] in _MATCH_OPS


def _events(read: pysam.AlignedSegment, walk: _Walk) -> Iterable[Tuple[str, int, int, str]]:
    """The read's indels as ("del", first, last, "") and ("ins", anchor, anchor, bases),
    1-based."""
    previous: Optional[int] = None
    first = 0
    for ref, _ in walk.deletions:
        if previous is None or ref != previous + 1:
            if previous is not None:
                yield ("del", first + 1, previous + 1, "")
            first = ref
        previous = ref
    if previous is not None:
        yield ("del", first + 1, previous + 1, "")
    sequence = read.query_sequence or ""
    for anchor, start, end in walk.insertions:
        yield ("ins", anchor + 1, anchor + 1, sequence[start:end].upper())


def _region(event: Tuple[str, int, int, str], length: int) -> Tuple[int, int]:
    """1-based (first, last) of the event's footprint and one position either side."""
    kind, first, last, bases = event
    reference = rcrs_sequence()
    if kind == "del":
        low, high = deletion_footprint(first, last, reference)
    else:
        low, high = insertion_footprint(first, bases, reference)
    return max(low - 1, 1), min(high + 1, length)


def _merged(regions: Iterable[Tuple[int, int]]) -> List[Tuple[int, int]]:
    merged: List[Tuple[int, int]] = []
    for low, high in sorted(regions):
        if merged and low <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(high, merged[-1][1]))
        else:
            merged.append((low, high))
    return merged


def indel_regions(
    bam: pysam.AlignmentFile, contig: str, length: int, filters: ReadFilters
) -> Tuple[List[Tuple[int, int]], FrozenSet[int]]:
    """The regions to count again (1-based, merged) and the anchors where reads insert
    bases (at their 3'-most placement), from every read passing the read filters."""
    regions: Set[Tuple[int, int]] = set()
    anchors: Set[int] = set()
    for read in bam.fetch(contig, 0, length):
        ops = read.cigartuples
        if not ops or not any(op in _INDEL_OPS for op, _ in ops) or not filters.is_vote(read):
            continue
        for event in _events(read, _walk(read)):
            regions.add(_region(event, length))
            if event[0] == "ins":
                anchors.add(right_align_insertion(event[1], event[3], rcrs_sequence())[0])
    return _merged(regions), frozenset(anchors)


def count_indel_regions(
    bam: pysam.AlignmentFile, contig: str, length: int, filters: ReadFilters
) -> IndelCounts:
    """Each indel region counted from the reads that span it (see the module docstring)."""
    regions, anchors = indel_regions(bam, contig, length, filters)
    result = IndelCounts(regions=regions)
    for low, high in regions:
        for position in range(low - 1, high):
            result.counts[position] = [0] * len(ALLELES)
            result.end_distances[position] = [NO_READ] * len(ALLELES)
        local = sorted(a for a in anchors if low <= a <= high)
        for anchor in local:
            result.insertions[anchor] = Counter()
        for read in bam.fetch(contig, low - 1, high):
            if not filters.is_vote(read) or not read.query_sequence:
                continue
            walk = _walk(read)
            if walk.plain and _spans(walk, low, high):
                _count_read(result, read, walk, (low, high), local, filters)
    return result


def _spans(walk: _Walk, low: int, high: int) -> bool:
    """Whether the read shows every position low..high (1-based) as a base or deleted."""
    shown = {ref for ref, _ in walk.bases} | {ref for ref, _ in walk.deletions}
    return all(position in shown for position in range(low - 1, high))


def _from_end(query: int, read_length: int) -> int:
    return min(query, read_length - 1 - query)


def _count_read(
    result: IndelCounts,
    read: pysam.AlignedSegment,
    walk: _Walk,
    region: Tuple[int, int],
    anchors: List[int],
    filters: ReadFilters,
) -> None:
    """Add one spanning read's alleles in ``region`` and its votes at ``anchors``."""
    low, high = region
    read_length = len(read.query_sequence or "")
    for ref, query in walk.bases:
        if low - 1 <= ref < high:
            allele = _counted_base(read, query, filters)
            if allele is not None:
                _add(result, ref, allele, _from_end(query, read_length))
    for ref, query in walk.deletions:
        if low - 1 <= ref < high and not _near_end(query, read_length, filters):
            _add(result, ref, DELETION, min(query, read_length - query))
    inserted = _inserted(read, walk, region, filters)
    for anchor in anchors:
        vote = inserted.get(anchor, "")
        if vote is None:
            result.filtered_anchors.add(anchor)
        else:
            result.insertions[anchor][vote] += 1


def _add(result: IndelCounts, ref: int, allele: int, from_end: int) -> None:
    result.counts[ref][allele] += 1
    distances = result.end_distances[ref]
    distances[allele] = min(distances[allele], from_end)


def _near_end(query: int, read_length: int, filters: ReadFilters) -> bool:
    """Whether the read-end filter drops the read's event at ``query`` (a deletion: the
    base after it, so a deletion after the first base is one base from that end)."""
    if filters.read_end_length is None:
        return False
    return min(query, read_length - query) < filters.read_end_length


def _counted_base(read: pysam.AlignedSegment, query: int, filters: ReadFilters) -> Optional[int]:
    """The allele index of the read's base at ``query`` if it passes the base filters,
    else None. (The adapter's count of masked bases is of the bases it counted itself.)"""
    sequence = read.query_sequence or ""
    base = sequence[query].upper()
    qualities = read.query_qualities
    if base not in ALLELES[:DELETION]:
        return None
    if qualities is not None and qualities[query] < filters.min_base_quality:
        return None
    if filters.read_end_length is not None:
        if _from_end(query, len(sequence)) < filters.read_end_length:
            return None
    damage = filters.damage_filter
    if damage is not None and damage.should_filter(base, query, len(sequence), read.is_reverse):
        return None
    return ALLELES.index(base)


def _inserted(
    read: pysam.AlignedSegment,
    walk: _Walk,
    region: Tuple[int, int],
    filters: ReadFilters,
) -> Mapping[int, Optional[str]]:
    """The read's insertions in ``region`` by their 3'-most anchor: the bases, or None
    if a base filter drops one of them."""
    low, high = region
    inserted: Dict[int, Optional[str]] = {}
    sequence = (read.query_sequence or "").upper()
    for anchor, start, end in walk.insertions:
        if not low - 1 <= anchor < high:
            continue
        bases = sequence[start:end]
        kept = [_counted_base(read, q, filters) for q in range(start, end)]
        stored, rotated = right_align_insertion(anchor + 1, bases, rcrs_sequence())
        inserted[stored] = None if None in kept or stored in inserted else rotated
    return inserted


def call_insertions(
    counts: IndelCounts, min_depth: int, min_major_fraction: float
) -> Tuple[Dict[int, str], Set[int]]:
    """(anchor: inserted bases called, anchors whose insertion is unknown).

    At each anchor where a read inserts bases, the reads' inserted bases (``""`` for
    none) are called like bases (``major_base``). The insertion is unknown if they are
    not called (a mixture), or fewer than ``min_depth`` reads vote where a read's
    insertion was filtered or seen.
    """
    called: Dict[int, str] = {}
    unknown: Set[int] = set()
    for anchor, votes in sorted(counts.insertions.items()):
        options = sorted(votes)
        total = sum(votes.values())
        if total < min_depth:
            if anchor in counts.filtered_anchors or any(options):
                unknown.add(anchor)
            continue
        index = major_base([votes[o] for o in options], min_major_fraction)
        if index is None:
            unknown.add(anchor)
        elif options[index]:
            called[anchor] = options[index]
    return called, unknown


def regions_holding(counts: IndelCounts, positions: Iterable[int]) -> FrozenSet[int]:
    """Every position of the regions that hold any of ``positions`` (1-based).

    A site where the reads disagree about a deletion leaves the whole region unobserved:
    the deletion may be written anywhere in it, so a position the reads show as present
    there (PhyloTree's 8281-8289 beside BWA's 8271-8279) says nothing either.
    """
    wanted = set(positions)
    return frozenset(
        position
        for low, high in counts.regions
        if any(low <= p <= high for p in wanted)
        for position in range(low, high + 1)
    )
