"""Insertions and deletions read from the reads of a BAM/CRAM (TASKS.md A21).

An aligner writes an indel in a repeat at one of several equivalent places (BWA: its 5'
end; PhyloTree: its 3' end), and a read that starts or ends inside the repeat cannot tell
how long the repeat is. So wherever reads carry an insertion or deletion, the region
the event may be written in (its footprint, from its 5'-most to its 3'-most placement on
rCRS, and one position either side) is counted again from the reads that span all of it
with READ_ANCHOR aligned bases beyond it on each side, and only from them: any other read
says nothing there, neither its bases nor the absence of an insertion.

Only an indel enough reads carry seeds a region (``MIN_INDEL_READS``, ``MIN_INDEL_SHARE``
of the reads spanning its region, which alone can tell it); one fewer reads carry is a
sequencing error in them, whose other bases the pileup counts as before. Regions near
each other that would join wider than ``MAX_REGION_WIDTH`` are read apart; overlapping
ones, and ones too close for a read to be anchored between them, are read as one up to
``JOINED_REGION_WIDTH``, spelled with the indels the reads carry. A region too wide to read (one
indel's wider than ``MAX_REGION_WIDTH``, or a joined one wider than
``JOINED_REGION_WIDTH``) is left to the pileup but for the positions its indels'
placements disagree about, which are left unobserved: the pileup would read them as rCRS.

A spanning read is read by its own sequence across the region, not by its CIGAR: reads
with the same sequence are one allele wherever their CIGARs place its indels, and each
distinct sequence is read once against rCRS (``evehap.adapters.region_alleles``). That
gives each position in the region a base or a deletion (``-``, counted as a fifth allele
beside A, C, G, T and called by the same majority rule and depth floor as bases,
``evehap.adapters.consensus``), and each insertion anchor in the region the bases
inserted there, ``""`` for none, at their 3'-most placement as
``AlleleProfile.add_insertion`` stores them.

What filters apply: the read filters of the bases (flags and mapping quality); base
quality for each base and for every inserted base (a deletion has no quality); with the
damage filter, an inserted base it would mask. A filtered base is not counted; a
filtered insertion takes the read out of the vote at its anchor.
"""

from bisect import bisect_left
from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from itertools import combinations
from typing import (
    TYPE_CHECKING,
)

import pysam

# Region finding moved to bam_indel_regions (TASKS.md I4); its public names are
# re-exported here, as before the move
from evehap.adapters.bam_indel_regions import (  # noqa: F401
    _MATCH_OPS,
    _QUERY_OPS,
    _REF_OPS,
    _REF_SKIP,
    JOINED_REGION_GAP,
    JOINED_REGION_WIDTH,
    MAX_REGION_WIDTH,
    MIN_INDEL_READS,
    MIN_INDEL_SHARE,
    READ_ANCHOR,
    SINGLE_READ_DEPTH,
    Event,
    ReadFilters,
    Region,
    _is_across,
    _is_supported,
    _origin_anchors,
    indel_regions,
)
from evehap.adapters.consensus import major_base
from evehap.adapters.region_alleles import DELETED as DELETED_BASE
from evehap.adapters.region_alleles import (
    MATCH_SCORE,
    MAX_GAPLESS_MISMATCHES,
    MISMATCH_SCORE,
    OPEN_GAP_SCORE,
    Column,
    RegionAllele,
    read_allele,
)
from evehap.core.indels import (
    insertion_span,
    right_align_insertion,
)
from evehap.core.roots import rcrs_sequence

if TYPE_CHECKING:
    pass

#: Alleles counted per position: the four bases and a deletion
ALLELES = "ACGT-"
DELETION = ALLELES.index("-")
#: Placeholder distance for an allele no read showed
NO_READ = 1 << 30
#: Most indels a region's major sequence is spelled with (``_spelled``: every subset
#: of them is tried; a region rarely holds more than two)
MAX_SPELLED_INDELS = 6

#: A read's view of a region: (its sequence there, which of its bases pass the base
#: filters (None: all), its query index at the region's first position, its length,
#: whether it is a reverse read; the last three are 0 (False) unless the read-end or
#: damage filter needs them)
ReadKey = tuple[str, tuple[bool, ...] | None, int, int, bool]


@dataclass(frozen=True)
class IndelCounts:
    """Counts of the regions around indels, built by ``count_indel_regions``.

    ``counts`` and ``end_distances`` hold, for each 0-based position in a region, reads
    per allele of ALLELES and the fewest bases to a read end per allele;
    ``reverse_counts`` the reads of ``counts`` that are reverse reads (counted only with
    the read-end or damage filter, for ``evehap.adapters.bam._without_damaged_minority``).
    ``insertions`` holds, for each 1-based anchor where a read inserts bases, reads by inserted bases
    (``""``: none); ``filtered_anchors`` the anchors where a read's insertion was filtered.
    ``regions`` are the regions counted, 1-based (first, last; one across the origin ends
    past the contig's length); ``segments`` the
    0-based reference stretches the reads passing the read filters align to, each with
    the number of reads aligning to it, the part past the contig's end at 0 onwards;
    ``across`` those running past the end, not wrapped (TASKS.md H9).
    """

    regions: list[Region] = field(default_factory=list)
    counts: dict[int, list[int]] = field(default_factory=dict)
    end_distances: dict[int, list[int]] = field(default_factory=dict)
    reverse_counts: dict[int, list[int]] = field(default_factory=dict)
    insertions: dict[int, Counter] = field(default_factory=dict)
    filtered_anchors: set[int] = field(default_factory=set)
    segments: Counter = field(default_factory=Counter)
    across: Counter = field(default_factory=Counter)
    #: Anchors in regions not across the origin whose insertion may be written across it
    #: (``_origin_anchors``): a called insertion stands there only if it cannot be
    #: written across it (``origin_insertions``)
    origin_anchors: set[int] = field(default_factory=set)


#: An ungapped stretch of aligned bases: (first reference position, last, the query
#: index of the first), 0-based
Stretch = tuple[int, int, int]


def _stretches(read: pysam.AlignedSegment) -> list[Stretch | None]:
    """The read's ungapped stretches of aligned bases in order, None for each skip
    (``N``) between them."""
    stretches: list[Stretch | None] = []
    ref, query = read.reference_start, 0
    current: Stretch | None = None
    for op, size in read.cigartuples or []:
        if op in _MATCH_OPS:
            start = current if current is not None else (ref, ref, query)
            current = (start[0], ref + size - 1, start[2])
        elif current is not None:
            stretches.append(current)
            current = None
        if op == _REF_SKIP:
            stretches.append(None)
        ref += size if op in _REF_OPS else 0
        query += size if op in _QUERY_OPS else 0
    return stretches + ([current] if current is not None else [])


def _query_span(
    read: pysam.AlignedSegment, low: int, high: int, length: int
) -> tuple[int, int] | None:
    """The query indices of the read's bases aligned at 0-based ``low`` and ``high``,
    if it is anchored beyond both (``READ_ANCHOR``) and skips no reference between
    them; else None."""
    stretches = _stretches(read)
    found = [(k, s) for k, s in enumerate(stretches) if s is not None and s[0] <= low <= s[1]] + [
        (k, s) for k, s in enumerate(stretches) if s is not None and s[0] <= high <= s[1]
    ]
    if len(found) != 2:
        return None
    (k_low, s_low), (k_high, s_high) = found
    if None in stretches[k_low:k_high]:
        return None
    if low - s_low[0] < min(READ_ANCHOR, low):
        return None
    if s_high[1] - high < min(READ_ANCHOR, length - 1 - high):
        return None
    return s_low[2] + low - s_low[0], s_high[2] + high - s_high[0]


def _counted(read: pysam.AlignedSegment, query: int, filters: ReadFilters) -> bool:
    """Whether the read's base at ``query`` passes the base filters."""
    sequence = read.query_sequence or ""
    base = sequence[query].upper()
    qualities = read.query_qualities
    if base not in ALLELES[:DELETION]:
        return False
    if qualities is not None and qualities[query] < filters.min_base_quality:
        return False
    damage = filters.damage_filter
    return damage is None or not damage.should_filter(base, query, len(sequence), read.is_reverse)


def _from_end(query: int, read_length: int) -> int:
    return min(query, read_length - 1 - query)


def _read_key(
    read: pysam.AlignedSegment,
    region: Region,
    length: int,
    filters: ReadFilters,
    turn: int = 0,
) -> ReadKey | None:
    """The read's view of ``region`` if it spans it, anchored (``_query_span``), else
    None; with ``turn`` (the contig's length), its view of the region past the end. A
    region across the origin is anchored on both sides: the contig's end is not the
    molecule's."""
    bound = 2 * length if _is_across(region, length) else length + turn
    span = _query_span(read, region[0] - 1 + turn, region[1] - 1 + turn, bound)
    if span is None:
        return None
    first, last = span
    sequence = (read.query_sequence or "")[first : last + 1].upper()
    if filters.per_read:
        mask = tuple(_counted(read, q, filters) for q in range(first, last + 1))
        return sequence, mask, first, len(read.query_sequence or ""), read.is_reverse
    qualities = read.query_qualities
    passes = qualities is None or min(qualities[first : last + 1]) >= filters.min_base_quality
    if passes and not sequence.strip("ACGT"):
        return sequence, None, 0, 0, False
    mask = tuple(_counted(read, q, filters) for q in range(first, last + 1))
    return sequence, mask, 0, 0, False


def _region_reads(
    bam: pysam.AlignmentFile,
    contig: str,
    length: int,
    regions: list[Region],
    filters: ReadFilters,
) -> list[Counter]:
    """For each region, the spanning reads counted by ``ReadKey``."""
    keys: list[Counter] = [Counter() for _ in regions]
    if not regions:
        return keys
    highs = [high for _, high in regions]
    for read in bam.fetch(contig):  # an elongated contig's past 16569 too
        if not read.query_sequence or not filters.is_vote(read):
            continue
        end = read.reference_end or 0
        k = bisect_left(highs, read.reference_start + 1)
        while k < len(regions) and regions[k][0] <= end:
            key = _read_key(read, regions[k], length, filters)
            if key is not None:
                keys[k][key] += 1
            k += 1
        k = 0
        while end > length and k < len(regions) and regions[k][0] <= end - length:
            key = _read_key(read, regions[k], length, filters, turn=length)
            if key is not None:
                keys[k][key] += 1
            k += 1
    return keys


def count_indel_regions(
    bam: pysam.AlignmentFile, contig: str, length: int, filters: ReadFilters
) -> IndelCounts:
    """Each indel region counted from the reads that span it (see the module docstring)."""
    regions, segments, unread, unknown, events, across = indel_regions(bam, contig, length, filters)
    result = IndelCounts(
        regions=regions,
        segments=segments,
        across=across,
        origin_anchors=_origin_anchors(regions, length),
    )
    for position in unread:
        result.counts[position] = [0] * len(ALLELES)
        result.reverse_counts[position] = [0] * len(ALLELES)
        result.end_distances[position] = [NO_READ] * len(ALLELES)
    reads = _region_reads(bam, contig, length, regions, filters)
    for region, keys in zip(regions, reads, strict=True):
        _count_region(result, region, keys, filters, events)
    for anchor in unknown:  # after the regions: their votes do not show it
        result.insertions[anchor] = Counter()
        result.filtered_anchors.add(anchor)
    return result


def _count_region(
    result: IndelCounts,
    region: Region,
    keys: Counter,
    filters: ReadFilters,
    events: Sequence[Event],
) -> None:
    """Add the votes of the reads spanning ``region`` (by ``ReadKey``) to ``result``;
    ``events``: the indels seeding regions (``indel_regions``)."""
    low, high = region
    length = len(rcrs_sequence())
    for position in range(low - 1, high):
        result.counts[position % length] = [0] * len(ALLELES)
        result.reverse_counts[position % length] = [0] * len(ALLELES)
        result.end_distances[position % length] = [NO_READ] * len(ALLELES)
    if not keys:
        return
    by_sequence: Counter = Counter()
    for (sequence, *_), n in keys.items():
        by_sequence[sequence] += n
    major = min(by_sequence, key=lambda s: (-by_sequence[s], s))
    reference = (rcrs_sequence() * 2)[low - 1 : high]
    spelled = _spelled(reference, low, major, [_unwrapped(e, region, length) for e in events])
    alleles = {s: read_allele(reference, major, s, spelled) for s in by_sequence}
    inserted = {key: _insertions(alleles[key[0]], key, low) for key in keys}
    anchors = sorted({a for votes in inserted.values() for a in votes})
    for anchor in anchors:
        result.insertions.setdefault(anchor, Counter())
    for key, n in keys.items():
        _count_bases(result, alleles[key[0]], key, n, low, filters)
        for anchor in anchors:
            vote = inserted[key].get(anchor, "")
            if vote is None:
                result.filtered_anchors.add(anchor)
            else:
                result.insertions[anchor][vote] += n
    _drop_errors(result, region, anchors)


def _spelled(
    reference: str, low: int, major: str, events: Sequence[Event]
) -> tuple[Column, ...] | None:
    """In a region wider than MAX_REGION_WIDTH (regions joined because they overlap or
    are too close to be read apart), the major's alignment to the region's rCRS bases
    (``reference``, from ``low``) as the indels the reads carry spell it: of the sets of
    at most MAX_SPELLED_INDELS of those placed in the region that give the major's length
    with at most MAX_GAPLESS_MISMATCHES other bases, the one an aligner would score best
    (each indel costs OPEN_GAP_SCORE, each mismatch MISMATCH_SCORE less a match).
    Aligned together, the indels may be written as one gap and a mismatch (B's
    8281-8289d with a private 8250-8268d as 8251-8278d and 8279C), though each read wrote
    them apart. None (the aligner's alignment, as FASTA's: ``read_allele``) if no set
    gives the major, or in a narrower region (every tree cluster's, read as FASTA
    reads it and put in the tree's notation by ``evehap.core.tree_spellings``)."""
    high = low + len(reference) - 1
    inside = [e for e in events if _placed_in(e, low, high)]
    if len(reference) <= MAX_REGION_WIDTH or len(inside) > MAX_SPELLED_INDELS:
        return None
    best: tuple[float, tuple[Column, ...]] | None = None
    for count in range(len(inside) + 1):
        for chosen in combinations(inside, count):
            applied = _applied(reference, low, chosen)
            if applied is None or len(applied[1]) != len(major):
                continue
            columns, shown = applied
            mismatches = sum(a != b for a, b in zip(shown, major, strict=True))
            cost = -OPEN_GAP_SCORE * count + (MATCH_SCORE - MISMATCH_SCORE) * mismatches
            if mismatches <= MAX_GAPLESS_MISMATCHES and (best is None or cost < best[0]):
                best = cost, columns
    return None if best is None else best[1]


def _unwrapped(event: Event, region: Region, length: int) -> Event:
    """The indel in the frame of the region: past the contig's length if it is placed
    after the origin and the region runs across it."""
    kind, at, bases = event
    return (kind, at + length, bases) if _is_across(region, length) and at < region[0] else event


def _placed_in(event: Event, low: int, high: int) -> bool:
    """Whether the indel's 3'-most placement is in the region ``low..high``."""
    kind, at, bases = event
    if kind == "-":
        return low <= at - len(bases) + 1 and at <= high
    return low - 1 <= at <= high


def _applied(
    reference: str, low: int, chosen: Sequence[Event]
) -> tuple[tuple[Column, ...], str] | None:
    """The region's rCRS bases with the ``chosen`` indels at their 3'-most placements:
    their alignment to the bases that gives, and those bases; None if two indels meet."""
    deleted: set[int] = set()
    inserted: dict[int, str] = {}
    for kind, at, bases in chosen:
        if kind == "-":
            span = set(range(at - len(bases) + 1 - low, at + 1 - low))
            if span & deleted:
                return None
            deleted |= span
        elif at - low in inserted:
            return None
        else:
            inserted[at - low] = bases
    columns: list[Column] = []
    shown: list[str] = []
    for offset in range(-1, len(reference)):
        if offset in deleted:
            columns.append((offset, None))
        elif offset >= 0:
            columns.append((offset, len(shown)))
            shown.append(reference[offset])
        for base in inserted.get(offset, ""):
            columns.append((None, len(shown)))
            shown.append(base)
    return tuple(columns), "".join(shown)


def _drop_errors(result: IndelCounts, region: Region, anchors: Iterable[int]) -> None:
    """Take out of the vote the reads deleting a position, or inserting bases at an
    anchor, that too few of the region's reads show to be supported
    (``_is_supported``): as outside a region, such an indel is an error in those reads,
    and the pileup does not count a deleted base. A one-base error in a run (T2f's
    8281-8285, one read of 13) otherwise made the position a mixture."""
    low, high = region
    length = len(rcrs_sequence())
    for position in (p % length for p in range(low - 1, high)):
        site = result.counts[position]
        if site[DELETION] and not _is_supported(site[DELETION], sum(site)):
            site[DELETION] = 0
            result.reverse_counts[position][DELETION] = 0
            result.end_distances[position][DELETION] = NO_READ
    for anchor in anchors:
        votes = result.insertions[anchor]
        total = sum(votes.values())
        for bases in [b for b in votes if b and not _is_supported(votes[b], total)]:
            del votes[bases]


def _count_bases(
    result: IndelCounts,
    allele: RegionAllele,
    key: ReadKey,
    n: int,
    low: int,
    filters: ReadFilters,
) -> None:
    """Add ``n`` reads' bases and deletions in the region."""
    sequence, mask, first, read_length, reverse = key
    for offset, base, index in allele.shown:
        position = (low - 1 + offset) % len(rcrs_sequence())
        query = first + index
        if base == DELETED_BASE:
            _add(result, position, DELETION, n, min(query, read_length - query), reverse)
        elif mask is None or mask[index]:
            _add(result, position, ALLELES.index(base), n, _from_end(query, read_length), reverse)


def _add(
    result: IndelCounts, position: int, allele: int, n: int, from_end: int, reverse: bool
) -> None:
    result.counts[position][allele] += n
    result.reverse_counts[position][allele] += n * reverse
    distances = result.end_distances[position]
    distances[allele] = min(distances[allele], from_end)


def _insertions(allele: RegionAllele, key: ReadKey, low: int) -> dict[int, str | None]:
    """The reads' insertions by their 3'-most anchor: the bases, or None if a base
    filter drops a base the insertion may be written as (``_written_as``), or two
    insertions share the anchor."""
    sequence, mask, *_ = key
    inserted: dict[int, str | None] = {}
    for offset, indices in allele.inserted:
        bases = "".join(sequence[i] for i in indices)
        stored, rotated = right_align_insertion(low + offset, bases, rcrs_sequence())
        kept = mask is None or all(mask[i] for i in _written_as(sequence, indices))
        inserted[stored] = None if not kept or stored in inserted else rotated
    return inserted


def _written_as(sequence: str, indices: tuple[int, ...]) -> range:
    """The bases of ``sequence`` an insertion of the bases at ``indices`` may be
    written as: from its 5'-most placement in the sequence to ``indices`` (its 3'-most).
    A low-quality base in a run makes the run's length unknown, whichever base of the
    run the CIGAR calls inserted."""
    first, last = indices[0], indices[-1]
    size = last - first + 1
    while first > 0 and sequence[first - 1] == sequence[first - 1 + size]:
        first -= 1
    return range(first, last + 1)


def origin_insertions(
    called: dict[int, str], origin_anchors: Iterable[int]
) -> tuple[dict[int, str], set[int]]:
    """(the ``called`` insertions that stand, the ``origin_anchors`` now unknown): at an
    origin anchor (``_origin_anchors``) only a called insertion that cannot be written
    across the origin (``insertion_span``) stands; no insertion, a mixture, or one that
    may be written across it is unknown."""
    length = len(rcrs_sequence())
    unknown = {
        anchor
        for anchor in origin_anchors
        if anchor not in called
        or insertion_span(anchor, called[anchor], rcrs_sequence())[1] > length
    }
    return {a: b for a, b in called.items() if a not in unknown}, unknown


def call_insertions(
    counts: IndelCounts, min_depth: int, min_major_fraction: float
) -> tuple[dict[int, str], set[int]]:
    """(anchor: inserted bases called, anchors whose insertion is unknown).

    At each anchor where a read inserts bases, the reads' inserted bases (``""`` for
    none) are called like bases (``major_base``). The insertion is unknown if they are
    not called (a mixture), or fewer than ``min_depth`` reads vote where a read's
    insertion was filtered or seen.
    """
    called: dict[int, str] = {}
    unknown: set[int] = set()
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
