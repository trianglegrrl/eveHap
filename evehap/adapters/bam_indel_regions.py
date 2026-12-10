"""Where a BAM/CRAM's reads carry indels: the regions ``evehap.adapters.bam_indels``
counts again from the reads that span them (TASKS.md A21; moved from there, I4).

An indel seeds a region if enough reads carry it (``_is_supported``); its region runs
over every placement of it across its repeat (``_event_regions``, ``_widened``), and
regions close together are joined (``_merged``). ``indel_regions`` returns them.
"""

from collections import Counter
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from typing import (
    TYPE_CHECKING,
    Optional,
)

import pysam

from evehap.adapters.bam_insertion_evidence import MAX_REPEAT_UNIT, Segment, window_starts
from evehap.core.indels import (
    deletion_span,
    insertion_span,
    right_align_insertion,
    wrap_position,
)
from evehap.core.roots import rcrs_sequence

if TYPE_CHECKING:
    from evehap.core.damage import DamageFilter

#: Regions this many positions apart or fewer are read as one. FASTA input aligns the
#: whole genome, so two indels close together may be read there as one gap with
#: substitutions (A2af1b2's 93.1T + 106-111d as 94-98d with three substitutions, M39's
#: 55.1T + 59-60d + 65.1T as seven): read apart, each region would be aligned alone.
#: The widest such gap in either tree is 7 positions; an alignment joining regions
#: further apart must read the bases between them shifted with at most 3 mismatches
#: (an extra gap costs 10, a mismatch 3 over a match)
JOINED_REGION_GAP = 10
#: Aligned bases a read needs beyond a region on each side (or to the contig's end) to
#: count for it. An aligner writes an indel within a few bases of a read end as
#: mismatches or a soft clip (Bowtie2 allows no gap within 4 bases of an end; for
#: BWA-MEM two mismatches cost more than a gap), so such a read spans the region by its
#: coordinates with a sequence there that is not the molecule's. The region already
#: holds every placement of its indels across their repeats (units up to 9 bases, the
#: 8281-8289 copy), so with 5 aligned bases past it every placement is at least 5 bases
#: from the read's end, whatever the unit; soft-clipped bases are not aligned
READ_ANCHOR = 5
#: An indel seeds a region if at least this many reads carry it (where more than
#: SINGLE_READ_DEPTH reads span its region) and at least MIN_INDEL_SHARE of the reads
#: spanning it (``_spanning``; no more carrying reads are counted than span it).
#: Sequencing indels are random, so two reads rarely share one by chance; at depth 1
#: and 2 (``--min-depth`` is 1, and low-depth ancient samples must keep their indels)
#: one read is all there is. The share is above the 10% minor a call at the default
#: ``--min-major-fraction`` of 0.9 tolerates, and above the length errors of Illumina
#: runs (0.1% to a few % of reads at each run), so an indel below it is read as the
#: pileup reads it: its reads' bases counted, its insertion not
MIN_INDEL_READS = 2
SINGLE_READ_DEPTH = 2
MIN_INDEL_SHARE = 0.15
#: Widest region read (the widest any tree node needs is 25, 8269-8293 for T2f-type
#: nodes' 8281-8289d beside 8270T; one private substitution widens it to at most 29):
#: with READ_ANCHOR bases each side, a 40-base stretch of a read, under the 50 bases of
#: the shortest reads the reader is checked with
MAX_REGION_WIDTH = 30
#: Widest region read where regions overlap or are fewer than READ_ANCHOR positions
#: apart. Such regions cannot be read apart (a read's sequence across one is cut by the
#: other's indel, or has no anchor beyond it), and the pileup cannot read them: B's
#: 8281-8289d with a private 8296-8303d is 8270-8304, 35 wide; with a private
#: 8250-8268d, 8248-8293, 46 wide. A read too short to span the joined region says
#: nothing there, so the positions go unobserved
JOINED_REGION_WIDTH = 2 * MAX_REGION_WIDTH
# CIGAR operations (SAM specification)
_MATCH_OPS = frozenset({0, 7, 8})  # M, =, X
_INS, _DEL, _REF_SKIP = 1, 2, 3
_INDEL_OPS = frozenset({_INS, _DEL})
_REF_OPS = _MATCH_OPS | {_DEL, _REF_SKIP}
_QUERY_OPS = _MATCH_OPS | {_INS, 4}  # and S
#: A region, 1-based (first, last); one across the origin ends past the contig's length
#: (16569 + k for position k)
Region = tuple[int, int]
#: An indel as it changes rCRS: ("-", last position of its 3'-most placement (past the
#: contig's length if its placements run across the origin), the bases deleted there)
#: for a deletion; ("+", anchor of its 3'-most placement, the bases inserted there)
Event = tuple[str, int, str]


@dataclass(frozen=True)
class ReadFilters:
    """What a read and its bases must pass to be counted (as for the bases)."""

    is_vote: Callable[[pysam.AlignedSegment], bool]
    min_base_quality: int
    damage_filter: Optional["DamageFilter"] = None
    #: The sample's base at each 0-based position by the pileup (its commonest; rCRS's
    #: where no read shows one); None: rCRS. A region is widened across its runs
    consensus: str | None = None

    def expected(self) -> str:
        """The sample's bases by the pileup (``consensus``), or rCRS."""
        return self.consensus if self.consensus is not None else rcrs_sequence()

    @property
    def per_read(self) -> bool:
        """Whether a base's filtering depends on where it is in its read."""
        return self.damage_filter is not None


def _between_bases(ops: list[tuple[int, int]], i: int) -> bool:
    return 0 < i < len(ops) - 1 and ops[i - 1][0] in _MATCH_OPS and ops[i + 1][0] in _MATCH_OPS


def _event_regions(read: pysam.AlignedSegment, length: int) -> Iterable[tuple[Event, Region]]:
    """Each indel the read carries between two aligned bases (``Event``), and its region:
    where the indel may be written, on rCRS and in the read's own sequence (a sample's
    run may be longer than rCRS's: 16184-16193 is ten Cs with 16189C), across the repeat
    of the indel's bases and, for a deletion, across a run the read shows on both sides
    of it (BWA writes one C fewer in those ten as 16189d), and one position either side.
    An indel in the part of a read aligned past the contig's end is at its position from
    1 on (the genome is circular, TASKS.md H4). Where its placements run across the
    origin (16569 and 1 are both G: ``1d`` may be written ``16569d``), so does its region,
    which only reads aligned past the end can span (TASKS.md H9)."""
    ops = read.cigartuples or []
    sequence = (read.query_sequence or "").upper()
    reference = rcrs_sequence()
    turned = reference + reference
    ref, query = read.reference_start, 0
    for i, (op, size) in enumerate(ops):
        past_end = op == _DEL and ref >= length or op == _INS and ref > length
        if op in _INDEL_OPS and _between_bases(ops, i):
            ref -= length if past_end else 0
            end = query + (size if op == _INS else 0)
            before = sequence[max(query - ops[i - 1][1], 0) : query]
            after = sequence[end : end + ops[i + 1][1]]
            if op == _DEL:
                unit = turned[ref : ref + size]
                low, high = deletion_span(ref + 1, ref + size, reference)
                first, last = ref + 1, ref + size
                event: Event = ("-", high, turned[high - size : high])
            else:
                unit = sequence[query:end]
                low, high = insertion_span(ref, unit, reference)
                first, last = ref, ref + 1
                event = ("+", *right_align_insertion(ref, unit, reference))
            turn = length if low > first else 0  # the span starts before the origin
            first, last = first + turn, last + turn
            joined = before[-1:] if op == _DEL and before[-1:] == after[:1] else unit
            low = min(low, first - _repeated(before[::-1], unit[::-1]))
            low = min(low, first - _repeated(before[::-1], joined))
            high = max(high, last + _repeated(after, unit), last + _repeated(after, joined))
            yield event, _region(low, high, length)
            ref += length if past_end else 0
        ref += size if op in _REF_OPS else 0
        query += size if op in _QUERY_OPS else 0


def _region(low: int, high: int, length: int) -> Region:
    """The region of an indel written from ``low`` to ``high`` (past ``length`` across
    the origin), and one position either side: past the contig's end only if the indel
    runs across it. ``low`` is in the frame of the indel's span (``deletion_span``,
    ``insertion_span``), at or after 1, the same for each read of it."""
    if high > length:
        return low - 1, high + 1
    return max(low - 1, 1), min(high + 1, length)


def _is_across(region: Region, length: int) -> bool:
    """Whether the region runs across the origin."""
    return region[1] > length


def _across_spans(across: Counter | None, low: int, high: int) -> int:
    """The reads aligned past the contig's end (``across``) covering 0-based
    ``low..high``, positions past the end from the contig's length on."""
    return sum(n for (a, b), n in (across or {}).items() if a <= low and b >= high)


def _repeated(bases: str, unit: str) -> int:
    """How many of ``bases`` continue ``unit`` repeated (the indel may move across them)."""
    count = 0
    while count < len(bases) and bases[count] == unit[count % len(unit)]:
        count += 1
    return count


def _merged(
    regions: Iterable[Region],
    spanned: Callable[[Region], bool] = lambda _: True,
    core: Callable[[Region], Region] = lambda region: region,
    spans: Callable[[Region], int] = lambda _: 0,
) -> tuple[list[Region], list[Region]]:
    """(the regions to read, those too wide to read). Overlapping regions are one.
    Regions fewer than READ_ANCHOR positions apart are one if enough reads span the
    joined region (``spanned``): a read carrying both indels has too few aligned bases
    between them to span either alone, but reads too short to span both (50 bases
    across B's 8270-8293 and an insertion at 8299) are read apart. So are regions that
    overlap only where they were widened across a run (``core``: a region before
    ``_widened``) if more reads span each of them than span them joined (``spans``),
    the earlier keeping the positions both were widened over: 36-base reads span B's
    8270-8291 and 8297-8301d's 8292-8304 apart, and 2 of about 300 span them joined.
    Regions at most JOINED_REGION_GAP positions apart are one if no wider than
    MAX_REGION_WIDTH, else read apart. A region is too wide to read if one of the
    regions it joins is wider than MAX_REGION_WIDTH, or it is wider than
    JOINED_REGION_WIDTH."""
    merged: list[tuple[Region, int, int]] = []
    for low, high in sorted(regions):
        own = core((low, high))
        if merged and low <= merged[-1][0][1] + 1 + JOINED_REGION_GAP:
            (first, last), widest, core_high = merged[-1]
            joined = (first, max(high, last))
            near = low <= last + READ_ANCHOR and spanned(joined)
            if low <= last and not near and _width(joined) > MAX_REGION_WIDTH:
                cut = max(core_high, low - 1)
                parts = ((first, cut), (cut + 1, high))
                if core_high < own[0] and min(map(spans, parts)) > spans(joined):
                    merged[-1] = ((first, cut), widest, core_high)
                    merged.append(((cut + 1, high), _width((low, high)), own[1]))
                    continue
            if low <= last or near or _width(joined) <= MAX_REGION_WIDTH:
                merged[-1] = (joined, max(widest, _width((low, high))), max(core_high, own[1]))
                continue
        merged.append(((low, high), _width((low, high)), own[1]))
    readable = [
        widest <= MAX_REGION_WIDTH and _width(region) <= JOINED_REGION_WIDTH
        for region, widest, _ in merged
    ]
    return (
        [region for (region, _, _), ok in zip(merged, readable, strict=True) if ok],
        [region for (region, _, _), ok in zip(merged, readable, strict=True) if not ok],
    )


def _unread(
    events: Iterable[Event], regions: Iterable[Region], dropped: list[Region], length: int
) -> tuple[set[int], set[int]]:
    """What the regions too wide to read (``dropped``) leave unread: the 0-based
    positions their deletions' placements disagree about (each deletion's footprint,
    from its 5'-most to its 3'-most placement, but the positions every placement
    deletes), and the 1-based anchors across their insertions' regions (the sample's
    run may be longer than rCRS's: 16188.1C with 16189C may be written 16193.1C). The
    pileup reads a deletion in a repeat as rCRS (reads placing it at one end show the
    repeat's other copy), so those positions are left unobserved; it reads the bases
    beside an insertion wherever a read places it, but not the insertion, which is left
    unknown. The rest
    of the region (what it was widened by, across the sample's runs) is read by the
    pileup, as are the positions every placement of a deletion deletes (a heteroplasmic
    long deletion's other molecules still show their bases there)."""
    reference = rcrs_sequence()
    positions: set[int] = set()
    anchors: set[int] = set()
    for event, (low, high) in zip(events, regions, strict=True):
        if not any(first <= low and high <= last for first, last in dropped):
            continue
        kind, at, bases = event
        if kind == "+":
            anchors.update(wrap_position(p, length) for p in range(low, high + 1))
            continue
        first, last = deletion_span(at - len(bases) + 1, at, reference)
        always = range(last - len(bases) + 1, first + len(bases))
        positions.update((p - 1) % length for p in range(first, last + 1) if p not in always)
    return positions, anchors


def _width(region: Region) -> int:
    return region[1] - region[0] + 1


def _is_supported(reads: int, depth: int) -> bool:
    """Whether an indel ``reads`` of the ``depth`` reads spanning it carry seeds a
    region (MIN_INDEL_READS, MIN_INDEL_SHARE)."""
    needed = 1 if depth <= SINGLE_READ_DEPTH else MIN_INDEL_READS
    return reads >= needed and reads >= MIN_INDEL_SHARE * depth


def _depths(segments: Counter, length: int) -> list[int]:
    """For each 0-based position, the reads whose segments cover it."""
    steps = [0] * (length + 1)
    for (first, last), n in segments.items():
        steps[max(first, 0)] += n
        steps[min(last + 1, length)] -= n
    depths: list[int] = []
    running = 0
    for step in steps[:length]:
        running += step
        depths.append(running)
    return depths


def _spanning(segments: Counter, length: int, regions: Sequence[Region]) -> list[int]:
    """For each region (1-based, no wider than MAX_REGION_WIDTH), the reads whose
    segments cover all of it: a read ending or starting inside an indel's region cannot
    tell it (``Segment`` counts). Each region is checked against the segments shorter
    than it, so the cap bounds the work."""
    covering = _depths(segments, length)
    ending = [0] * (length + 1)
    for (_, last), n in segments.items():
        ending[min(last + 1, length)] += n
    ended = [0]
    for n in ending[1:]:
        ended.append(ended[-1] + n)
    short = [(s, n) for s, n in segments.items() if s[1] - s[0] < MAX_REGION_WIDTH - 1]
    spans: list[int] = []
    for low, high in regions:
        first, last = max(low - 1, 0), min(high - 1, length - 1)
        inside = sum(n for (a, b), n in short if a > first and b < last)
        spans.append(covering[first] - (ended[last] - ended[first]) + inside)
    return spans


def _spans(segments: Counter, length: int, region: Region, across: Counter | None = None) -> int:
    """The reads spanning all of the region with READ_ANCHOR aligned bases each side;
    across the origin, of the reads aligned past the contig's end (``across``)."""
    low, high = region
    if _is_across(region, length):
        return _across_spans(across, low - 1 - READ_ANCHOR, high - 1 + READ_ANCHOR)
    first, last = max(low - 1 - READ_ANCHOR, 0), min(high - 1 + READ_ANCHOR, length - 1)
    return sum(n for (a, b), n in segments.items() if a <= first and b >= last)


def _is_spanned(
    segments: Counter, length: int, region: Region, across: Counter | None = None
) -> bool:
    """Whether enough of the reads covering the region's ends span it (``_spans``) to
    be read (``_is_supported``)."""
    low, high = region
    spans = _spans(segments, length, region, across)
    covering = _depths(segments, length)
    return _is_supported(spans, min(covering[low - 1], covering[(high - 1) % length]))


def _support_depths(
    segments: Counter,
    length: int,
    regions: dict[Event, Region],
    across: Counter | None = None,
) -> dict[Event, int]:
    """For each indel, the reads its share is taken of (``_is_supported``): those
    spanning its region (``_spanning``); for a region wider than MAX_REGION_WIDTH, those
    covering its shallower end. No read without the indel spans such a region (one
    4977-base deletion read in 2000 would be all the reads that can tell it), and it is
    not read (``_merged``): its support only decides whether the positions its
    placements disagree about are left unobserved (``_unread``). A narrow region across
    the origin is spanned only by reads aligned past the contig's end (``across``)."""
    narrow = [
        event
        for event, region in regions.items()
        if _width(region) <= MAX_REGION_WIDTH and not _is_across(region, length)
    ]
    depths = dict(
        zip(narrow, _spanning(segments, length, [regions[e] for e in narrow]), strict=True)
    )
    for event, (low, high) in regions.items():
        if _width((low, high)) <= MAX_REGION_WIDTH and _is_across((low, high), length):
            depths[event] = _across_spans(across, low - 1, high - 1)
    covering = _depths(segments, length)
    for event, (low, high) in regions.items():
        depths.setdefault(event, min(covering[low - 1], covering[(high - 1) % length]))
    return depths


def indel_regions(
    bam: pysam.AlignmentFile, contig: str, length: int, filters: ReadFilters
) -> tuple[list[Region], Counter, set[int], set[int], list[Event], Counter]:
    """The regions to count again (1-based, merged), from the indels enough of the reads
    passing the read filters carry (``_is_supported``); the reference stretches those
    reads align to, counted (``_segments``); the 0-based positions to leave unobserved
    and the anchors whose insertion is unknown in the regions too wide to read
    (``_unread``); those indels; and the stretches running past the contig's end, not
    wrapped (``_across``)."""
    first_seen, lows, highs, carried, segments, across = _read_indels(bam, contig, length, filters)
    regions = _agreed_regions(first_seen, lows, highs, carried)
    spans = _support_depths(segments, length, regions, across)
    expected = filters.expected()
    kept = [
        event for event, span in spans.items() if _is_supported(min(carried[event], span), span)
    ]
    supported, unwidened = _folded(
        [_widened(regions[event], expected) for event in kept],
        [regions[event] for event in kept],
        length,
    )
    cores = _cores(supported, unwidened)
    counted, dropped = _merged(
        supported,
        lambda region: _is_spanned(segments, length, region, across),
        cores.__getitem__,
        lambda region: _spans(segments, length, region, across),
    )
    unread, unknown = _unread(kept, supported, dropped, length)
    counted = sorted(_unfolded(region, length) for region in counted)
    return counted, segments, unread, unknown, kept, across


def _read_indels(
    bam: pysam.AlignmentFile, contig: str, length: int, filters: ReadFilters
) -> tuple[dict[Event, Region], Counter, Counter, Counter, Counter, Counter]:
    """From the reads passing the read filters: each indel's region as its first read
    places it, the reads per edge of it (``_add_edges``), the reads carrying each indel,
    the reference stretches the reads align to (``_segments``, wrapped) and those running
    past the contig's end (``_across``)."""
    first_seen: dict[Event, Region] = {}
    lows: Counter = Counter()
    highs: Counter = Counter()
    carried: Counter = Counter()
    segments: Counter = Counter()
    across: Counter = Counter()
    for read in bam.fetch(contig):  # an elongated contig's past 16569 too
        ops = read.cigartuples
        if not ops or not filters.is_vote(read):
            continue
        own_segments = _segments(read.reference_start, ops)
        segments.update(_wrapped(own_segments, length))
        across.update(_across(own_segments, length))
        if any(op in _INDEL_OPS for op, _ in ops):
            own = dict(_event_regions(read, length))
            carried.update(own.keys())
            for event, region in own.items():
                _add_edges(event, region, first_seen, lows, highs)
    return first_seen, lows, highs, carried, segments, across


def _agreed_regions(
    first_seen: dict[Event, Region], lows: Counter, highs: Counter, carried: Counter
) -> dict[Event, Region]:
    """Each indel's region: its one read's, or the edges its reads agree on
    (``_agreed``)."""
    regions = dict(first_seen)
    agreed_lows = _agreed(lows, carried, lambda event: -first_seen[event][0])
    for event, low in agreed_lows.items():
        regions[event] = (-low, regions[event][1])
    for event, high in _agreed(highs, carried, lambda event: first_seen[event][1]).items():
        regions[event] = (regions[event][0], high)
    return regions


def _cores(supported: list[Region], unwidened: list[Region]) -> dict[Region, Region]:
    """For each widened region, the span of the unwidened regions widened to it."""
    cores: dict[Region, Region] = {}
    for widened, (low, high) in zip(supported, unwidened, strict=True):
        known = cores.get(widened, (low, high))
        cores[widened] = (min(low, known[0]), max(high, known[1]))
    return cores


def _unfolded(region: Region, length: int) -> Region:
    """A region ``_folded`` moved past the contig's length that ``_merged`` read apart
    from the one across the origin, back at its own positions: past the length it is
    read from the reads aligned past the end only."""
    low, high = region
    return (low - length, high - length) if low > length else region


def _origin_anchors(regions: Iterable[Region], length: int) -> set[int]:
    """The anchors in regions not across the origin whose insertion may be written across
    it (1-4: a G after 1 may be written after 16568; 16569, before 1): a read clipped at
    the contig's end, which ``_query_span`` takes as a molecule's, cannot tell such an
    insertion, nor its absence. ``origin_insertions`` keeps only a called insertion that
    cannot be written across the origin. Outside a region, reads aligned past the end
    spanning their window tell them (``evehap.adapters.bam_insertion_evidence``); here
    the region's votes do not say which reads those are, so they are not (TASKS.md H9)."""
    starts = window_starts()
    return {
        anchor
        for low, high in regions
        if not _is_across((low, high), length)
        for anchor in range(low, high + 1)
        if starts[anchor - 1] <= 0 or anchor == length
    }


def _folded(
    regions: list[Region], cores: list[Region], length: int
) -> tuple[list[Region], list[Region]]:
    """The regions (and their ``cores``, before ``_widened``) with each region after 1 that
    a region across the origin reaches, within JOINED_REGION_GAP, moved past the contig's
    length beside it, so ``_merged`` reads them as one, or apart by its width rules. Read
    apart, the reads aligned past the end voted in both (TASKS.md H9)."""
    regions, cores = list(regions), list(cores)
    while True:
        tail = max((high - length for _, high in regions if high > length), default=None)
        near = [
            k
            for k, (low, high) in enumerate(regions)
            if tail is not None and high <= length and low <= tail + 1 + JOINED_REGION_GAP
        ]
        if not near:
            return regions, cores
        for k in near:
            regions[k] = (regions[k][0] + length, regions[k][1] + length)
            cores[k] = (cores[k][0] + length, cores[k][1] + length)


def _add_edges(
    event: Event,
    region: Region,
    first_seen: dict[Event, Region],
    lows: Counter,
    highs: Counter,
) -> None:
    """Record a read's own region for an indel: the first read's, and the reads per
    (indel, edge) at each edge another read shows on either side (``lows`` by the
    negated first position, so larger is further; ``highs`` by the last). Most reads
    of an indel show its first read's edges, so most indels cost no count: errors at
    depth 20000 are indels a few reads each carry, and a count of edges per indel made
    them 31 MB."""
    first = first_seen.setdefault(event, region)
    if region[0] != first[0]:
        lows[event, -region[0]] += 1
    if region[1] != first[1]:
        highs[event, region[1]] += 1


def _agreed(edges: Counter, carried: Counter, first: Callable[[Event], int]) -> dict[Event, int]:
    """For each indel some read places an edge of other than its first read does
    (``edges``: reads per (indel, edge) on one side, larger further; ``first``: the
    first read's edge, which the rest of the ``carried`` reads show), the furthest edge
    enough of its reads reach (``_is_supported``): a run one read shows beside an indel
    by its errors does not widen the region. Every read reaches the nearest edge."""
    by_event: dict[Event, dict[int, int]] = {}
    for (event, edge), n in edges.items():
        by_event.setdefault(event, {})[edge] = n
    agreed: dict[Event, int] = {}
    for event, others in by_event.items():
        counts = {**others, first(event): carried[event] - sum(others.values())}
        reaching = 0
        for edge in sorted(counts, reverse=True):
            reaching += counts[edge]
            if _is_supported(reaching, carried[event]):
                agreed[event] = edge
                break
    return agreed


def _widened(region: Region, sample: str) -> Region:
    """The region widened, if an edge continues a repeat of the sample's (a unit of 1
    to MAX_REPEAT_UNIT bases repeated at least once more), across it and one position
    more. A read misaligned in a run shows the run's bases shifted: anchored inside the
    run, it would count."""
    low, high = region[0] - 1, region[1] - 1
    first = min(_repeat_end(sample, low, unit, -1) for unit in range(1, MAX_REPEAT_UNIT + 1))
    last = max(_repeat_end(sample, high, unit, 1) for unit in range(1, MAX_REPEAT_UNIT + 1))
    first = max(first - 1, 0) if first < low else low
    last = min(last + 1, len(sample) - 1) if last > high else high
    return first + 1, last + 1


def _repeat_end(sample: str, edge: int, unit: int, step: int) -> int:
    """The 0-based position past ``edge`` (``step`` -1: before it, 1: after it) the
    bases ``unit`` apart continue the same to, if at least ``unit`` of them; else
    ``edge``."""
    at = edge
    while 0 <= at + step < len(sample) and 0 <= at + step + unit * -step < len(sample):
        if sample[at + step] != sample[at + step - unit * step]:
            break
        at += step
    return at if abs(at - edge) >= unit else edge


def _wrapped(segments: list[Segment], length: int) -> list[Segment]:
    """The segments with their part past the contig's end at 0 onwards (the genome is
    circular: a read aligned past 16569 covers 1 onwards, TASKS.md H4)."""
    wrapped: list[Segment] = []
    for first, last in segments:
        if last < length:
            wrapped.append((first, last))
        elif first >= length:
            wrapped.append((first - length, last - length))
        else:
            wrapped += [(first, length - 1), (0, last - length)]
    return wrapped


def _across(segments: list[Segment], length: int) -> list[Segment]:
    """The segments running past the contig's end, as aligned (TASKS.md H9)."""
    return [(first, last) for first, last in segments if first < length <= last]


def _segments(start: int, ops: list[tuple[int, int]]) -> list[Segment]:
    """The 0-based (first, last) reference stretches a read aligns to without a skip
    (``N``)."""
    segments: list[Segment] = []
    first = ref = start
    for op, size in ops:
        if op == _REF_SKIP:
            segments += [(first, ref - 1)] if ref > first else []
            first = ref + size
        ref += size if op in _REF_OPS else 0
    return segments + ([(first, ref - 1)] if ref > first else [])
