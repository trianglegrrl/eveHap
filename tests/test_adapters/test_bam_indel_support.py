"""An indel few reads carry is an error in those reads, not a region.

The reader counts a region around an indel again from the reads spanning it
(``evehap.adapters.bam_indels``). Seeded from every read carrying any indel, random
sequencing indels chained regions hundreds of bases long that no read spans, and every
position in them went unobserved: rCRS reads at depth 2000 with 5% of them carrying one
random deletion called NA. A region is now seeded only by an indel enough reads carry
(``MIN_INDEL_READS``, ``MIN_INDEL_SHARE``), so a position where no such indel exists
reads as the plain pileup does, whatever indels single reads carry.

Reads are simulated: a sample with a few substitutions, cut into reads, each read
carrying its own random one-base indels (``_sprinkled``).
"""

from __future__ import annotations

import random
import tracemalloc
from collections import Counter
from collections.abc import Callable, Iterable, Sequence
from pathlib import Path

import pysam
import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.bam_indel_regions import (
    _is_spanned,
    _merged,
    _spanning,
    _support_depths,
    _widened,
)
from evehap.adapters.bam_indels import (
    JOINED_REGION_WIDTH,
    MAX_REGION_WIDTH,
    IndelCounts,
    ReadFilters,
    count_indel_regions,
    indel_regions,
)
from evehap.core.profile import AlleleProfile
from tests.test_adapters.test_bam_indels import _manual
from tests.truth.bam_writer import (
    Column,
    _header,
    _write_read,
    alignment_columns,
    left_aligned_columns,
)
from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence

# The stretch of rCRS the reads cover (1-based, inclusive), and their length
FIRST, LAST = 1000, 1600
READ_LENGTH = 100
# The sample: rCRS with these substitutions (in the reads' stretch)
SUBSTITUTIONS = ((1018, "A"), (1243, "C"), (1438, "A"), (1500, "T"))
# Indels sprinkled per read base, and depths read at
RATES = (0.0001, 0.001, 0.01)
DEPTHS = (30, 300, 3000)
BASES = "ACGT"


def _sample_columns() -> tuple[Column, ...]:
    hap = Haplotype("s", SUBSTITUTIONS, (), (), ())
    return alignment_columns(hap)[FIRST - 1 : LAST]


def _sprinkled(
    window: Sequence[Column], rate: float, rng: random.Random
) -> tuple[list[Column], list[int]]:
    """The read with a random one-base deletion or insertion at each base with
    ``rate``, between two aligned bases and never beside another, and the positions
    it deletes."""
    out: list[Column] = [window[0]]
    deleted: list[int] = []
    for k in range(1, len(window) - 1):
        pos, base = window[k]
        beside = out[-1][0] is None or out[-1][1] is None
        if beside or rng.random() >= rate:
            out.append((pos, base))
        elif rng.random() < 0.5:
            out.append((pos, None))
            deleted.append(pos or 0)
        else:
            out += [(None, rng.choice(BASES)), (pos, base)]
    return out + [window[-1]], deleted


def _write(path: Path, windows: Sequence[Sequence[Column]]) -> str:
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, window in enumerate(sorted(windows, key=lambda w: w[0][0] or 0)):
            _write_read(out, k, window, bool(k % 2))
    pysam.index(str(path))
    return str(path)


def _bams(tmp_path: Path, depth: int, rate: float) -> tuple[str, str, Counter]:
    """(reads without indels, the same reads with indels sprinkled, reads deleting
    each position)."""
    rng = random.Random(depth * 7 + int(rate * 1e6))
    columns = _sample_columns()
    starts = [
        rng.randrange(len(columns) - READ_LENGTH + 1)
        for _ in range(depth * len(columns) // READ_LENGTH)
    ]
    clean = [columns[s : s + READ_LENGTH] for s in starts]
    noisy: list[list[Column]] = []
    deleted: Counter[int] = Counter()
    for window in clean:
        read, gone = _sprinkled(window, rate, rng)
        noisy.append(read)
        deleted.update(gone)
    return _write(tmp_path / "clean.bam", clean), _write(tmp_path / "noisy.bam", noisy), deleted


def _shown(profile: AlleleProfile, position: int) -> tuple:
    obs = profile.observations.get(position)
    alleles = obs.alleles if obs is not None else None
    depth = obs.depth if obs is not None else 0
    return (
        alleles,
        depth,
        position in profile.unobserved_positions,
        profile.inserted_bases(position),
    )


@pytest.mark.parametrize("rate", RATES)
@pytest.mark.parametrize("depth", DEPTHS)
def test_indels_single_reads_carry_leave_the_pileup_as_it_was(
    tmp_path: Path, depth: int, rate: float
) -> None:
    """Every position reads as without the sprinkled indels, but for the reads that
    delete it (a deleted base is not counted by the pileup): the same alleles, the
    same depth less those reads, and no insertion."""
    clean_path, noisy_path, deleted = _bams(tmp_path, depth, rate)
    clean = BAMAdapter().extract_profile(clean_path)
    noisy = BAMAdapter().extract_profile(noisy_path)
    differ = []
    for position in range(FIRST, LAST + 1):
        alleles, depth_clean, unobserved, inserted = _shown(clean, position)
        expected = (alleles, depth_clean - deleted[position], unobserved, inserted)
        if _shown(noisy, position) != expected:
            differ.append((position, expected, _shown(noisy, position)))
    assert differ == []
    assert noisy.insertions == {}


# B4'5's 8281-8289d, read alone in a sample that is rCRS elsewhere
DELETED = tuple(range(8281, 8290))


def _deletion_reads(tmp_path: Path, carrying: int, without: int) -> AlleleProfile:
    """``carrying`` reads with DELETED and ``without`` reads of rCRS, each spanning it."""
    deleting = alignment_columns(Haplotype("s", (), DELETED, (), ()))
    plain = alignment_columns(Haplotype("s", (), (), (), ()))
    windows = [deleting[8200:8380]] * carrying + [plain[8200:8380]] * without
    return BAMAdapter().extract_profile(_write(tmp_path / "s.bam", windows))


def _alleles(profile: AlleleProfile) -> list:
    return [profile.get_allele(p) for p in DELETED]


@pytest.mark.parametrize("without", [0, 1])
def test_one_read_is_evidence_at_depth_one_and_two(tmp_path: Path, without: int) -> None:
    """``--min-depth`` is 1: one read of one shows the deletion; one of two leaves the
    deleted positions a mixture (unobserved), not rCRS read from the other read."""
    profile = _deletion_reads(tmp_path, 1, without)
    assert _alleles(profile) == (["-"] * len(DELETED) if without == 0 else [None] * len(DELETED))


def test_one_read_of_three_carrying_an_indel_is_an_error_in_that_read(tmp_path: Path) -> None:
    profile = _deletion_reads(tmp_path, 1, 2)
    assert _alleles(profile) == [rcrs_base(p) for p in DELETED]
    assert {profile.observations[p].depth for p in DELETED} == {2}


@pytest.mark.parametrize(
    ("carrying", "without", "read_apart"), [(2, 18, False), (3, 17, True), (2, 8, True)]
)
def test_an_indel_needs_a_share_of_the_reads_to_be_read(
    tmp_path: Path, carrying: int, without: int, read_apart: bool
) -> None:
    """Below MIN_INDEL_SHARE (2 of 20) the deleted positions read as the other reads
    show them; at it (3 of 20, 2 of 10) the region is read, and the reads disagree."""
    profile = _deletion_reads(tmp_path, carrying, without)
    expected = [None] * len(DELETED) if read_apart else [rcrs_base(p) for p in DELETED]
    assert _alleles(profile) == expected


def rcrs_base(position: int) -> str:
    return alignment_columns(Haplotype("s", (), (), (), ()))[position - 1][1] or ""


@pytest.mark.parametrize(
    ("regions", "read", "too_wide"),
    [
        ([(100, 115), (120, 129)], [(100, 129)], []),  # near: read as one, 30 wide
        ([(100, 115), (121, 130)], [(100, 115), (121, 130)], []),  # 5 apart: 31 wide joined
        ([(100, 115), (120, 135)], [(100, 135)], []),  # 4 apart: no anchor between
        ([(100, 120), (120, 140)], [(100, 140)], []),  # touching
        ([(100, 110), (105, 140)], [], [(100, 140)]),  # joined with a wider one after it
        ([(100, 120), (110, 135)], [(100, 135)], []),  # overlapping: cannot be read apart
        ([(100, 129), (125, 154), (150, 165)], [], [(100, 165)]),  # overlapping, 66 wide
        ([(100, 140)], [], [(100, 140)]),  # one alone wider than the cap
        ([(100, 140), (130, 135)], [], [(100, 140)]),  # joined with one wider than the cap
    ],
)
def test_no_region_is_wider_than_the_caps(regions: list, read: list, too_wide: list) -> None:
    assert MAX_REGION_WIDTH == 30
    assert JOINED_REGION_WIDTH == 60
    assert _merged(regions) == (read, too_wide)


@pytest.mark.parametrize(
    ("regions", "read"),
    [
        ([(100, 120), (110, 135)], [(100, 135)]),  # overlapping, 36 wide
        ([(100, 120), (120, 140)], [(100, 140)]),  # sharing one position
        ([(100, 110), (105, 125)], [(100, 125)]),  # overlapping, no wider than the cap
        ([(100, 115), (120, 135)], [(100, 115), (120, 135)]),  # 4 apart: read apart
    ],
)
def test_overlapping_regions_are_read_as_one_however_few_reads_span_them(
    regions: list, read: list
) -> None:
    """Overlapping regions cannot be read apart. However few reads span the joined
    region, it is read from them: with 50-base reads, only those carrying B's deletion
    and a private 8250-8268d span 8248-8293, a small share of the reads covering it, and
    B4'5 was read from them (R+16189 when such a region was too wide to read)."""
    assert _merged(regions, lambda _: False, spans=lambda _: 100) == (read, [])


SPANS_8297 = {(8270, 8291): 8, (8292, 8304): 127, (8270, 8304): 2}
SPANS_8296 = {(8270, 8292): 1, (8293, 8304): 20, (8270, 8304): 1}


@pytest.mark.parametrize(
    ("cores", "spans", "read"),
    [
        # B's (8270-8290) and 8297-8301d's (8295-8302), each widened into the run AGAG
        # between them; more 36-base reads span each apart than together: read apart,
        # the earlier keeping the positions both were widened over
        ([(8270, 8290), (8295, 8302)], SPANS_8297, [(8270, 8291), (8292, 8304)]),
        # 8296-8303d placed 5' reaches 8292: no read spans B's region without spanning
        # both, and B is read from the reads spanning them
        ([(8270, 8292), (8295, 8302)], SPANS_8296, [(8270, 8304)]),
        ([(8270, 8293), (8293, 8302)], SPANS_8297, [(8270, 8304)]),  # the indels' own overlap
    ],
)
def test_regions_overlapping_only_where_widened_are_read_apart_if_more_reads_span_them(
    cores: list, spans: dict, read: list
) -> None:
    widened = [(8270, 8293), (8292, 8304)]
    core = dict(zip(widened, cores, strict=True))
    assert _merged(widened, lambda _: False, core.__getitem__, spans.__getitem__) == (read, [])
    joined: tuple[list[tuple[int, int]], list[tuple[int, int]]] = ([(8270, 8304)], [])
    assert _merged(widened, lambda _: True, core.__getitem__, spans.__getitem__) == joined


def _few_span_joined(region: tuple) -> int:
    """1 read spans a joined region (100-120 or wider), 50 span any other."""
    return 1 if region[0] == 100 and region[1] >= 120 else 50


def test_regions_overlapping_only_where_widened_are_one_if_no_wider_than_the_cap() -> None:
    """Joined no wider than MAX_REGION_WIDTH (100-120), regions overlapping only where
    widened are read as one however few reads span them, as near regions are."""
    widened = [(100, 110), (108, 120)]
    core = {(100, 110): (100, 105), (108, 120): (112, 118)}
    assert _merged(widened, lambda _: False, core.__getitem__, _few_span_joined) == (
        [(100, 120)],
        [],
    )


def test_a_region_joining_a_group_grows_the_group_s_core() -> None:
    """Three regions: the first two (100-110, 108-118) join, no wider than the cap; the
    third (115-135) overlaps the second's core (108-118) at 117-118, so it cannot be
    read apart from the group however few reads span it: the group's core reaches the
    second's end, not only the first's (105)."""
    widened = [(100, 110), (108, 118), (115, 135)]
    core = {(100, 110): (100, 105), (108, 118): (108, 118), (115, 135): (117, 130)}
    assert _merged(widened, lambda _: False, core.__getitem__, _few_span_joined) == (
        [(100, 135)],
        [],
    )


def test_the_core_of_a_region_several_indels_are_widened_to_is_all_of_theirs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """992d and 992-993d (rCRS 992 T, then AAAAAA at 993-998) are both widened across the
    run to 991-999; their own regions are 991-993 and 991-994. The region's core, by
    which overlapping regions are read apart (``_merged``), is both: 991-994, whichever
    indel is seen last (992d here, its reads starting later)."""

    def deleted(start: int, size: int) -> tuple[int, list[tuple[int, int]], str]:
        ref = rcrs_sequence()
        before, after = 991 - start, 80 - (991 - start)
        cigar = [(0, before), (2, size), (0, after)]
        return start, cigar, ref[start:991] + ref[991 + size : 991 + size + after]

    reads = [deleted(s, 2) for s in range(940, 950)] + [deleted(s, 1) for s in range(950, 960)]
    cores: dict[tuple[int, int], tuple[int, int]] = {}

    def merged(regions: Iterable, spanned: Callable, core: Callable, spans: Callable) -> tuple:
        regions = list(regions)
        cores.update((region, core(region)) for region in regions)
        return _merged(regions, spanned, core, spans)

    monkeypatch.setattr("evehap.adapters.bam_indel_regions._merged", merged)
    with pysam.AlignmentFile(_manual(tmp_path / "s.bam", reads)) as bam:
        found = indel_regions(bam, "chrM", 16569, ReadFilters(lambda _: True, 0))
    assert found[4] == [("-", 993, "TA"), ("-", 992, "T")]
    assert cores == {(991, 999): (991, 994)}


def test_one_read_of_those_that_can_tell_is_evidence_at_low_depth(tmp_path: Path) -> None:
    """A5b's 960.1C with 961C (a run of Cs 956-965): of three reads covering 960, two
    end inside the run, aligned without a gap (a mismatch at 961), and cannot tell its
    length. The one that spans it is all the evidence there is, so the insertion is
    read from it: the share counted is of the reads spanning the indel's region, not of
    those covering it."""
    hap = Haplotype("s", ((961, "C"),), (), ((960, "C"),), ())
    sample = hap.sequence()
    spanning = (900, [(0, 60), (1, 1), (0, 70)], sample[900:1031])
    inside = [(start, [(0, 963 - start)], sample[start:963]) for start in (880, 885)]
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "s.bam", [spanning, *inside]))
    assert profile.inserted_bases(960) == "C"


def _set(window: list[Column], position: int, base: str | None) -> None:
    window[next(i for i, (pos, _) in enumerate(window) if pos == position)] = (position, base)


def test_an_indel_too_few_reads_in_a_region_carry_is_an_error_there_too(tmp_path: Path) -> None:
    """T2f read from 13 reads spanning its region, its deletion written where BWA writes
    it (8270-8278d) or where the tree does (8281-8289d), so the region is 8269-8293. One
    read has a C fewer in the run of Cs 8281-8285 and one a G at 8285. One read of 13
    is below MIN_INDEL_SHARE: as outside a region, its deletion is an error in it and not
    a vote, so 8285 is C (11 of 12 votes), not a mixture that kept T2f from being read
    in the tree's notation (it was called T2+16189)."""
    tree = alignment_columns(all_haplotypes("rcrs")["T2f"])
    left = left_aligned_columns(tree)
    start = next(i for i, (pos, _) in enumerate(tree) if pos == 8200)
    windows = [list((left if k % 2 else tree)[start + k : start + k + 150]) for k in range(13)]
    _set(windows[1], 8285, None)
    _set(windows[3], 8285, "G")
    profile = BAMAdapter().extract_profile(_write(tmp_path / "s.bam", windows))
    assert profile.get_allele(8285) == "C"
    assert profile.observations[8285].depth == 12


@pytest.mark.parametrize(
    ("sample", "region", "widened"),
    [
        # the region's last base is in the run CACACA: widened across it and one more
        ("AGTCAGTCACACATTGG", (2, 9), (2, 14)),
        # the mirror: its first base is in the run ACACAC
        ("GGTTACACACTGACTGA", (9, 16), (4, 16)),
        # no repeat at either edge
        ("AGTCAGTCATGCATTGA", (4, 9), (4, 9)),
    ],
)
def test_a_region_is_widened_across_a_run_at_either_edge(
    sample: str, region: tuple, widened: tuple
) -> None:
    """A read misaligned in a run beside a region shows the run's bases shifted, and
    anchored inside the run it would count. On the 3' side this is AGAG at 8289-8292
    beside the 9-base deletion of T2f and M1a1d: with no widening there, reads misaligned
    in it counted for the region, and M1a1d (RSRS tree, long reads at depth 30) was
    called M1a1+16093; no test failed."""
    assert _widened(region, sample) == widened


def _gg_reads(errors: int) -> list:
    """Twenty reads deleting 3001-3002 (GG, between A and A), ``errors`` of them with
    3003-3008 misread as GGGGGG: the deleted GG then seems to repeat 3' of it."""
    reference = rcrs_sequence()
    reads = []
    for k in range(20):
        after = reference[3002:3062]
        if k < errors:
            after = "GGGGGG" + after[6:]
        start = 2940 + k
        reads.append((start, [(0, 3000 - start), (2, 2), (0, 60)], reference[start:3000] + after))
    return reads


def test_one_read_s_errors_do_not_widen_an_indel_s_region(tmp_path: Path) -> None:
    """A read's own run beside an indel widens its region, but only where enough of the
    reads carrying the indel show it (``_is_supported``). Read errors in one read in
    20000 widened 16195-16200d's region at d20000 past MAX_REGION_WIDTH, and 23
    positions went unobserved."""
    filters = ReadFilters(lambda _: True, 0)
    regions = []
    for errors in (0, 1):
        with pysam.AlignmentFile(_manual(tmp_path / f"{errors}.bam", _gg_reads(errors))) as bam:
            regions.append(indel_regions(bam, "chrM", 16569, filters)[0])
    assert regions[1] == regions[0] == [(2999, 3004)]


def test_a_region_s_spanning_reads_count_those_shorter_than_it_inside_it() -> None:
    """``_spanning`` takes the reads ending inside a region out of those covering its
    first position, and adds back those starting and ending inside it, which are not
    among them; the longest such read is 2 shorter than the region."""
    segments = Counter({(0, 200): 3, (101, 128): 2, (105, 115): 1, (50, 120): 4})
    assert _spanning(segments, 16569, [(101, 130)]) == [3]


@pytest.mark.parametrize(
    ("segments", "spanned"),
    [
        # reads covering the region's first and last positions, but not READ_ANCHOR beyond
        ({(100, 129): 10}, False),
        ({(95, 134): 10}, True),
        # four reads span it, the only ones at its last position; a hundred end inside it
        ({(0, 300): 4, (50, 110): 100}, True),
        # one long read spans it; the 36-base reads covering either end cannot
        ({(0, 300): 1, (75, 110): 20, (120, 155): 20}, False),
        ({(0, 300): 4, (75, 110): 20, (120, 155): 20}, True),
    ],
)
def test_a_region_is_spanned_by_a_share_of_the_reads_at_its_shallower_end(
    segments: dict, spanned: bool
) -> None:
    """``_is_spanned`` (0-based segments; the region 101-130, 1-based): the reads
    reaching READ_ANCHOR positions beyond both ends, as a share (``_is_supported``) of
    those covering its shallower end."""
    assert _is_spanned(Counter(segments), 16569, (101, 130)) is spanned


def test_a_region_too_wide_to_read_takes_its_share_of_its_shallower_end() -> None:
    event = ("-", 200, "A" * 101)
    segments = Counter({(0, 300): 10, (150, 300): 90})
    assert _support_depths(segments, 16569, {event: (100, 200)}) == {event: 10}


def _region_reads(changed: tuple[list, str], reads: int, carrying: int) -> list:
    """``reads`` reads deleting 3001-3002 (GG, seeding region 2999-3004), ``carrying``
    of them as ``changed`` says from 3001 on (CIGAR, bases)."""
    reference = rcrs_sequence()
    plain = ([(2, 2), (0, 60)], reference[3002:3062])
    out = []
    for k in range(reads):
        start = 2940 + k % 20
        cigar, after = changed if k < carrying else plain
        out.append((start, [(0, 3000 - start), *cigar], reference[start:3000] + after))
    return out


def _counted(tmp_path: Path, reads: list) -> IndelCounts:
    path = _manual(tmp_path / "s.bam", reads)
    with pysam.AlignmentFile(path) as bam:
        return count_indel_regions(bam, "chrM", 16569, ReadFilters(lambda _: True, 0))


def test_an_insertion_too_few_of_a_region_s_reads_carry_is_dropped(tmp_path: Path) -> None:
    """One read of 20 inserting a G after 3003 inside the region: an error, and the
    read is out of the vote there."""
    after = rcrs_sequence()[3002:3062]
    inserted = ([(2, 2), (0, 1), (1, 1), (0, 59)], after[0] + "G" + after[1:])
    counts = _counted(tmp_path, _region_reads(inserted, 20, 1))
    assert counts.regions == [(2999, 3004)]
    assert {a: dict(v) for a, v in counts.insertions.items()} == {3003: {"": 19}}


def test_a_deletion_below_the_share_of_a_region_s_reads_is_dropped(tmp_path: Path) -> None:
    """Three reads of 21 delete 3001-3003 (GGA): the A at 3003 is deleted by 3 reads,
    below MIN_INDEL_SHARE of the 21 reads there (3.15), though not of the 18 that show
    a base (2.7)."""
    longer = ([(2, 3), (0, 59)], rcrs_sequence()[3003:3062])
    counts = _counted(tmp_path, _region_reads(longer, 21, 3))
    assert counts.regions == [(2999, 3004)]
    assert counts.counts[3002] == [18, 0, 0, 0, 0]


def _peak_bytes(tmp_path: Path, name: str, reads: list) -> int:
    path = _manual(tmp_path / f"{name}.bam", reads)
    with pysam.AlignmentFile(path) as bam:
        tracemalloc.start()
        try:
            indel_regions(bam, "chrM", 16569, ReadFilters(lambda _: True, 0))
            return tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()


def test_an_indel_one_read_carries_costs_little_memory(tmp_path: Path) -> None:
    """At depth 20000 with sequencing errors, most indels are carried by one read and
    never seed a region; what is kept per indel for its region's edges (``_agreed``)
    cost 31 MB there when each kept a count of edges. Here thousands of reads each carry
    a different one-base deletion (of a base unlike both its neighbours): under 450
    bytes each over the same reads without (f054219, before the counts: 314; with a
    count per indel: 892)."""
    reference = rcrs_sequence()
    starts = [
        s
        for s in range(100, 15100)
        if reference[s + 49] != reference[s + 50] != reference[s + 51] != reference[s + 49]
    ]
    plain = [(s, [(0, 100)], reference[s : s + 100]) for s in starts]
    deleting = [
        (s, [(0, 50), (2, 1), (0, 50)], reference[s : s + 50] + reference[s + 51 : s + 101])
        for s in starts
    ]
    extra = _peak_bytes(tmp_path, "d", deleting) - _peak_bytes(tmp_path, "p", plain)
    assert extra / len(deleting) < 450


def test_an_indel_a_few_reads_carry_costs_little_memory(tmp_path: Path) -> None:
    """Sequencing errors at depth 20000 repeat: one deletion error is carried by a few
    reads, each placing it with its own edges. Here each of about 1900 deletions is
    carried by three reads: under 600 bytes each over the same reads without
    (f054219: 381; with two counts of edges per indel: 1083)."""
    reference = rcrs_sequence()
    starts = [
        s
        for s in range(100, 6100)
        if reference[s + 49] != reference[s + 50] != reference[s + 51] != reference[s + 49]
    ]
    plain = [(s - k, [(0, 100)], reference[s - k : s - k + 100]) for s in starts for k in range(3)]
    deleting = [
        (
            s - k,
            [(0, 50 + k), (2, 1), (0, 50 - k)],
            reference[s - k : s + 50] + reference[s + 51 : s + 101 - k],
        )
        for s in starts
        for k in range(3)
    ]
    extra = _peak_bytes(tmp_path, "d", deleting) - _peak_bytes(tmp_path, "p", plain)
    assert extra / len(starts) < 600
