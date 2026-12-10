"""Reads at the origin of the circular genome (TASKS.md H4).

rCRS position 16569 is followed by position 1. A read of a molecule across the origin is
written by a linear aligner either clipped at the contig's end (its bases across the
origin say nothing) or, by tools that map to a circular or extended reference and move
the reads back (CircularMapper), as an alignment running past 16569: its bases there are
positions 1 onwards. Where no read shows the origin, its positions are not observed.
"""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.core.damage import DamageFilter
from evehap.core.indels import right_align_deletion, right_align_insertion
from tests.test_adapters.test_bam_indels import _manual
from tests.truth.bam_writer import _header
from tests.truth.haplotype import rcrs_sequence

R = rcrs_sequence()
LAST = len(R)
# A sample with 10C (rCRS 10 is T), read by reads starting at 16520 (0-based 16519)
VARIANT = 10
MOLECULE = R[: VARIANT - 1] + "C" + R[VARIANT:]
START = LAST - 50
PAST_END = 30
READS = 6


def _past_end_reads() -> list[tuple[int, list[tuple[int, int]], str]]:
    """Reads of 50 bases up to 16569 and PAST_END more, aligned as one match run."""
    bases = MOLECULE[START:] + MOLECULE[:PAST_END]
    return [(START, [(0, len(bases))], bases)] * READS


@pytest.mark.parametrize(
    "options", [{}, {"damage_filter": DamageFilter()}], ids=["pileup", "per read"]
)
def test_a_read_running_past_16569_shows_positions_from_1(tmp_path: Path, options: dict) -> None:
    """Its bases past the contig's end were dropped, so 10C was not seen."""
    path = _manual(tmp_path / "past.bam", _past_end_reads())
    profile = BAMAdapter().extract_profile(path, **options)
    assert profile.get_allele(VARIANT) == "C"


def test_a_read_running_past_16569_covers_positions_from_1(tmp_path: Path) -> None:
    path = _manual(tmp_path / "past.bam", _past_end_reads())
    profile = BAMAdapter().extract_profile(path)
    assert set(range(1, PAST_END + 1)) <= profile.covered_positions


def test_a_read_running_past_16569_is_counted_once_at_16569(tmp_path: Path) -> None:
    path = _manual(tmp_path / "past.bam", _past_end_reads())
    profile = BAMAdapter().extract_profile(path)
    assert profile.observations[LAST].depth == READS


def test_bases_soft_clipped_across_the_origin_say_nothing(tmp_path: Path) -> None:
    """A linear aligner clips the molecule's bases past 16569: they are not read, so
    position 10 is not observed rather than read as rCRS."""
    bases = MOLECULE[START:] + MOLECULE[:PAST_END]
    reads = [(START, [(0, LAST - START), (4, PAST_END)], bases)] * READS
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "clip.bam", reads))
    assert VARIANT not in profile.covered_positions


# Reads over 101-16450 only
LINEAR_READS = [(s, [(0, 100)], R[s : s + 100]) for s in range(100, 16351, 50)]


def test_positions_no_read_shows_at_the_origin_are_not_observed(tmp_path: Path) -> None:
    """The origin's positions are uncovered, not read as rCRS."""
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "linear.bam", LINEAR_READS))
    assert not {1, 100, 16451, LAST} & profile.covered_positions


def test_coverage_counts_only_positions_a_read_shows(tmp_path: Path) -> None:
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "linear.bam", LINEAR_READS))
    shown = [p for p in range(101, 16451) if R[p - 1] != "N"]  # rCRS 3107 is N
    assert profile.coverage_fraction() == pytest.approx(len(shown) / LAST)


def test_a_deletion_at_the_origin_cannot_be_seen_by_reads_clipped_there(tmp_path: Path) -> None:
    """A molecule without one of the Gs at 16569/1 (placed at 1d): a linear aligner
    writes the G it keeps at 16569 for reads ending there and at 1 for reads starting
    there, so the reads are rCRS at both. eveHap reads what they show; neither bundled
    tree has a deletion there."""
    molecule = R[:-1]  # 16568 T, then 1 G
    ending = molecule[START - 1 :] + molecule[: PAST_END + 1]
    starting = molecule[-PAST_END:] + molecule[:50]
    reads = [(START - 1, [(0, 51), (4, PAST_END)], ending)] * READS
    reads += [(0, [(4, PAST_END), (0, 50)], starting)] * READS
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "clipped.bam", reads))
    assert [profile.get_allele(p) for p in (LAST, 1)] == ["G", "G"]


@pytest.mark.parametrize("shift", [1, 8000])
def test_reads_aligned_to_a_rotated_reference_are_refused(tmp_path: Path, shift: int) -> None:
    """A reference of rCRS's length whose origin is elsewhere (GATK's mitochondrial
    pipeline aligns to chrM shifted by 8000 bases) and no M5 to tell it: read as rCRS,
    most positions differed from it and the call was a haplogroup."""
    rotated = R[shift:] + R[:shift]
    reads = [(s, [(0, 100)], rotated[s : s + 100]) for s in range(0, LAST - 100, 50)]
    with pytest.raises(ValueError, match="differ from rCRS"):
        BAMAdapter().extract_profile(_manual(tmp_path / "rotated.bam", reads))


# --- indels in the part of a read aligned past 16569 ---

#: The pileup, and the per-read count (``_count_reads``) that ``--damage-filter`` reads with
PATHS = [{}, {"damage_filter": DamageFilter()}]
PATH_IDS = ["pileup", "per read"]


def _deleted(profile) -> list[int]:
    return sorted(p for p, o in profile.observations.items() if o.major_allele == "-")


@pytest.mark.parametrize("options", PATHS, ids=PATH_IDS)
def test_a_deletion_past_16569_is_read_at_its_position_from_1(
    tmp_path: Path, options: dict
) -> None:
    """Positions 21-22 deleted in reads running past the end: it raised IndexError."""
    bases = R[START:] + R[:20] + R[22:60]
    reads = [(START, [(0, 70), (2, 2), (0, 38)], bases)] * READS
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "d.bam", reads), **options)
    first, last = right_align_deletion(21, 22, R)
    assert _deleted(profile) == list(range(first, last + 1))


@pytest.mark.parametrize("options", PATHS, ids=PATH_IDS)
def test_an_insertion_past_16569_is_read_at_its_anchor_from_1(
    tmp_path: Path, options: dict
) -> None:
    """T inserted after 20 in reads running past the end: it raised IndexError."""
    bases = R[START:] + R[:20] + "T" + R[20:60]
    reads = [(START, [(0, 70), (1, 1), (0, 40)], bases)] * READS
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "i.bam", reads), **options)
    anchor, inserted = right_align_insertion(20, "T", R)
    assert profile.insertions == {anchor: inserted}


@pytest.mark.parametrize("options", PATHS, ids=PATH_IDS)
def test_a_deletion_across_the_origin_in_one_read_is_called(tmp_path: Path, options: dict) -> None:
    """16569 and 1 deleted inside one read: it raised IndexError, then both positions
    were left unobserved, no indel region lying across the contig's end (TASKS.md H9)."""
    bases = R[START : LAST - 1] + R[1:60]
    reads = [(START, [(0, 49), (2, 2), (0, 59)], bases)] * READS
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "x.bam", reads), **options)
    assert _deleted(profile) == [1, LAST]


@pytest.mark.parametrize("options", PATHS, ids=PATH_IDS)
def test_a_deletion_across_the_origin_in_one_read_leaves_the_rest_read(
    tmp_path: Path, options: dict
) -> None:
    bases = R[START : LAST - 1] + R[1:60]
    reads = [(START, [(0, 49), (2, 2), (0, 59)], bases)] * READS
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "x.bam", reads), **options)
    assert set(range(10, 50)) <= profile.covered_positions


def _filtered_reads(path: Path, reason: str) -> str:
    """The past-end reads, each failing one filter: mapping quality, base quality, or
    marked a duplicate."""
    bases = MOLECULE[START:] + MOLECULE[:PAST_END]
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k in range(READS):
            read = pysam.AlignedSegment(out.header)
            read.query_name, read.query_sequence = f"r{k}", bases
            read.reference_id, read.reference_start = 0, START
            read.mapping_quality = 0 if reason == "mapping quality" else 60
            read.cigartuples = [(0, len(bases))]
            quality = "#" if reason == "base quality" else "I"
            read.query_qualities = pysam.qualitystring_to_array(quality * len(bases))
            read.flag = 1024 if reason == "duplicate" else 0
            out.write(read)
    pysam.index(str(path))
    return str(path)


@pytest.mark.parametrize("reason", ["mapping quality", "base quality", "duplicate"])
@pytest.mark.parametrize("options", PATHS, ids=PATH_IDS)
def test_the_read_filters_drop_bases_past_16569(tmp_path: Path, options: dict, reason: str) -> None:
    profile = BAMAdapter().extract_profile(_filtered_reads(tmp_path / "f.bam", reason), **options)
    assert VARIANT not in profile.covered_positions


# --- review: support for a deletion across the end, insertions at the end ---

CLEAN_PAST_END = 40
ACROSS_READ = (START, [(0, 49), (2, 2), (0, 59)], R[START : LAST - 1] + R[1:60])


def test_one_read_deleting_across_the_origin_is_an_error_among_many(tmp_path: Path) -> None:
    """One read deleting 16569 and 1 among 40 that do not is a sequencing error: it left
    both positions unobserved at any depth."""
    reads = _past_end_reads() * (CLEAN_PAST_END // READS) + [ACROSS_READ]
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "e.bam", reads))
    assert {LAST, 1} <= profile.covered_positions


@pytest.mark.parametrize("base", ["T", "G", "A"])
@pytest.mark.parametrize("options", PATHS, ids=PATH_IDS)
def test_an_insertion_between_16569_and_1_is_called(
    tmp_path: Path, options: dict, base: str
) -> None:
    """Reads aligned past the end with a base inserted after 16569: no indel region
    reached past the end, so the insertion was unknown (TASKS.md H9)."""
    bases = R[START:] + base + R[:60]
    reads = [(START, [(0, 50), (1, 1), (0, 60)], bases)] * READS
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "e.bam", reads), **options)
    assert profile.insertions == dict([right_align_insertion(LAST, base, R)])


# Deletions at the origin's edge, as an aligner of reads running past the end writes
# them: (the reads' bases, CIGAR, first and last deleted); 16569 and 1 are both G
EDGE_DELETIONS = {
    "1d": (R[START:] + R[1:60], [(0, 50), (2, 1), (0, 59)], (1, 1)),
    "16569d": (R[START : LAST - 1] + R[:60], [(0, 49), (2, 1), (0, 60)], (LAST, LAST)),
    "16567-16569d": (R[START : LAST - 3] + R[:60], [(0, 47), (2, 3), (0, 60)], (LAST - 2, LAST)),
}


@pytest.mark.parametrize("written", EDGE_DELETIONS, ids=list(EDGE_DELETIONS))
@pytest.mark.parametrize("options", PATHS, ids=PATH_IDS)
def test_a_deletion_at_the_origin_s_edge_is_called(
    tmp_path: Path, options: dict, written: str
) -> None:
    """Its region stopped at the contig's end, where the reads' deletion is: no read
    spanned it and the deleted positions came out unobserved (TASKS.md H9)."""
    bases, cigar, deleted = EDGE_DELETIONS[written]
    reads = [(START, cigar, bases)] * READS
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "e.bam", reads), **options)
    first, last = right_align_deletion(*deleted, R)
    assert _deleted(profile) == sorted((p - 1) % LAST + 1 for p in range(first, last + 1))


def test_reads_past_the_end_and_from_1_are_each_counted_once(tmp_path: Path) -> None:
    """21-22 deleted, read by 3 reads past the end and 3 starting at 1."""
    past = (START, [(0, 70), (2, 2), (0, 38)], R[START:] + R[:20] + R[22:60])
    from_1 = (0, [(0, 20), (2, 2), (0, 38)], R[:20] + R[22:60])
    reads = [past] * 3 + [from_1] * 3
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "m.bam", reads))
    first, _ = right_align_deletion(21, 22, R)
    assert profile.observations[first].depth == 6


# --- insertion windows across the origin (TASKS.md H9) ---


def test_reads_running_past_16569_show_no_insertion_after_it(tmp_path: Path) -> None:
    """Anchor 16569's window runs on to 1: after the reads' bases past the end were
    counted at 1 onwards, no read segment spanned it, so every BAM whose reads run past
    the end (CircularMapper's) had an unknown insertion there."""
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "past.bam", _past_end_reads()))
    assert [profile.inserted_bases(a) for a in (LAST - 1, LAST, 1, 2)] == ["", "", "", ""]


def test_reads_starting_at_1_cannot_tell_an_insertion_after_1(tmp_path: Path) -> None:
    """A G inserted after 1 may be written after 16568 (16569 and 1 are both G): a read
    starting at 1 shows the same bases whether or not it is there. The window at anchor
    1 stopped at 1, so such reads read it as none."""
    reads = [(0, [(0, 60)], R[:60])] * READS
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "from1.bam", reads))
    assert [profile.inserted_bases(a) for a in (1, 2, 3, 4)] == [None] * 4
    assert profile.inserted_bases(10) == ""


@pytest.mark.parametrize("options", PATHS, ids=PATH_IDS)
def test_reads_starting_at_1_cannot_tell_an_insertion_there_in_an_indel_region(
    tmp_path: Path, options: dict
) -> None:
    """With 3 deleted, anchors 1-4 lie in its region, where the contig's start counted as
    a read end: reads clipped at 1 read them as no insertion, while outside a region
    they are unknown. The deletion is still read."""
    reads = [(0, [(0, 2), (2, 1), (0, 57)], R[:2] + R[3:60])] * 20
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "d3.bam", reads), **options)
    assert [profile.inserted_bases(a) for a in (1, 2, 3, 4)] == [None] * 4
    assert _deleted(profile) == [3]


# --- a region across the origin and one just after 1 (review of H9) ---

# G inserted after 1 and A after 2 (read as GA after 1), by reads aligned past the end
BESIDE = R[START:] + R[0] + "G" + R[1] + "A" + R[2:60]
BESIDE_ACROSS = (START, [(0, 51), (1, 1), (0, 1), (1, 1), (0, 58)], BESIDE)
# The same molecule read from 1 by a linear aligner: the inserted G clipped, the A after 2
BESIDE_CLIPPED = (0, [(4, 1), (0, 2), (1, 1), (0, 57)], "G" + R[0:2] + "A" + R[2:59])


@pytest.mark.parametrize(("reads", "min_depth"), [(1, 2), (2, 3), (3, 5)])
def test_reads_past_the_end_vote_once_beside_the_origin(
    tmp_path: Path, reads: int, min_depth: int
) -> None:
    """The region across the origin and the one after 1 were read apart, and the reads
    past the end voted in both: 1.1GA was called from fewer reads than --min-depth."""
    path = _manual(tmp_path / "b.bam", [BESIDE_ACROSS] * reads)
    profile = BAMAdapter(min_depth=min_depth).extract_profile(path)
    assert profile.inserted_bases(1) is None


@pytest.mark.parametrize("clipped", [0, 6, 60])
def test_reads_clipped_at_1_do_not_outvote_reads_past_the_end(tmp_path: Path, clipped: int) -> None:
    """Reads clipped at 1 cannot tell the G inserted at the origin: with 60 of them,
    the region after 1 read the insertion as A after 2 and none after 1."""
    reads = [BESIDE_ACROSS] * READS + [BESIDE_CLIPPED] * clipped
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "b.bam", reads))
    assert profile.insertions == {1: "GA"}


def test_a_run_the_sample_lengthens_across_the_origin_widens_the_window(tmp_path: Path) -> None:
    """With 16567G and 16568G, 16567-1 are four Gs: a G inserted after 1 may be written
    after 16566, so reads starting at 16567 cannot tell it. The sample's window stopped at
    1 and the rCRS window (from 16567) was kept."""
    molecule = R[: LAST - 3] + "GG" + R[LAST - 1 :]
    bases = molecule[LAST - 3 :] + molecule[:60]
    reads = [(LAST - 3, [(0, len(bases))], bases)] * READS
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "g.bam", reads))
    assert [profile.get_allele(p) for p in (LAST - 2, LAST - 1)] == ["G", "G"]
    assert profile.inserted_bases(1) is None
    assert profile.inserted_bases(10) == ""


# --- the same on CircularMapper's elongated rCRS (before RealignSAMFile) ---

ELONGATION = 500


def _on_elongated(path: Path, reads: list[tuple[int, list[tuple[int, int]], str]]) -> str:
    """Reads on a contig of rCRS and its first ELONGATION bases again (17,069 bp)."""
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chrM", "LN": LAST + ELONGATION}],
    }
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, (start, cigar, seq) in enumerate(sorted(reads)):
            read = pysam.AlignedSegment(out.header)
            read.query_name, read.query_sequence = f"r{k}", seq
            read.reference_id, read.reference_start = 0, start
            read.mapping_quality, read.cigartuples = 60, cigar
            read.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            out.write(read)
    pysam.index(str(path))
    return str(path)


@pytest.mark.parametrize("written", EDGE_DELETIONS, ids=list(EDGE_DELETIONS))
def test_a_deletion_at_the_origin_s_edge_is_called_on_the_elongated_rcrs(
    tmp_path: Path, written: str
) -> None:
    bases, cigar, deleted = EDGE_DELETIONS[written]
    profile = BAMAdapter().extract_profile(
        _on_elongated(tmp_path / "e.bam", [(START, cigar, bases)] * READS)
    )
    first, last = right_align_deletion(*deleted, R)
    assert _deleted(profile) == sorted((p - 1) % LAST + 1 for p in range(first, last + 1))


@pytest.mark.parametrize("base", ["T", "G"])
def test_an_insertion_between_16569_and_1_is_called_on_the_elongated_rcrs(
    tmp_path: Path, base: str
) -> None:
    bases = R[START:] + base + R[:60]
    reads = [(START, [(0, 50), (1, 1), (0, 60)], bases)] * READS
    profile = BAMAdapter().extract_profile(_on_elongated(tmp_path / "e.bam", reads))
    assert profile.insertions == dict([right_align_insertion(LAST, base, R)])


def test_reads_on_the_elongated_rcrs_show_no_insertion_at_the_origin(tmp_path: Path) -> None:
    profile = BAMAdapter().extract_profile(_on_elongated(tmp_path / "e.bam", _past_end_reads()))
    assert [profile.inserted_bases(a) for a in (LAST - 1, LAST, 1, 2, 3, 4)] == [""] * 6


def test_a_region_after_1_read_apart_from_the_one_across_the_origin_is_read_from_every_read(
    tmp_path: Path,
) -> None:
    """A G between 16569 and 1 and 13-27d: the deletion's region was moved past 16569 to
    be joined to the insertion's, read apart (too wide), and stayed there, so only the
    4 reads past the end counted, not the 30 from 1."""
    molecule = R[START:] + "G" + R[:12] + R[27:90]
    across = [(START, [(0, 50), (1, 1), (0, 12), (2, 15), (0, 63)], molecule)] * 4
    linear = [(0, [(0, 12), (2, 15), (0, 63)], R[:12] + R[27:90])] * 30
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "a.bam", across + linear))
    assert {p: profile.observations[p].depth for p in (13, 20, 27, 28)} == dict.fromkeys(
        (13, 20, 27, 28), 34
    )
    assert profile.insertions == {1: "G"}


@pytest.mark.parametrize("options", PATHS, ids=PATH_IDS)
def test_an_insertion_reads_from_1_show_away_from_the_origin_is_called(
    tmp_path: Path, options: dict
) -> None:
    """T after 4 (GATC T ACAG) cannot be written across the origin: reads from 1 tell
    it. Making every anchor 1-4 in such a region unknown lost it."""
    molecule = R[:4] + "T" + R[4:80]
    reads = [(0, [(0, 4), (1, 1), (0, 76)], molecule)] * 30
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "t.bam", reads), **options)
    assert profile.insertions == {4: "T"}
    assert [profile.inserted_bases(a) for a in (1, 2, 3)] == [None] * 3
