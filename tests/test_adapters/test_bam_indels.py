"""The BAM/CRAM reader reads the insertions and deletions reads carry (TASKS.md A21).

Before, the reader counted only aligned bases: a deleted position was "not covered" (or,
with the deletion left-aligned by the aligner, the positions the tree deletes read as
reference) and an inserted base was dropped, so a sample was called from BAM as it was
not from FASTA or VCF (a B4 without 16217C: B4'5 from FASTA, R+16189 from BAM).

Reads here are simulated: the sample's alignment to rCRS with each indel left-aligned as
BWA writes it (``tests.truth.bam_writer.left_aligned_columns``), cut into reads.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import replace
from pathlib import Path

import pysam
import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.bam_indels import IndelCounts
from evehap.core.damage import DamageFilter
from evehap.core.profile import AlleleProfile
from tests.truth.bam_writer import (
    _header,
    _trim,
    _write_read,
    alignment_columns,
    left_aligned_columns,
    write_bam,
)
from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence

# PhyloTree's 8281-8289d (B4'5); BWA writes it at 8271-8279
DELETED = tuple(range(8281, 8290))
# 309.1C: one more C in the run 303-309 (BWA writes it after 302)
INSERTION = (309, "C")
# A run start and read length that span both indels' repeats
READ_LENGTH = 150


def _hap(deletions: Sequence[int] = (), insertions: Sequence[tuple[int, str]] = ()) -> Haplotype:
    return Haplotype("s", (), tuple(deletions), tuple(insertions), ())


def _write(path: Path, reads: Iterable[tuple[Haplotype, int, int]]) -> str:
    """One read per (haplotype, first rCRS position, length): that stretch of the
    haplotype's left-aligned alignment, alternating strands."""
    windows = []
    for hap, first, length in reads:
        columns = left_aligned_columns(alignment_columns(hap))
        start = next(i for i, (pos, _) in enumerate(columns) if pos == first)
        windows.append(_trim(columns[start : start + length]))
    windows.sort(key=lambda window: window[0][0])
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, window in enumerate(windows):
            _write_read(out, k, window, bool(k % 2))
    pysam.index(str(path))
    return str(path)


def _spanning(hap: Haplotype, first: int, n: int) -> list[tuple[Haplotype, int, int]]:
    return [(hap, first + k, READ_LENGTH) for k in range(n)]


def _b4_with_insertion() -> Haplotype:
    """B4 (8281-8289d) with 309.1C."""
    return replace(all_haplotypes("rcrs")["B4"], insertions=(INSERTION,))


def _deleted(profile: AlleleProfile) -> list[int]:
    return sorted(p for p, obs in profile.observations.items() if obs.major_allele == "-")


def test_deleted_positions_are_observed_deleted_where_the_tree_writes_them(tmp_path: Path):
    path = _write(tmp_path / "d.bam", _spanning(_hap(DELETED), 8200, 10))
    profile = BAMAdapter().extract_profile(path)
    assert _deleted(profile) == list(DELETED)
    assert set(DELETED) <= profile.covered_positions
    assert all(profile.get_allele(p) == rcrs_sequence()[p - 1] for p in range(8271, 8281))


def test_reads_that_disagree_about_a_deletion_are_called_by_the_majority_rule(tmp_path: Path):
    """The read without the deletion is first in the file: it does not decide."""
    reads = [(_hap(), 8190, READ_LENGTH), *_spanning(_hap(DELETED), 8200, 5)]
    path = _write(tmp_path / "d.bam", reads)
    unanimous = BAMAdapter(min_major_fraction=1.0).extract_profile(path)
    assert _deleted(unanimous) == []
    assert set(DELETED) <= unanimous.unobserved_positions
    assert any("-" in obs.alleles for obs in unanimous.heteroplasmic_sites.values())
    majority = BAMAdapter(min_major_fraction=0.9).extract_profile(path)
    assert _deleted(majority) == list(DELETED)


def test_min_depth_counts_reads_showing_the_deletion(tmp_path: Path):
    path = _write(tmp_path / "d.bam", _spanning(_hap(DELETED), 8200, 2))
    assert _deleted(BAMAdapter(min_depth=2).extract_profile(path)) == list(DELETED)
    shallow = BAMAdapter(min_depth=3).extract_profile(path)
    assert _deleted(shallow) == [] and not set(DELETED) & shallow.covered_positions


def test_inserted_bases_are_read_at_the_anchor_the_tree_writes(tmp_path: Path):
    path = _write(tmp_path / "i.bam", _spanning(_hap(insertions=[INSERTION]), 250, 10))
    profile = BAMAdapter().extract_profile(path)
    assert profile.insertions == {309: "C"}
    assert profile.inserted_bases(309) == "C"
    assert profile.inserted_bases(320) == ""


def test_reads_that_disagree_about_an_insertion_leave_its_anchor_unobserved(tmp_path: Path):
    reads = [*_spanning(_hap(), 250, 3), *_spanning(_hap(insertions=[INSERTION]), 260, 3)]
    profile = BAMAdapter().extract_profile(_write(tmp_path / "i.bam", reads))
    assert profile.insertions == {}
    assert profile.inserted_bases(309) is None


def test_a_read_starting_inside_the_repeat_says_nothing_about_its_length(tmp_path: Path):
    """A read starting at 305 shows CCCCC then T whether or not the run has a C more."""
    hap = _hap(insertions=[INSERTION])
    reads = [*_spanning(hap, 250, 6), *((hap, 305 + k, READ_LENGTH) for k in range(3))]
    profile = BAMAdapter().extract_profile(_write(tmp_path / "i.bam", reads))
    assert profile.insertions == {309: "C"}


def test_low_quality_inserted_bases_leave_the_insertion_unknown(tmp_path: Path):
    path = _write(tmp_path / "i.bam", _spanning(_hap(insertions=[INSERTION]), 250, 6))
    low = tmp_path / "low.bam"
    with pysam.AlignmentFile(path) as bam, pysam.AlignmentFile(str(low), "wb", template=bam) as out:
        for read in bam:
            quals = read.query_qualities
            inserted = 302 - read.reference_start  # the query index after anchor 302
            quals[inserted] = 5
            read.query_qualities = quals
            out.write(read)
    pysam.index(str(low))
    profile = BAMAdapter().extract_profile(str(low))
    assert profile.insertions == {}
    assert profile.inserted_bases(309) is None


def _anchor_without_repeat() -> int:
    """An anchor where an inserted A stays put: neither neighbour is an A."""
    ref = rcrs_sequence()
    return next(a for a in range(3000, 4000) if ref[a - 1] != "A" and ref[a] != "A")


def test_read_end_filter_drops_an_insertion_near_a_read_end(tmp_path: Path):
    anchor = _anchor_without_repeat()
    hap = _hap(insertions=[(anchor, "A")])
    # Each read ends eight bases after the anchor (anchored five bases past the region
    # anchor - 1 .. anchor + 2): the inserted A is 8 bases from its end
    path = _write(tmp_path / "i.bam", [(hap, anchor - 91, 101)] * 6)
    assert BAMAdapter().extract_profile(path).insertions == {anchor: "A"}
    filtered = BAMAdapter(filter_read_ends=True, read_end_length=9).extract_profile(path)
    assert filtered.insertions == {}
    assert filtered.inserted_bases(anchor) is None


def _manual(path: Path, reads: Sequence[tuple[int, list[tuple[int, int]], str]]) -> str:
    """Reads given as (0-based start, CIGAR tuples, bases)."""
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, (start, cigar, seq) in enumerate(sorted(reads)):
            read = pysam.AlignedSegment(out.header)
            read.query_name, read.query_sequence = f"r{k}", seq
            read.reference_id, read.reference_start = 0, start
            read.mapping_quality, read.cigartuples = 60, cigar
            read.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            out.write(read)
    pysam.index(str(path))
    return str(path)


def test_clips_and_skips_are_not_insertions_or_deletions(tmp_path: Path):
    ref = rcrs_sequence()
    reads = [
        (8200, [(4, 20), (0, 100)], "A" * 20 + ref[8200:8300]),  # soft clip
        (8200, [(5, 20), (0, 100), (5, 30)], ref[8200:8300]),  # hard clips
        (8200, [(0, 50), (3, 200), (0, 50)], ref[8200:8250] + ref[8450:8500]),  # N skip
        (16519, [(0, 50), (4, 30)], ref[16519:] + ref[:30]),  # read on past 16569 into 1
        (0, [(4, 30), (0, 50)], ref[-30:] + ref[:50]),
    ]
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "c.bam", reads))
    assert _deleted(profile) == [] and profile.insertions == {}
    assert 8350 not in profile.covered_positions  # skipped, not deleted
    assert {8250, 16569, 1} <= profile.covered_positions


def test_damage_filter_path_reads_the_same_indels(tmp_path: Path):
    path = str(write_bam(tmp_path / "b4.bam", _b4_with_insertion(), depth=10, left_align=True))
    fast = BAMAdapter().extract_profile(path)
    slow = BAMAdapter().extract_profile(path, damage_filter=DamageFilter())
    assert _deleted(fast) == _deleted(slow) == list(DELETED)
    assert fast.insertions == slow.insertions == {309: "C"}


def test_cram_reads_the_same_indels_as_bam(tmp_path: Path):
    bam = write_bam(tmp_path / "b4.bam", _b4_with_insertion(), depth=10, left_align=True)
    reference = tmp_path / "chrM.fa"
    reference.write_text(f">chrM\n{rcrs_sequence()}\n")
    pysam.faidx(str(reference))
    cram = tmp_path / "b4.cram"
    pysam.samtools.view("-C", "-T", str(reference), "-o", str(cram), str(bam), catch_stdout=False)
    pysam.index(str(cram))
    from_bam = BAMAdapter().extract_profile(str(bam))
    from_cram = BAMAdapter(reference_path=str(reference)).extract_profile(str(cram))
    assert _deleted(from_cram) == _deleted(from_bam) == list(DELETED)
    assert from_cram.insertions == from_bam.insertions == {309: "C"}


@pytest.mark.parametrize("left_align", [False, True])
def test_where_the_reads_write_the_deletion_does_not_matter(tmp_path: Path, left_align: bool):
    hap = all_haplotypes("rcrs")["B4"]
    path = write_bam(tmp_path / "b4.bam", hap, depth=10, left_align=left_align)
    assert _deleted(BAMAdapter().extract_profile(str(path))) == list(DELETED)


def test_damage_masked_bases_counts_masked_inserted_bases(tmp_path: Path):
    """An inserted T as a read's second base is masked like an aligned one, and counted."""
    ref = rcrs_sequence()
    reads = [(2099, [(0, 1), (1, 1), (0, 99)], ref[2099] + "T" + ref[2100:2199])] * 10
    reads += [(2049, [(0, 120)], ref[2049:2169])] * 10
    damage = DamageFilter()
    expected = sum(
        damage.should_filter(base, i, len(bases), False)
        for _, _, bases in reads
        for i, base in enumerate(bases)
    )
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "m.bam", reads), damage_filter=damage)
    assert profile.metadata["damage_masked_bases"] == expected


def test_identical_read_stretches_are_stored_once_with_their_count(tmp_path: Path):
    """Each read's aligned stretch was kept, one per read (review Z 5b): 5,000 reads
    held 5,000 tuples where a few distinct ones do."""
    from evehap.adapters.bam_indels import ReadFilters, count_indel_regions

    path = _write(tmp_path / "d.bam", [(_hap(DELETED), 8200, READ_LENGTH)] * 6)
    with pysam.AlignmentFile(path) as bam:
        counts = count_indel_regions(bam, "chrM", 16569, ReadFilters(lambda _: True, 0))
    assert dict(counts.segments) == {(8199, 8199 + READ_LENGTH - 1): 6}


def test_two_insertions_of_one_read_stored_at_one_anchor_leave_it_unknown():
    """A read's sequence across 16388-16401 (rCRS GGGGTCCCTTGACC) read through a major
    with one G more: a G inserted before 16388 and TT after 16391 are both stored at
    16391 (right-aligned in rCRS). Neither is that anchor's insertion (review Z 5c: the
    guard is reachable; a fuzz of random edited regions hit it 209 times in 200,000)."""
    from evehap.adapters.bam_indels import _insertions
    from evehap.adapters.region_alleles import read_allele

    low, sequence = 16388, "GGGGGGTTCCCTTGACC"
    allele = read_allele(rcrs_sequence()[low - 1 : 16401], "GGGGGTCCCTTGACC", sequence)
    assert len(allele.inserted) == 2
    assert _insertions(allele, (sequence, None, 0, 0), low) == {16391: None}


def _region_summary(profile: AlleleProfile, low: int, high: int) -> tuple:
    return (
        {a: b for a, b in profile.insertions.items() if low <= a <= high},
        sorted(a for a in profile.unknown_insertions if low <= a <= high),
        sorted(p for p in profile.unobserved_positions if low <= p <= high),
        {p: o.major_allele for p, o in profile.observations.items() if low <= p <= high},
    )


def test_a_tie_between_two_sequences_reads_the_same_whichever_comes_first(tmp_path: Path):
    """Five reads with 3291.1T (a T more in 3290-3291) and five with 3292T: each read
    as the major reads the other differently (3293 deleted, or 3293.1C), so a tie for
    the major is broken by the sequence, not by which reads the BAM holds first. The
    alphabetically first across the region 3288-3293 (3292T's AATTTC, before AATTTCC)
    is the major, so 3292T is called, and the other's T more is read as a C inserted
    after 3293 in half the reads: unknown. Review Z mutant M4 (the alphabetically last)
    calls 3291.1T instead."""
    inserted = _hap(insertions=[(3291, "T")])
    substituted = Haplotype("s", ((3292, "T"),), (), (), ())
    first = [(inserted, 3200, READ_LENGTH)] * 5 + [(substituted, 3200, READ_LENGTH)] * 5
    second = first[5:] + first[:5]
    one = BAMAdapter().extract_profile(_write(tmp_path / "a.bam", first))
    other = BAMAdapter().extract_profile(_write(tmp_path / "b.bam", second))
    assert _region_summary(one, 3280, 3300) == _region_summary(other, 3280, 3300)
    assert one.get_allele(3292) == "T" and one.inserted_bases(3291) == ""
    assert one.unknown_insertions & set(range(3280, 3301)) == {3293}


@pytest.mark.parametrize(("first", "shown"), [(296, ("A", "")), (304, (None, None))])
def test_an_anchor_inside_a_region_is_read_from_the_region(
    tmp_path: Path, first: int, shown: tuple
):
    """Reads carry an A inserted after 310: the region around it (309-312) holds
    anchor 309, the last C of 303-309, and is widened across that run (302-312). Reads
    from 296 span it by READ_ANCHOR bases, so they show that 309 has no C more; the
    window check, for anchors outside regions, must not make it unknown (review Z
    mutant M9). Reads from 304 start inside the run, so they cannot tell its length:
    both anchors are unknown."""
    hap = _hap(insertions=[(310, "A")])
    profile = BAMAdapter().extract_profile(
        _write(tmp_path / "a.bam", [(hap, first, READ_LENGTH)] * 6)
    )
    assert (profile.inserted_bases(310), profile.inserted_bases(309)) == shown


@pytest.mark.parametrize(
    ("anchor", "inserted"), [(3000, "N"), (3000, "n"), (309, "N"), (309, "CN"), (3000, "AR")]
)
def test_inserted_bases_with_an_n_or_ambiguity_code_leave_the_insertion_unknown(
    tmp_path: Path, anchor: int, inserted: str
) -> None:
    """As in VCF, HSD and FASTA input: a base that is not A, C, G or T among the inserted
    bases says the reads have an insertion there but not what it is. The read's base
    fails the base filters, so its insertion is not a vote: nothing is inserted, and the
    insertion is unknown, not absent."""
    reference = rcrs_sequence()
    reads = [
        (
            s,
            [(0, anchor - s), (1, len(inserted)), (0, 60)],
            reference[s:anchor] + inserted + reference[anchor : anchor + 60],
        )
        for s in range(anchor - 60, anchor - 50)
    ]
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "s.bam", reads))
    assert profile.insertions == {}
    assert profile.inserted_bases(anchor) is None
    assert anchor in profile.unknown_insertions


def test_adding_the_called_sites_keeps_insertions_already_unknown() -> None:
    """An anchor marked unknown before the sites are added stays unknown."""
    profile = AlleleProfile(sample_id="s", source_format="BAM")
    profile.unknown_insertions = {8289}
    before = profile.unknown_insertions
    BAMAdapter()._add_called(profile, {}, IndelCounts())
    assert 8289 in profile.unknown_insertions
    assert before == {8289}
