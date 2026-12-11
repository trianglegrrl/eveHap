"""Indel regions too wide to read are never handed to the pileup as reference.

A region around an indel is read again from the reads spanning it
(``evehap.adapters.bam_indels``), and none is read wider than ``MAX_REGION_WIDTH``. The
pileup cannot read a deletion in a repeat: reads placing it at one end of the repeat
show the repeat's other copy as rCRS's bases. B's 8281-8289d (CCCCCTCTA, repeated at
8272-8280) read by the pileup is rCRS at 8281-8289, and the sample leaves the B lineage.
Overlapping regions cannot be read apart, so they are read as one up to
``JOINED_REGION_WIDTH``; where a region is still too wide to read, the positions its
indels' placements disagree about are left unobserved.

Reads are simulated: the sample's alignment to rCRS with each indel where the tree
writes it (right), where BWA writes it (left), or one read in two each way (mixed).
"""

from __future__ import annotations

import json
from collections import Counter
from dataclasses import replace
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.adapters import bam_indel_regions, bam_indels
from evehap.adapters.bam import BAMAdapter
from evehap.adapters.bam_indels import MAX_REGION_WIDTH
from evehap.cli import main
from evehap.core.profile import AlleleProfile
from tests.test_adapters.test_bam_indels import _manual
from tests.truth.bam_writer import (
    _header,
    _starts,
    _trim,
    _write_read,
    alignment_columns,
    left_aligned_columns,
)
from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence

# B4'5 with a private 8-base deletion just 3' of B's 8281-8289d: the two regions overlap
# and together are wider than MAX_REGION_WIDTH
B_DELETION = tuple(range(8281, 8290))
PRIVATE_DELETION = tuple(range(8296, 8304))
READ_LENGTH = 100
PLACEMENTS = ("left", "right", "mixed")


def _sample() -> Haplotype:
    hap = all_haplotypes("rcrs")["B4'5"]
    assert set(B_DELETION) <= set(hap.deletions)
    return replace(hap, deletions=tuple(sorted({*hap.deletions, *PRIVATE_DELETION})))


def _write(
    path: Path,
    hap: Haplotype,
    depth: int,
    placement: str,
    span: slice,
    read_length: int = READ_LENGTH,
) -> str:
    """Reads ``read_length`` long tiled at ``depth`` over the columns in ``span``, each
    indel placed as ``placement`` says."""
    tree = alignment_columns(hap)
    left = left_aligned_columns(tree)
    assert len(tree) == len(left)
    tree, left = tree[span], left[span]
    windows = []
    for k, start in enumerate(_starts(len(tree), read_length, depth)):
        use_left = placement == "left" or (placement == "mixed" and k % 2 == 0)
        windows.append(_trim((left if use_left else tree)[start : start + read_length]))
    windows.sort(key=lambda window: window[0][0] or 0)
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, window in enumerate(windows):
            _write_read(out, k, window, bool(k % 2))
    pysam.index(str(path))
    return str(path)


@pytest.mark.parametrize("placement", PLACEMENTS)
@pytest.mark.parametrize("depth", [30, 300])
def test_a_deletion_in_a_region_too_wide_to_read_is_not_read_as_reference(
    tmp_path: Path, depth: int, placement: str
) -> None:
    path = _write(tmp_path / "s.bam", _sample(), depth, placement, slice(7900, 8700))
    profile = BAMAdapter().extract_profile(path)
    as_reference = [
        p
        for p in (*B_DELETION, *PRIVATE_DELETION)
        if p in profile.observations and profile.observations[p].major_allele != "-"
    ]
    assert as_reference == []


@pytest.mark.parametrize("placement", PLACEMENTS)
def test_b4_5_with_a_private_deletion_beside_b_s_stays_in_the_b_lineage(
    tmp_path: Path, placement: str
) -> None:
    path = _write(tmp_path / "s.bam", _sample(), 30, placement, slice(None))
    result = CliRunner().invoke(main, ["classify", path, "--output-format", "json", "-q"])
    assert result.exit_code == 0, result.output
    row = json.loads(result.stdout)[0]
    assert row["haplogroup"].startswith("B"), row["haplogroup"]


# The 4977-bp common deletion, 8470-13446, flanked by the 13-base repeat ACCTCCCTCACCA
# (8470-8482, 13447-13459): it may be written anywhere across 8470-13459, and every
# placement deletes 8483-13446
COMMON_DELETION = (8470, 13446)
FRINGE = (*range(8470, 8483), *range(13447, 13460))


def _common_deletion_reads(starts: range) -> list:
    """Reads carrying the common deletion as one ``D``, 60 bases aligned each side."""
    reference = rcrs_sequence()
    first, last = COMMON_DELETION
    return [
        (
            s,
            [(0, first - 1 - s), (2, last - first + 1), (0, 60)],
            reference[s : first - 1] + reference[last : last + 60],
        )
        for s in starts
    ]


def _plain_reads() -> list:
    reference = rcrs_sequence()
    return [(s, [(0, 150)], reference[s : s + 150]) for s in range(8300, 13600, 5)]


def _calls(profile: AlleleProfile) -> dict:
    return {p: profile.get_allele(p) for p in range(8300, 13700)}


@pytest.mark.parametrize("carrying", [1, 2])
def test_reads_with_a_long_deletion_too_few_to_be_one_change_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, carrying: int
) -> None:
    """Below MIN_INDEL_SHARE of the reads at its ends (here 10 deep), a long deletion is
    an error in its reads: every call is as without them, and no region wider than
    MAX_REGION_WIDTH is checked for the reads spanning it. That check tests every read
    against every region no wider than the widest; one 4977-base region made it test
    them all (70 times slower)."""
    widths: list[int] = []
    spanning = bam_indel_regions._spanning

    def recorded(segments: Counter, length: int, regions: list) -> list[int]:
        widths.extend(high - low + 1 for low, high in regions)
        return spanning(segments, length, regions)

    monkeypatch.setattr(bam_indel_regions, "_spanning", recorded)
    without = BAMAdapter().extract_profile(_manual(tmp_path / "a.bam", _plain_reads()))
    reads = _plain_reads() + _common_deletion_reads(range(8410, 8410 + carrying))
    with_deletion = BAMAdapter().extract_profile(_manual(tmp_path / "b.bam", reads))
    assert _calls(with_deletion) == _calls(without)
    assert max(widths, default=0) <= MAX_REGION_WIDTH


def test_a_long_deletion_leaves_only_its_placements_disagreement_unobserved(
    tmp_path: Path,
) -> None:
    """A quarter of the reads carry the common deletion. Its region is far too wide to
    read, so the pileup reads it: where every placement deletes, the other molecules'
    bases are the sample's; across the repeat, the reads placing the deletion at its 5'
    end show the 3' copy as rCRS, so those positions are unobserved."""
    reads = _plain_reads() + _common_deletion_reads(range(8405, 8415))
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "s.bam", reads))
    assert [p for p in FRINGE if p in profile.covered_positions] == []
    reference = rcrs_sequence()
    for position in (8400, 8483, 10398, 13446, 13500):
        assert profile.get_allele(position) == reference[position - 1]


# B4'5 with a private 12-base insertion after 8299: its region starts fewer than
# READ_ANCHOR positions past B's (8270-8293)
INSERTION = (8299, "GATTACAGATTA")


@pytest.mark.parametrize("placement", PLACEMENTS)
@pytest.mark.parametrize("depth", [30, 300])
def test_an_insertion_just_3_of_b_s_deletion_leaves_both_read(
    tmp_path: Path, depth: int, placement: str
) -> None:
    """Too close for a read to be anchored between them, the two regions are read as
    one. Aligned together, the indels are written as their net change: three bases
    inserted after 8280 with B's 8281-8289 read as rCRS (called R+16189). Spelled with
    the indels the reads carry (``_spelled``), each is read."""
    hap = replace(all_haplotypes("rcrs")["B4'5"], insertions=(INSERTION,))
    profile = BAMAdapter().extract_profile(
        _write(tmp_path / "s.bam", hap, depth, placement, slice(7900, 8700))
    )
    assert [profile.get_allele(p) for p in B_DELETION] == ["-"] * len(B_DELETION)
    assert profile.insertions == {INSERTION[0]: INSERTION[1]}


@pytest.mark.parametrize("placement", PLACEMENTS)
@pytest.mark.parametrize("depth", [30, 300])
def test_with_reads_too_short_to_span_both_near_regions_they_are_read_apart(
    tmp_path: Path, depth: int, placement: str
) -> None:
    """Joined, B's region and the insertion's (8270-8304) need 57-base reads to span
    them with READ_ANCHOR bases each side; no 50-base read does, and 8270-8300 went
    unobserved (called R+16189). Read apart, B's deletion is read."""
    hap = replace(all_haplotypes("rcrs")["B4'5"], insertions=(INSERTION,))
    path = _write(tmp_path / "s.bam", hap, depth, placement, slice(7900, 8700), 50)
    profile = BAMAdapter().extract_profile(path)
    assert [profile.get_allele(p) for p in B_DELETION] == ["-"] * len(B_DELETION)


# A private 8297-8301d: its region (8295-8302) and B's (8270-8290), each widened into the
# run AGAG between them, overlap (8292-8304 and 8270-8293)
OVERLAPPING_DELETION = tuple(range(8297, 8302))


@pytest.mark.parametrize(
    ("placement", "regions"),
    [
        ("left", [(8270, 8304)]),
        ("right", [(8270, 8291), (8292, 8304)]),
        ("mixed", [(8270, 8291), (8292, 8304)]),
    ],
)
def test_with_reads_too_short_to_span_regions_overlapping_where_widened_they_are_read_apart(
    tmp_path: Path, placement: str, regions: list
) -> None:
    """Joined, the regions (8270-8304, 35 wide) need 45-base reads to span them; no
    36-base read does, the few that happened to were all the region was read from, and
    at 1% errors B's deletion was spelled 8279-8286d (called R+16189). The
    indels' own regions do not overlap, so if more reads span each apart than span them
    joined, they are read apart, as near regions are. With both deletions placed 5', no
    read spans B's region apart (its 3' anchor reaches 8296): they are read as one."""
    hap = all_haplotypes("rcrs")["B4'5"]
    hap = replace(hap, deletions=tuple(sorted({*hap.deletions, *OVERLAPPING_DELETION})))
    path = _write(tmp_path / "s.bam", hap, 36, placement, slice(7900, 8700), 36)
    with pysam.AlignmentFile(path) as bam:
        filters = bam_indels.ReadFilters(lambda _: True, 0)
        assert bam_indels.indel_regions(bam, "chrM", 16569, filters)[0] == regions
    profile = BAMAdapter().extract_profile(path)
    truth = {p: base or "-" for p, base in alignment_columns(hap) if p and 8270 <= p <= 8304}
    read = {p: profile.get_allele(p) for p in truth if p in profile.observations}
    assert read == {p: truth[p] for p in read}
    if placement == "mixed":
        assert set(read) == set(truth)


# H2a2a1g (16189C: a run of ten Cs, 16184-16193) with a private 16170-16186d: its
# placements span 16163-16186 and every one deletes 16170-16179. Widened across the
# sample's run its region is 16161-16194, too wide to read
RUN_NEIGHBOUR = tuple(range(16170, 16187))


@pytest.mark.parametrize("placement", PLACEMENTS)
@pytest.mark.parametrize("depth", [30, 300])
def test_a_region_too_wide_to_read_leaves_the_pileup_its_widened_flanks(
    tmp_path: Path, depth: int, placement: str
) -> None:
    """Only the positions the deletion's placements disagree about (16163-16169,
    16180-16186) are left unobserved; the run the region was widened across is read by
    the pileup, 16189C with it."""
    hap = all_haplotypes("rcrs")["H2a2a1g"]
    hap = replace(hap, deletions=tuple(sorted({*hap.deletions, *RUN_NEIGHBOUR})))
    path = _write(tmp_path / "s.bam", hap, depth, placement, slice(15800, None))
    profile = BAMAdapter().extract_profile(path)
    disputed = {*range(16163, 16170), *range(16180, 16187)}
    assert [p for p in disputed if p in profile.covered_positions] == []
    reference = rcrs_sequence()
    flanks = {**{p: reference[p - 1] for p in (16161, 16162, *range(16187, 16195))}, 16189: "C"}
    assert {p: profile.get_allele(p) for p in flanks} == flanks


def test_h2a2a1g_with_a_private_deletion_beside_its_run_stays_h2a2a1g(tmp_path: Path) -> None:
    hap = all_haplotypes("rcrs")["H2a2a1g"]
    hap = replace(hap, deletions=tuple(sorted({*hap.deletions, *RUN_NEIGHBOUR})))
    path = _write(tmp_path / "s.bam", hap, 30, "left", slice(None))
    result = CliRunner().invoke(main, ["classify", path, "--output-format", "json", "-q"])
    assert result.exit_code == 0, result.output
    assert json.loads(result.stdout)[0]["haplogroup"].startswith("H2a2a1g")


@pytest.mark.parametrize("placement", PLACEMENTS)
def test_an_insertion_in_a_region_too_wide_to_read_is_unknown_and_its_run_read(
    tmp_path: Path, placement: str
) -> None:
    """With a C inserted in the run too (eleven Cs; stored as 16188.1C, as FASTA
    stores it), the run is read (16189C with it): wherever a read places the insertion,
    its bases align to the same positions. The insertion is not read as absent."""
    hap = all_haplotypes("rcrs")["H2a2a1g"]
    hap = replace(
        hap,
        deletions=tuple(sorted({*hap.deletions, *RUN_NEIGHBOUR})),
        insertions=(*hap.insertions, (16193, "C")),
    )
    path = _write(tmp_path / "s.bam", hap, 30, placement, slice(15800, None))
    profile = BAMAdapter().extract_profile(path)
    reference = rcrs_sequence()
    run = {**{p: reference[p - 1] for p in range(16187, 16195)}, 16189: "C"}
    assert {p: profile.get_allele(p) for p in run} == run
    assert profile.insertions == {}
    assert profile.inserted_bases(16188) is None
