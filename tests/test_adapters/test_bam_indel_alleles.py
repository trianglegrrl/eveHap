"""Reads that show one molecule are one allele, wherever their CIGARs write its indels (A21).

An aligner may write the same deletion or insertion at any of its equivalent placements
in a repeat, and reads of one molecule may disagree about the placement. Reads of two
molecules (length heteroplasmy: a run one base shorter in some of them) disagree about
the run, but not about the bases beside it. Reads here are simulated: each read is a
stretch of one spelling's alignment to rCRS (``tests.truth.bam_writer``).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace
from pathlib import Path

import pysam
import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.core.profile import AlleleProfile
from tests.test_truth.test_tree_spellings_round_trip import _classifier
from tests.truth.bam_writer import (
    Column,
    _header,
    _trim,
    _write_read,
    alignment_columns,
    left_aligned_columns,
)
from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence

READ_LENGTH = 150
# A depth at which a 30% share is 9 of 30 reads
DEPTH = 30


def _hap(
    substitutions: Sequence[tuple[int, str]] = (),
    deletions: Sequence[int] = (),
    insertions: Sequence[tuple[int, str]] = (),
) -> Haplotype:
    return Haplotype("s", tuple(substitutions), tuple(deletions), tuple(insertions), ())


def _node(name: str, **changes: object) -> Haplotype:
    return replace(all_haplotypes("rcrs")[name], **changes)


def _columns(hap: Haplotype, left: bool) -> tuple[Column, ...]:
    columns = alignment_columns(hap)
    return left_aligned_columns(columns) if left else columns


def _write(path: Path, windows: Sequence[Sequence[Column]]) -> str:
    """One read per window of alignment columns, alternating strands."""
    ordered = sorted((_trim(w) for w in windows), key=lambda w: w[0][0])
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, window in enumerate(ordered):
            _write_read(out, k, window, bool(k % 2))
    pysam.index(str(path))
    return str(path)


def _window(columns: Sequence[Column], first: int, length: int) -> Sequence[Column]:
    start = next(i for i, (pos, _) in enumerate(columns) if pos == first)
    return columns[start : start + length]


def _local(path: Path, spellings: Sequence[Sequence[Column]], first: int) -> str:
    """One read per spelling, every one from rCRS ``first`` on."""
    return _write(path, [_window(columns, first, READ_LENGTH) for columns in spellings])


def _tiled(path: Path, spellings: Sequence[Sequence[Column]]) -> str:
    """Reads tiled over the genome at DEPTH, read k from spelling k modulo their number."""
    step = READ_LENGTH // DEPTH
    starts = range(1, len(rcrs_sequence()) - READ_LENGTH, step)
    return _write(
        path,
        [
            _window(spellings[k % len(spellings)], first, READ_LENGTH)
            for k, first in enumerate(starts)
        ],
    )


def _call(path: str) -> str:
    return _classifier("rcrs").classify(BAMAdapter().extract_profile(path)).haplogroup


def _near(profile: AlleleProfile, low: int, high: int) -> set[int]:
    return {p for p in profile.unobserved_positions if low <= p <= high}


# --- one molecule, its indel written at different placements ---


def test_a_deletion_written_at_two_placements_is_one_deletion(tmp_path: Path):
    """CZ's 249d: rCRS 248-249 is AA, and a read may delete either A."""
    spellings = [_columns(_hap(deletions=[248]), False)] * 10
    spellings += [_columns(_hap(deletions=[249]), False)] * 10
    profile = BAMAdapter().extract_profile(_local(tmp_path / "d.bam", spellings, 150))
    assert profile.get_allele(249) == "-"
    assert profile.get_allele(248) == "A"
    assert profile.heteroplasmic_sites == {}
    assert _near(profile, 240, 260) == set()


def test_an_insertion_written_across_a_substitution_is_one_insertion(tmp_path: Path):
    """U4a1a1's 960.1C with 961C: eleven Cs, the extra one after 955 or after 965."""
    sample = _hap(substitutions=[(961, "C")], insertions=[(960, "C")])
    elsewhere = _hap(substitutions=[(961, "C")], insertions=[(965, "C")])
    assert sample.sequence() == elsewhere.sequence()
    spellings = [_columns(sample, True)] * 10 + [_columns(elsewhere, False)] * 10
    profile = BAMAdapter().extract_profile(_local(tmp_path / "i.bam", spellings, 880))
    assert _near(profile, 950, 970) == set()
    assert profile.get_allele(961) == "C"
    assert len(profile.insertions) == 1


def test_b4_5_is_called_from_reads_placing_its_deletion_two_ways(tmp_path: Path):
    hap = _node("B4'5")
    spellings = [_columns(hap, True)] * 8 + [_columns(hap, False)] * 2
    assert _call(_tiled(tmp_path / "b.bam", spellings)) == "B4'5"


def test_cz_is_called_from_reads_placing_249d_two_ways(tmp_path: Path):
    left = _columns(_node("CZ", deletions=(248,)), False)
    spellings = [_columns(_node("CZ"), False)] * 8 + [left] * 2
    assert _call(_tiled(tmp_path / "cz.bam", spellings)) == "CZ"


def test_u4a1a1_is_called_from_reads_placing_960_1c_two_ways(tmp_path: Path):
    hap = _node("U4a1a1")
    elsewhere = replace(hap, insertions=((965, "C"),))
    assert hap.sequence() == elsewhere.sequence()
    spellings = [_columns(hap, True)] * 8 + [_columns(elsewhere, False)] * 2
    assert _call(_tiled(tmp_path / "u.bam", spellings)) == "U4a1a1"


# --- two molecules: a run one base shorter, or longer, in some of the reads ---

# A sample with 16189C: Cs from 16184 to 16193
R16189 = _hap(substitutions=[(16189, "C")])


@pytest.mark.parametrize("left", [False, True])
def test_a_shorter_run_in_some_reads_leaves_only_the_base_it_lacks_unobserved(
    tmp_path: Path, left: bool
):
    shorter = _hap(substitutions=[(16189, "C")], deletions=[16193])
    spellings = ([_columns(R16189, left)] * 7 + [_columns(shorter, left)] * 3) * 3
    profile = BAMAdapter().extract_profile(_local(tmp_path / "s.bam", spellings, 16100))
    assert profile.get_allele(16189) == "C"
    assert _near(profile, 16170, 16210) == {16193}
    assert set(profile.heteroplasmic_sites[16193].alleles) == {"C", "-"}


@pytest.mark.parametrize("left", [False, True])
def test_a_longer_run_in_some_reads_leaves_only_its_insertion_unknown(tmp_path: Path, left: bool):
    """The longer molecule reads 16188.1C, as from FASTA: the extra C is stored at its
    3'-most placement in rCRS, which 16189T ends. Every read shows C at 16188 itself."""
    longer = _hap(substitutions=[(16189, "C")], insertions=[(16193, "C")])
    spellings = ([_columns(R16189, left)] * 7 + [_columns(longer, left)] * 3) * 3
    profile = BAMAdapter().extract_profile(_local(tmp_path / "l.bam", spellings, 16100))
    assert profile.get_allele(16189) == "C"
    assert _near(profile, 16170, 16210) == set()
    assert profile.get_allele(16188) == "C"
    assert profile.inserted_bases(16188) is None


def test_r_16189_is_called_with_a_third_of_its_reads_one_c_shorter(tmp_path: Path):
    hap = _node("R+16189")
    shorter = replace(hap, deletions=(16193,))
    spellings = [_columns(hap, True)] * 7 + [_columns(shorter, True)] * 3
    assert _call(_tiled(tmp_path / "r.bam", spellings)) == "R+16189"


# --- reads that cannot tell whether a run holds one base more ---


def _gapless(path: Path, reads: Sequence[tuple[int, str]]) -> str:
    """Reads aligned without gaps: (first rCRS position, bases)."""
    windows = [[(first + k, base) for k, base in enumerate(bases)] for first, bases in reads]
    return _write(path, windows)


def test_reads_ending_or_starting_inside_a_run_say_nothing_about_an_insertion(tmp_path: Path):
    """The Cs at 16184-16188: one read ends on the last C, one starts on the second."""
    ref = rcrs_sequence()
    reads = [(16100, ref[16099:16188]), (16185, ref[16184:16284])]
    profile = BAMAdapter().extract_profile(_gapless(tmp_path / "e.bam", reads))
    assert profile.get_allele(16188) == "C"
    assert 16188 not in profile.unobserved_positions
    assert profile.inserted_bases(16188) is None
    assert profile.inserted_bases(16150) == ""


def test_a_read_spanning_the_run_shows_no_insertion_there(tmp_path: Path):
    ref = rcrs_sequence()
    reads = [(16100, ref[16099:16188]), (16150, ref[16149:16249])]
    profile = BAMAdapter().extract_profile(_gapless(tmp_path / "s.bam", reads))
    assert profile.inserted_bases(16188) == ""


# --- edges of the code above no other test pins ---


def test_a_run_shorter_than_the_majority_by_less_lacks_the_runs_last_bases(tmp_path: Path):
    """Most reads lack two of the Cs at 16184-16188, some only one: both lack 16188."""
    spellings = [_columns(_hap(deletions=[16187, 16188]), False)] * 7
    spellings += [_columns(_hap(deletions=[16188]), False)] * 3
    profile = BAMAdapter().extract_profile(_local(tmp_path / "d.bam", spellings * 3, 16100))
    assert profile.get_allele(16188) == "-"
    assert _near(profile, 16170, 16210) == {16187}


def test_the_read_end_filter_drops_a_deletion_seven_bases_from_a_read_end(tmp_path: Path):
    """Reads from 242 deleting 249 (after their seventh base: a read anchored five bases
    before the region 247-250), and reads without the deletion."""
    ref = rcrs_sequence()
    head = [(242 + k, b) for k, b in enumerate(ref[241:248])]
    windows = [[*head, (249, None), *((250 + k, b) for k, b in enumerate(ref[249:347]))]] * 10
    windows += [[(150 + k, b) for k, b in enumerate(ref[149:289])]] * 10
    path = _write(tmp_path / "d.bam", windows)
    assert BAMAdapter().extract_profile(path).heteroplasmic_sites != {}
    filtered = BAMAdapter(filter_read_ends=True, read_end_length=8).extract_profile(path)
    assert filtered.get_allele(249) == "A"
    assert filtered.heteroplasmic_sites == {}


def test_a_short_read_inside_a_run_does_not_hide_a_read_spanning_it(tmp_path: Path):
    ref = rcrs_sequence()
    reads = [(16100, ref[16099:16249]), (16185, ref[16184:16187])]
    profile = BAMAdapter().extract_profile(_gapless(tmp_path / "s.bam", reads))
    assert profile.inserted_bases(16188) == ""


def test_a_read_skipping_a_run_says_nothing_about_an_insertion_in_it(tmp_path: Path):
    ref = rcrs_sequence()
    path = tmp_path / "n.bam"
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, (start, cigar, bases) in enumerate(
            [
                (16099, [(0, 70), (3, 30), (0, 60)], ref[16099:16169] + ref[16199:16259]),
                (16119, [(0, 69)], ref[16119:16188]),
            ]
        ):
            read = pysam.AlignedSegment(out.header)
            read.query_name, read.query_sequence = f"r{k}", bases
            read.reference_id, read.reference_start = 0, start
            read.mapping_quality, read.cigartuples = 60, cigar
            read.query_qualities = pysam.qualitystring_to_array("I" * len(bases))
            out.write(read)
    pysam.index(str(path))
    profile = BAMAdapter().extract_profile(str(path))
    assert profile.get_allele(16188) == "C"
    assert profile.inserted_bases(16188) is None


def test_reads_failing_the_read_filters_carry_no_indel(tmp_path: Path):
    """Secondary and low mapping quality reads deleting 249 beside ten reads that do not."""
    spellings = [_columns(_hap(deletions=[249]), False)] * 4 + [_columns(_hap(), False)] * 10
    path = Path(_local(tmp_path / "d.bam", spellings, 150))
    kept = tmp_path / "f.bam"
    with (
        pysam.AlignmentFile(str(path)) as bam,
        pysam.AlignmentFile(str(kept), "wb", template=bam) as out,
    ):
        for k, read in enumerate(bam):
            if read.cigartuples and len(read.cigartuples) > 1:
                read.is_secondary, read.mapping_quality = k % 2 == 0, 5
            out.write(read)
    pysam.index(str(kept))
    profile = BAMAdapter().extract_profile(str(kept))
    assert profile.get_allele(249) == "A"
    assert profile.heteroplasmic_sites == {}
