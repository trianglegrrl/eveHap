"""A read is evidence for an indel region only if it is anchored beyond it (A21).

Aligners do not write an indel within a few bases of a read end: they write the bases
after it as mismatches, or soft-clip them. Such a read spans the region by its
coordinates, but its sequence there is not the molecule's. A read counts for a region
only with READ_ANCHOR aligned bases beyond it on each side (review Z finding 1c).
Reads are simulated (``tests.truth.bam_writer``).
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import pysam
import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.bam_indels import READ_ANCHOR
from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import TREE_TYPES
from tests.test_adapters.test_bam_indel_alleles import (
    READ_LENGTH,
    _call,
    _columns,
    _hap,
    _near,
    _node,
    _window,
    _write,
)
from tests.test_adapters.test_bam_indels import _manual
from tests.truth.bam_writer import Column, _header, _trim, _write_read
from tests.truth.haplotype import Haplotype, rcrs_sequence

# How close to a read end an aligner writes an indel as mismatches here
NEAR_END = 5


def _is_gap(column: Column) -> bool:
    return column[0] is None or column[1] is None


def _as_mismatches(window: Sequence[Column], near: int = NEAR_END) -> list[Column]:
    """The read with an indel within ``near`` bases of either end written as
    mismatches: its bases from that indel to the end aligned base to base."""
    return _start_as_mismatches(_end_as_mismatches(list(_trim(window)), near), near)


def _end_as_mismatches(window: list[Column], near: int) -> list[Column]:
    gaps = [k for k, c in enumerate(window) if _is_gap(c)]
    late = [k for k in gaps if sum(c[1] is not None for c in window[k:]) <= near]
    if not late:
        return window
    head = window[: late[0]]
    last = max(pos for pos, _ in head if pos is not None)
    tail = [base for _, base in window[late[0] :] if base is not None]
    return head + [(last + 1 + k, base) for k, base in enumerate(tail)]


def _start_as_mismatches(window: list[Column], near: int) -> list[Column]:
    gaps = [k for k, c in enumerate(window) if _is_gap(c)]
    early = [k for k in gaps if sum(c[1] is not None for c in window[: k + 1]) <= near]
    if not early:
        return window
    rest = window[early[-1] + 1 :]
    first = min(pos for pos, _ in rest if pos is not None)
    head = [base for _, base in window[: early[-1] + 1] if base is not None]
    return [(first - len(head) + k, base) for k, base in enumerate(head)] + rest


def test_m39_is_called_with_a_read_writing_an_indel_near_its_start_as_mismatches(
    tmp_path: Path,
):
    """Nine reads over M39's 55.1T, 59-60d and 65.1T from position 1, and one from 50
    whose 55.1T, five bases in, is written as mismatches (review Z, ``ends`` style)."""
    columns = _columns(_node("M39"), True)
    late = _as_mismatches(_window(columns, 51, READ_LENGTH))
    assert late[0][0] == 50
    path = _write(tmp_path / "m39.bam", [_window(columns, 1, READ_LENGTH)] * 9 + [late])
    profile = BAMAdapter().extract_profile(path)
    # 52, before the region, shows the read's misaligned base: the pileup counts it
    assert [p for p in range(53, 80) if len(profile.observations[p].alleles) > 1] == []
    assert _call(path) == "M39"


def test_a_read_ending_just_past_an_insertion_says_nothing_there(tmp_path: Path):
    """Ten reads carry 309.1C (in the Cs at 303-309) and run on; three more end three
    bases past 309, with the insertion written as mismatches."""
    columns = _columns(_hap(insertions=[(309, "C")]), False)
    windows = [_window(columns, 200, READ_LENGTH)] * 10
    ends = [_as_mismatches(_window(columns, 309 + 3 - 99, 100))] * 3
    assert all(not _is_gap(c) for w in ends for c in w)
    profile = BAMAdapter().extract_profile(_write(tmp_path / "e.bam", windows + ends))
    assert profile.inserted_bases(309) == "C"
    assert _near(profile, 290, 330) == set()


def test_a_read_with_fewer_anchor_bases_than_needed_is_not_counted(tmp_path: Path):
    """Reads of rCRS ending READ_ANCHOR - 1 bases past a region where most reads delete
    249: the deletion is called from the anchored reads alone."""
    deleting = _columns(_hap(deletions=[249]), False)
    reference = _columns(_hap(), False)
    windows = [_window(deleting, 150, READ_LENGTH)] * 10
    short = [_window(reference, 250 + READ_ANCHOR - 1 - 99, 100)] * 4
    profile = BAMAdapter().extract_profile(_write(tmp_path / "s.bam", windows + short))
    assert profile.get_allele(249) == "-"
    assert profile.heteroplasmic_sites == {}


def test_soft_clipped_bases_are_not_an_anchor(tmp_path: Path):
    """Reads of rCRS aligned to two bases past a region where most reads delete 249, and
    soft-clipped after: the clipped bases match rCRS, but are not aligned."""
    ref = rcrs_sequence()
    deleting = _columns(_hap(deletions=[249]), False)
    path = tmp_path / "c.bam"
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k in range(10):
            _write_read(out, k, _window(deleting, 150, READ_LENGTH), bool(k % 2))
        for k in range(10, 14):
            read = pysam.AlignedSegment(out.header)
            read.query_name, read.query_sequence = f"r{k}", ref[199:282]
            read.reference_id, read.reference_start = 0, 199
            read.mapping_quality, read.cigartuples = 60, [(0, 53), (4, 30)]
            read.query_qualities = pysam.qualitystring_to_array("I" * 83)
            out.write(read)
    pysam.index(str(path))
    profile = BAMAdapter().extract_profile(str(path))
    assert profile.get_allele(249) == "-"
    assert profile.heteroplasmic_sites == {}


# --- an insertion's window in the sample's own run (review Z finding 4) ---


def test_reads_ending_inside_a_run_a_substitution_lengthens_say_nothing_there(
    tmp_path: Path,
):
    """A5b's 961C lengthens the Cs at 956-960 to 956-965 (and 960.1C adds one): two
    reads ending on rCRS 961, the sixth C, cannot tell whether the run has a C more."""
    sample = _hap(substitutions=[(961, "C")], insertions=[(960, "C")]).sequence()
    # rCRS has no deletion before 961, so the sample's first 961 bases end on that C
    window = [(862 + k, base) for k, base in enumerate(sample[861:961])]
    windows = [window, window]
    profile = BAMAdapter().extract_profile(_write(tmp_path / "a5b.bam", windows))
    assert profile.get_allele(961) == "C"
    assert profile.inserted_bases(960) is None


# --- reads at the origin, soft- or hard-clipped across it (review Z) ---

ACROSS_ORIGIN = 30


@pytest.mark.parametrize("clip", [4, 5])  # soft, hard
@pytest.mark.parametrize("deleted", [3, 12, 16555, 16567])
def test_a_deletion_near_the_origin_is_read_from_reads_clipped_across_it(
    tmp_path: Path, clip: int, deleted: int
):
    """Reads ending at 16569 or starting at 1, the rest of the molecule (across the
    origin) clipped: a deletion fewer than READ_ANCHOR bases from the contig's end is
    anchored by the end itself; clipped bases are no anchor, and a hard clip leaves the
    query indices as they are."""
    ref = rcrs_sequence()
    length = len(ref)
    clipped = ref[:ACROSS_ORIGIN] if deleted > length // 2 else ref[-ACROSS_ORIGIN:]
    shown = clipped if clip == 4 else ""
    if deleted > length // 2:
        start, end = length - 120, length
    else:
        start, end = 0, 120
    bases = ref[start : deleted - 1] + ref[deleted:end]
    aligned = [(0, deleted - 1 - start), (2, 1), (0, end - deleted)]
    if deleted > length // 2:
        read = (start, aligned + [(clip, ACROSS_ORIGIN)], bases + shown)
    else:
        read = (start, [(clip, ACROSS_ORIGIN)] + aligned, shown + bases)
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "o.bam", [read] * 10))
    assert profile.get_allele(deleted) == "-"
    assert profile.heteroplasmic_sites == {}


# Review BB M3: a sample deleting 16187 and inserting T after 16193 has the length of
# rCRS there (16184-16195 reads CCCCTCCCCTA, FASTA: 16188T, 16189C, 16193T)
RUN_SAMPLE = Haplotype("s", (), (16187,), ((16193, "T"),), ())
# Where its reads start (0-based): most across the run, some misaligned from 16178
SPANNING_STARTS = range(16100, 16180, 5)
MISALIGNED_START = 16177


@pytest.mark.parametrize("misaligned", [3, 4, 5])
def test_a_read_anchored_inside_the_run_says_nothing_about_the_region(
    tmp_path: Path, misaligned: int
):
    """The aligner clipped a read's first 6 bases and wrote it from 16185 with the T
    inserted after 16193 (``6S9M1I66M``): its 9 aligned bases before the insertion lie
    in the run of Cs, and 16188-16189 there are not the molecule's. Such reads, enough
    of them to read the insertion's region, are not counted for it: the region is
    widened across the run, so they are not anchored beyond it."""
    sample = RUN_SAMPLE.sequence()
    plain = [(s, [(0, 120)], sample[s : s + 120]) for s in SPANNING_STARTS]
    bases = sample[MISALIGNED_START : MISALIGNED_START + 82]
    wrong = (16184, [(4, 6), (0, 9), (1, 1), (0, 66)], bases)
    profile = BAMAdapter().extract_profile(
        _manual(tmp_path / "m.bam", plain + [wrong] * misaligned)
    )
    reference = str(TREE_TYPES["rcrs"]["reference"])
    fasta = FASTAAdapter(reference_path=reference)._profile("s", sample)
    shown = [(p, profile.get_allele(p), profile.inserted_bases(p)) for p in range(16180, 16200)]
    assert shown == [(p, fasta.get_allele(p), fasta.inserted_bases(p)) for p in range(16180, 16200)]
