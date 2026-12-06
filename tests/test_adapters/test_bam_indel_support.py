"""An indel few reads carry is an error in those reads, not a region (review BB H1).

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
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

import pysam
import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.bam_indels import JOINED_REGION_WIDTH, MAX_REGION_WIDTH, _merged
from evehap.core.profile import AlleleProfile
from tests.test_adapters.test_bam_indels import _manual
from tests.truth.bam_writer import Column, _header, _write_read, alignment_columns
from tests.truth.haplotype import Haplotype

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
    noisy, deleted = [], Counter()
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
        ([(100, 115), (121, 130)], [(100, 115), (121, 130)], []),  # one would be 31 wide
        ([(100, 120), (110, 135)], [(100, 135)], []),  # overlapping: cannot be read apart
        ([(100, 129), (125, 154), (150, 165)], [], [(100, 165)]),  # overlapping, 66 wide
        ([(100, 140)], [], [(100, 140)]),  # one alone wider than the cap
        ([(100, 140), (130, 135)], [], [(100, 140)]),  # joined with one wider than the cap
    ],
)
def test_no_region_is_wider_than_the_caps(regions: list, read: list, too_wide: list) -> None:
    assert (MAX_REGION_WIDTH, JOINED_REGION_WIDTH) == (30, 60)
    assert _merged(regions) == (read, too_wide)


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
