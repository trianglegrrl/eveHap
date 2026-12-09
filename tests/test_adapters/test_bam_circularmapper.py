"""BAMs from CircularMapper: on its elongated reference, and realigned (TASKS.md H10).

CircularMapper aligns reads to rCRS with its first N bases appended (an elongated
contig of 16,569 + N; N = 500 here), so a read across the origin aligns whole; its
RealignSAMFile then moves the reads back to rCRS. Positions 16,570..16,569 + N of the
elongated contig are rCRS 1..N again, so they are read as 1..N, each base once.

``tests/fixtures/circularmapper/`` holds both BAMs, made by the real tools from
ERR1341839's 30 reads and 10 reads across the origin (see its README.md).
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.adapters.bam import BAMAdapter
from evehap.cli import main
from evehap.core.damage import DamageFilter
from evehap.core.library_fit import fit_library
from tests.truth.haplotype import rcrs_sequence

FIXTURES = Path(__file__).parents[1] / "fixtures"
ELONGATED = FIXTURES / "circularmapper" / "elongated.bam"
REALIGNED = FIXTURES / "circularmapper" / "realigned.bam"
ORIGINAL = FIXTURES / "ERR1341839.chrM.bam"
R = rcrs_sequence()
LAST = len(R)
ELONGATION = 500
# CircularMapper's reads across the origin start at 16521, 16525, ..., 16557
ORIGIN_READS = 10


def _alleles(profile) -> dict:
    return {p: o.major_allele for p, o in profile.observations.items()}


def _haplogroup(path: Path) -> str:
    result = CliRunner().invoke(main, ["classify", str(path), "-q", "--output-format", "json"])
    (row,) = json.loads(result.stdout)
    return row["haplogroup"]


# --- the fixtures, made by CircularMapper ---


def test_the_elongated_fixture_contig_is_rcrs_and_its_first_500_bases() -> None:
    with pysam.AlignmentFile(str(ELONGATED)) as bam:
        assert bam.lengths == (LAST + ELONGATION,)


def test_the_elongated_fixture_is_read(tmp_path: Path) -> None:
    """Refused before as not 16,569 bp long."""
    assert BAMAdapter().extract_profile(str(ELONGATED)).covered_positions


def test_the_elongated_and_realigned_fixtures_give_one_profile() -> None:
    elongated = BAMAdapter().extract_profile(str(ELONGATED))
    realigned = BAMAdapter().extract_profile(str(REALIGNED))
    assert _alleles(elongated) == _alleles(realigned)


def test_the_elongated_and_realigned_fixtures_give_one_depth() -> None:
    elongated = BAMAdapter().extract_profile(str(ELONGATED))
    realigned = BAMAdapter().extract_profile(str(REALIGNED))
    depths = {p: o.depth for p, o in realigned.observations.items()}
    assert {p: o.depth for p, o in elongated.observations.items()} == depths


@pytest.mark.parametrize("position", [LAST, 1])
def test_a_read_split_at_the_origin_is_counted_once(position: int) -> None:
    """RealignSAMFile writes a read across the origin as two records, each with the
    whole sequence and the other part soft-clipped."""
    profile = BAMAdapter().extract_profile(str(REALIGNED))
    assert profile.observations[position].depth == ORIGIN_READS


@pytest.mark.parametrize("path", [ELONGATED, REALIGNED], ids=["elongated", "realigned"])
def test_a_circularmapper_bam_calls_as_its_reads_did(path: Path) -> None:
    assert _haplogroup(path) == _haplogroup(ORIGINAL)


@pytest.mark.parametrize("path", [ELONGATED, REALIGNED], ids=["elongated", "realigned"])
def test_a_circularmapper_bam_reads_the_original_reads_alike(path: Path) -> None:
    """Where both show a position, the CircularMapper BAM (the same reads, aligned
    again by another bwa, and 10 reads of rCRS across the origin) shows it as the
    original fixture does. bwa 0.7.19 places one read differently, so 3797 is not shown."""
    original = _alleles(BAMAdapter().extract_profile(str(ORIGINAL)))
    again = _alleles(BAMAdapter().extract_profile(str(path)))
    shown = original.keys() & again.keys()
    assert {p: again[p] for p in shown} == {p: original[p] for p in shown}


def _on_rcrs_contig(path: Path, out: Path) -> str:
    """The elongated fixture's records on a 16,569-bp contig: its reads across the
    origin then run past the end."""
    with pysam.AlignmentFile(str(path)) as bam:
        header = bam.header.to_dict()
        header["SQ"] = [{"SN": header["SQ"][0]["SN"], "LN": LAST}]
        with pysam.AlignmentFile(str(out), "wb", header=header) as written:
            for read in bam.fetch(until_eof=True):
                written.write(pysam.AlignedSegment.from_dict(read.to_dict(), written.header))
    pysam.index(str(out))
    return str(out)


def test_the_damage_estimate_is_that_of_the_same_reads_on_rcrs(tmp_path: Path) -> None:
    on_rcrs = _on_rcrs_contig(ELONGATED, tmp_path / "rcrs.bam")
    damage = DamageFilter()
    assert damage.estimate_damage(str(ELONGATED)) == damage.estimate_damage(on_rcrs)


def test_the_library_fit_is_that_of_the_same_reads_on_rcrs(tmp_path: Path) -> None:
    on_rcrs = _on_rcrs_contig(ELONGATED, tmp_path / "rcrs.bam")
    assert fit_library(str(ELONGATED)) == fit_library(on_rcrs)


# --- synthetic elongated contigs ---

# A sample with 10C and 16550A; reads across the origin and reads wholly past 16569
MOLECULE = R[:9] + "C" + R[10:16549] + "A" + R[16550:]
CIRCULAR = MOLECULE + MOLECULE
CROSSING = [(LAST - 60 + 5 * k, 100) for k in range(6)]  # 0-based starts, lengths
PAST = [(LAST + 3 * k, 60) for k in range(6)]  # wholly in 16570-17069


def _write(path: Path, length: int, reads: list[tuple[int, int, int]], md5: str = "") -> str:
    """Reads (contig start, molecule start, length) on a contig of ``length``, all
    0-based; the bases are the molecule's."""
    sq = {"SN": "chrM", "LN": length, **({"M5": md5} if md5 else {})}
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [sq]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, (start, at, size) in enumerate(sorted(reads)):
            read = pysam.AlignedSegment(out.header)
            read.query_name, read.query_sequence = f"r{k}", CIRCULAR[at : at + size]
            read.reference_id, read.reference_start = 0, start
            read.mapping_quality, read.cigartuples = 60, [(0, size)]
            read.query_qualities = pysam.qualitystring_to_array("I" * size)
            out.write(read)
    pysam.index(str(path))
    return str(path)


def _elongated(path: Path, md5: str = "") -> str:
    reads = [(s, s, n) for s, n in CROSSING] + [(s, s, n) for s, n in PAST]
    return _write(path, LAST + ELONGATION, reads, md5)


def _realigned(path: Path) -> str:
    """The same reads on rCRS: those across the origin past its end, the rest from 1."""
    reads = [(s, s, n) for s, n in CROSSING] + [(s - LAST, s, n) for s, n in PAST]
    return _write(path, LAST, reads)


@pytest.mark.parametrize("options", [{}, {"filter_read_ends": True}], ids=["pileup", "per read"])
def test_an_elongated_contig_reads_as_the_reads_on_rcrs(tmp_path: Path, options: dict) -> None:
    elongated = BAMAdapter(**options).extract_profile(_elongated(tmp_path / "e.bam"))
    realigned = BAMAdapter(**options).extract_profile(_realigned(tmp_path / "r.bam"))
    assert _alleles(elongated) == _alleles(realigned)


def test_an_elongated_contig_counts_each_base_once(tmp_path: Path) -> None:
    elongated = BAMAdapter().extract_profile(_elongated(tmp_path / "e.bam"))
    realigned = BAMAdapter().extract_profile(_realigned(tmp_path / "r.bam"))
    depths = {p: o.depth for p, o in realigned.observations.items()}
    assert {p: o.depth for p, o in elongated.observations.items()} == depths


def test_an_elongated_contig_shows_the_variant_past_16569(tmp_path: Path) -> None:
    profile = BAMAdapter().extract_profile(_elongated(tmp_path / "e.bam"))
    assert profile.get_allele(10) == "C"


def test_an_elongated_contig_with_its_own_m5_is_read(tmp_path: Path) -> None:
    md5 = hashlib.md5((R + R[:ELONGATION]).encode()).hexdigest()
    profile = BAMAdapter().extract_profile(_elongated(tmp_path / "e.bam", md5))
    assert profile.get_allele(10) == "C"


def test_an_elongated_contig_with_another_m5_is_refused(tmp_path: Path) -> None:
    path = _elongated(tmp_path / "e.bam", "0" * 32)
    with pytest.raises(ValueError, match="M5"):
        BAMAdapter().extract_profile(path)


@pytest.mark.parametrize("length", [LAST - 2, 2 * LAST, 2 * LAST + 5])
def test_a_contig_not_rcrs_and_part_of_it_again_is_refused(tmp_path: Path, length: int) -> None:
    """Only 16,569 + N with 0 < N < 16,569 can be an elongated rCRS."""
    path = _write(tmp_path / "x.bam", length, [(1000, 1000, 100)])
    with pytest.raises(ValueError, match="bp, not"):
        BAMAdapter().extract_profile(path)
