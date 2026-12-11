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

from evehap.adapters.alignments import elongated_md5
from evehap.adapters.bam import BAMAdapter, is_repeat_twin
from evehap.cli import main
from evehap.core.damage import DamageFilter
from evehap.core.library_fit import fit_library
from evehap.core.profile import AlleleObservation
from tests.truth.haplotype import rcrs_sequence

FIXTURES = Path(__file__).parents[1] / "fixtures"
ELONGATED = FIXTURES / "circularmapper" / "elongated.bam"
REALIGNED = FIXTURES / "circularmapper" / "realigned.bam"
#: ``elongated.bam`` as a CRAM written against CircularMapper's rCRS_500.fasta
ELONGATED_CRAM = FIXTURES / "circularmapper" / "elongated.cram"
ORIGINAL = FIXTURES / "ERR1341839.chrM.bam"
R = rcrs_sequence()
LAST = len(R)
ELONGATION = 500
# The synthetic reads across the origin start at 16521, 16525, ..., 16557
ORIGIN_READS = 10


def _alleles(profile) -> dict:
    return {p: o.major_allele for p, o in profile.observations.items()}


def _haplogroup(path: Path) -> str:
    result = CliRunner().invoke(main, ["classify", str(path), "-q", "--output-format", "json"])
    (row,) = json.loads(result.stdout)
    haplogroup: str = row["haplogroup"]
    return haplogroup


# --- the fixtures, made by CircularMapper ---


def test_the_elongated_fixture_contig_is_rcrs_and_its_first_500_bases() -> None:
    with pysam.AlignmentFile(str(ELONGATED)) as bam:
        assert bam.lengths == (LAST + ELONGATION,)


def test_the_elongated_fixture_is_read(tmp_path: Path) -> None:
    """Refused before as not 16,569 bp long."""
    assert BAMAdapter().extract_profile(str(ELONGATED)).covered_positions


def test_the_elongated_cram_header_names_the_elongated_rcrs() -> None:
    with pysam.AlignmentFile(str(ELONGATED_CRAM), "rc") as cram:
        (sq,) = cram.header.to_dict()["SQ"]
    assert sq == {"SN": "rCRS", "LN": LAST + ELONGATION, "M5": elongated_md5(ELONGATION)}


def test_the_elongated_cram_is_decoded_with_the_bundled_rcrs() -> None:
    """Decoded with the bundled rCRS (16,569 bp) under the contig's name, its header M5
    (rCRS + its first 500 bases) did not match, and the CRAM was refused."""
    cram = BAMAdapter().extract_profile(str(ELONGATED_CRAM))
    assert _alleles(cram) == _alleles(BAMAdapter().extract_profile(str(ELONGATED)))


def test_the_elongated_cram_calls_as_the_bam_does() -> None:
    assert _haplogroup(ELONGATED_CRAM) == _haplogroup(ELONGATED)


def test_the_elongated_and_realigned_fixtures_give_one_profile() -> None:
    elongated = BAMAdapter().extract_profile(str(ELONGATED))
    realigned = BAMAdapter().extract_profile(str(REALIGNED))
    assert _alleles(elongated) == _alleles(realigned)


def test_the_elongated_fixture_reads_the_repeated_first_500_bases() -> None:
    """bwa gives a read wholly in 1-500 or 16570-17069 two equal hits and mapping quality
    0; it is read, as RealignSAMFile reads it (it sets 37), so 1-500 is observed."""
    elongated = BAMAdapter().extract_profile(str(ELONGATED))
    assert set(range(1, ELONGATION + 1)) <= elongated.covered_positions


def _depth(observation: AlleleObservation) -> float:
    assert observation.depth is not None, observation.position
    return observation.depth


def test_the_elongated_and_realigned_fixtures_give_one_depth() -> None:
    """But for 441-500: RealignSAMFile restores the mapping quality of a read wholly in
    the first 500 bases only if it ends before 500, so the read at 441-500 stays at 0 in
    its output, and eveHap reads it in the elongated BAM only."""
    elongated = BAMAdapter().extract_profile(str(ELONGATED))
    realigned = BAMAdapter().extract_profile(str(REALIGNED))
    depths = {p: _depth(o) for p, o in elongated.observations.items()}
    extra = {p: depths[p] - _depth(o) for p, o in realigned.observations.items()}
    assert {p: n for p, n in extra.items() if n} == dict.fromkeys(range(441, 501), 1)


@pytest.mark.parametrize("position, reads", [(LAST, ORIGIN_READS), (1, ORIGIN_READS + 1)])
def test_a_read_split_at_the_origin_is_counted_once(position: int, reads: int) -> None:
    """RealignSAMFile writes a read across the origin as two records, each with the
    whole sequence and the other part soft-clipped. Position 1 has one read more, the
    one wholly in 1-60."""
    profile = BAMAdapter().extract_profile(str(REALIGNED))
    assert profile.observations[position].depth == reads


@pytest.fixture(scope="module")
def original_call() -> str:
    return _haplogroup(ORIGINAL)


@pytest.mark.parametrize("path", [ELONGATED, REALIGNED], ids=["elongated", "realigned"])
def test_a_circularmapper_bam_calls_as_its_reads_did(path: Path, original_call: str) -> None:
    assert _haplogroup(path) == original_call


@pytest.mark.parametrize("path", [ELONGATED, REALIGNED], ids=["elongated", "realigned"])
def test_a_circularmapper_bam_reads_the_original_reads_alike(path: Path) -> None:
    """Where both show a position, the CircularMapper BAM (the same reads, aligned
    again by another bwa, and synthetic reads near the origin) shows it as the original
    fixture does. bwa 0.7.19 places one read differently, so 3797 is not shown."""
    original = _alleles(BAMAdapter().extract_profile(str(ORIGINAL)))
    again = _alleles(BAMAdapter().extract_profile(str(path)))
    shown = original.keys() & again.keys()
    assert {p: again[p] for p in shown} == {p: original[p] for p in shown}


def _on_rcrs_contig(path: Path, out: Path) -> str:
    """The elongated fixture's records on a 16,569-bp contig: its reads across the
    origin then run past the end, and those in the repeat (mapping quality 0, their copy
    in XA) are at mapping quality 37, as RealignSAMFile writes them."""
    with pysam.AlignmentFile(str(path)) as bam:
        header = bam.header.to_dict()
        header["SQ"] = [{"SN": header["SQ"][0]["SN"], "LN": LAST}]
        with pysam.AlignmentFile(str(out), "wb", header=header) as written:
            for read in bam.fetch(until_eof=True):
                moved = pysam.AlignedSegment.from_dict(read.to_dict(), written.header)
                if is_repeat_twin(read, ELONGATION):
                    moved.mapping_quality = 37
                written.write(moved)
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
FIRST = [(5 + 7 * k, 50) for k in range(4)]  # wholly in 1-500
# Read: (contig start, molecule start, length, mapping quality, tags), 0-based
Read = tuple[int, int, int, int, dict]


def _twin(start: int, shift: int) -> dict:
    """bwa's tags for a read with two equal hits, the other ``shift`` away."""
    return {"XT": "R", "X0": 2, "XA": f"chrM,+{start + shift + 1},60M,0;"}


def _write(path: Path, length: int, reads: list[Read], md5: str = "") -> str:
    """Reads on a contig of ``length``; the bases are the molecule's."""
    sq = {"SN": "chrM", "LN": length, **({"M5": md5} if md5 else {})}
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [sq]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, (start, at, size, quality, tags) in enumerate(sorted(reads, key=lambda r: r[0])):
            read = pysam.AlignedSegment(out.header)
            read.query_name, read.query_sequence = f"r{k}", CIRCULAR[at : at + size]
            read.reference_id, read.reference_start = 0, start
            read.mapping_quality, read.cigartuples = quality, [(0, size)]
            read.query_qualities = pysam.qualitystring_to_array("I" * size)
            for tag, value in tags.items():
                read.set_tag(tag, value)
            out.write(read)
    pysam.index(str(path))
    return str(path)


def _elongated(path: Path, md5: str = "") -> str:
    """As an aligner writes them: the reads in the repeated part at mapping quality 0,
    their twin in XA."""
    reads: list[Read] = [(s, s, n, 60, {}) for s, n in CROSSING]
    reads += [(s, s, n, 0, _twin(s, -LAST)) for s, n in PAST]
    reads += [(s, s, n, 0, _twin(s, LAST)) for s, n in FIRST]
    return _write(path, LAST + ELONGATION, reads, md5)


def _realigned(path: Path) -> str:
    """The same reads on rCRS: those across the origin past its end, the rest from 1."""
    reads: list[Read] = [(s, s, n, 60, {}) for s, n in CROSSING]
    reads += [(s - LAST, s, n, 60, {}) for s, n in PAST]
    reads += [(s, s, n, 60, {}) for s, n in FIRST]
    return _write(path, LAST, reads)


@pytest.mark.parametrize(
    "options", [{}, {"damage_filter": DamageFilter()}], ids=["pileup", "per read"]
)
def test_an_elongated_contig_reads_as_the_reads_on_rcrs(tmp_path: Path, options: dict) -> None:
    elongated = BAMAdapter().extract_profile(_elongated(tmp_path / "e.bam"), **options)
    realigned = BAMAdapter().extract_profile(_realigned(tmp_path / "r.bam"), **options)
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


@pytest.mark.parametrize(
    "tags",
    [
        {},
        {"XT": "R", "X0": 3},
        {"XA": "chrM,+9001,50M,0;"},
        {"XA": "chrM,+16575,50M,0;chrM,+9001,50M,0;"},
        {"XA": "chrM,-16575,50M,0;"},
    ],
    ids=["no tags", "three hits", "another place", "twin and another", "other strand"],
)
def test_a_low_quality_read_without_only_its_twin_is_not_read(tmp_path: Path, tags: dict) -> None:
    """Only a read whose one other hit is its own copy across the repeat is read below
    the mapping quality."""
    path = _write(tmp_path / "e.bam", LAST + ELONGATION, [(5, 5, 50, 0, tags)])
    assert 10 not in BAMAdapter().extract_profile(path).covered_positions


def test_a_low_quality_read_partly_outside_the_repeat_is_not_read(tmp_path: Path) -> None:
    path = _write(tmp_path / "e.bam", LAST + ELONGATION, [(470, 470, 50, 0, _twin(470, LAST))])
    assert 480 not in BAMAdapter().extract_profile(path).covered_positions


def test_on_rcrs_a_low_quality_read_with_a_twin_tag_is_not_read(tmp_path: Path) -> None:
    path = _write(tmp_path / "r.bam", LAST, [(5, 5, 50, 0, _twin(5, LAST))])
    assert 10 not in BAMAdapter().extract_profile(path).covered_positions


@pytest.mark.parametrize("length", [LAST - 2, 2 * LAST, 2 * LAST + 5])
def test_a_contig_not_rcrs_and_part_of_it_again_is_refused(tmp_path: Path, length: int) -> None:
    """Only 16,569 + N with 10 <= N < 16,569 can be an elongated rCRS."""
    path = _write(tmp_path / "x.bam", length, [(1000, 1000, 100, 60, {})])
    with pytest.raises(ValueError, match="bp, not"):
        BAMAdapter().extract_profile(path)


def test_a_contig_9_bases_longer_than_rcrs_is_refused(tmp_path: Path) -> None:
    """MIN_ELONGATION is 10: hg19's chrM is 16,571 bp."""
    path = _write(tmp_path / "x.bam", LAST + 9, [(1000, 1000, 100, 60, {})])
    with pytest.raises(ValueError, match="bp, not"):
        BAMAdapter().extract_profile(path)


def test_a_contig_10_bases_longer_than_rcrs_is_read(tmp_path: Path) -> None:
    path = _write(tmp_path / "x.bam", LAST + 10, [(1000, 1000, 100, 60, {})])
    assert 1050 in BAMAdapter().extract_profile(path).covered_positions


def _damaged(path: Path, length: int, shift: int, twin: bool = False) -> str:
    """Reads of rCRS's first 500 bases, each starting on a C read as T (damage), written
    ``shift`` along the contig (16,569: on the elongated copy); with ``twin``, at mapping
    quality 0 with their copy in XA, as bwa writes them there."""
    starts = [s for s in range(0, ELONGATION - 50) if R[s] == "C"][:20]
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrM", "LN": length}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, start in enumerate(starts):
            read = pysam.AlignedSegment(out.header)
            read.query_name, read.query_sequence = f"r{k}", "T" + R[start + 1 : start + 50]
            read.reference_id, read.reference_start = 0, start + shift
            read.mapping_quality, read.cigartuples = 0 if twin else 60, [(0, 50)]
            read.query_qualities = pysam.qualitystring_to_array("I" * 50)
            for tag, value in (_twin(start + shift, -shift) if twin else {}).items():
                read.set_tag(tag, value)
            out.write(read)
    pysam.index(str(path))
    return str(path)


def test_the_damage_estimate_counts_reads_wholly_past_16569(tmp_path: Path) -> None:
    """They took sampling slots but none of their bases was counted."""
    elongated = _damaged(tmp_path / "e.bam", LAST + ELONGATION, LAST)
    on_rcrs = _damaged(tmp_path / "r.bam", LAST, 0)
    damage = DamageFilter()
    assert damage.estimate_damage(elongated) == damage.estimate_damage(on_rcrs)


def test_the_library_fit_counts_reads_wholly_past_16569(tmp_path: Path) -> None:
    elongated = _damaged(tmp_path / "e.bam", LAST + ELONGATION, LAST)
    on_rcrs = _damaged(tmp_path / "r.bam", LAST, 0)
    assert fit_library(elongated) == fit_library(on_rcrs)


def test_an_elongated_contig_of_another_name_is_found_by_its_length(tmp_path: Path) -> None:
    """A contig named none of the known mtDNA names is the mtDNA if it is the only one of
    rCRS's length, or of an elongated rCRS's."""
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "1", "LN": 248_956_422}, {"SN": "mito_500", "LN": LAST + ELONGATION}],
    }
    path = tmp_path / "named.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        read = pysam.AlignedSegment(out.header)
        read.query_name, read.query_sequence = "r", R[1000:1100]
        read.reference_id, read.reference_start = 1, 1000
        read.mapping_quality, read.cigartuples = 60, [(0, 100)]
        read.query_qualities = pysam.qualitystring_to_array("I" * 100)
        out.write(read)
    pysam.index(str(path))
    assert 1050 in BAMAdapter().extract_profile(str(path)).covered_positions


def test_the_damage_estimate_reads_repeat_twins(tmp_path: Path) -> None:
    """Reads in the repeated first bases at mapping quality 0, their copy in XA: the
    damage estimate takes them as the calls do."""
    elongated = _damaged(tmp_path / "e.bam", LAST + ELONGATION, LAST, twin=True)
    on_rcrs = _damaged(tmp_path / "r.bam", LAST, 0)
    damage = DamageFilter()
    assert damage.estimate_damage(elongated) == damage.estimate_damage(on_rcrs)


def test_the_library_fit_reads_repeat_twins(tmp_path: Path) -> None:
    elongated = _damaged(tmp_path / "e.bam", LAST + ELONGATION, LAST, twin=True)
    on_rcrs = _damaged(tmp_path / "r.bam", LAST, 0)
    assert fit_library(elongated) == fit_library(on_rcrs)


def test_a_scaffold_taken_by_its_length_says_so_when_refused(tmp_path: Path) -> None:
    """An unnamed contig of an elongated rCRS's length is taken as the mtDNA by its
    length alone; when its reads are not rCRS, the refusal says it was taken that way."""
    other = "".join("ACGT"[(k * 7 + k // 3) % 4] for k in range(LAST + 31))
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "scaffold_9", "LN": LAST + 31}],
    }
    path = tmp_path / "scaffold.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, start in enumerate(range(0, 3000, 50)):
            read = pysam.AlignedSegment(out.header)
            read.query_name, read.query_sequence = f"r{k}", other[start : start + 100]
            read.reference_id, read.reference_start = 0, start
            read.mapping_quality, read.cigartuples = 60, [(0, 100)]
            read.query_qualities = pysam.qualitystring_to_array("I" * 100)
            out.write(read)
    pysam.index(str(path))
    with pytest.raises(ValueError, match="by its length alone"):
        BAMAdapter().extract_profile(str(path))
