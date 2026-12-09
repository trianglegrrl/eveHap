"""A BAM aligned to another mtDNA reference is refused, not read as rCRS (TASKS.md A18).

hg19's chrM is the Yoruba sequence (NC_001807, 16,571 bp): its coordinates are shifted
against rCRS, so reading it as rCRS gives thousands of false variants and a wrong call.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.adapters.bam import BAMAdapter
from evehap.cli import main
from evehap.core.damage import DamageFilter
from evehap.core.roots import rcrs_sequence

# md5 of rCRS, upper case without line breaks, as a SAM @SQ M5 tag gives it (computed from
# the bundled evehap/data/reference/rCRS.fasta)
RCRS_MD5 = "c68f52674c9fb33aef52dcf399755519"
HG19_CHRM_LENGTH = 16571


def _bam(path: Path, length: int, md5: str | None = None, contig: str = "chrM") -> str:
    """A small indexed BAM: 40 reads of rCRS sequence on one contig."""
    sq = {"SN": contig, "LN": length, **({"M5": md5} if md5 else {})}
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [sq]}
    ref = rcrs_sequence()
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, start in enumerate(range(1000, 5000, 100)):
            read = pysam.AlignedSegment(out.header)
            read.query_name = f"r{k}"
            read.query_sequence = ref[start : start + 100]
            read.reference_id, read.reference_start = 0, start
            read.mapping_quality, read.cigartuples = 60, [(0, 100)]
            read.query_qualities = pysam.qualitystring_to_array("I" * 100)
            out.write(read)
    pysam.index(str(path))
    return str(path)


def test_bundled_rcrs_md5() -> None:
    assert hashlib.md5(rcrs_sequence().encode()).hexdigest() == RCRS_MD5


def test_hg19_length_is_refused(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "hg19.bam", HG19_CHRM_LENGTH)
    with pytest.raises(ValueError, match=r"16571.*NC_001807"):
        BAMAdapter().extract_profile(bam)


def test_rcrs_length_with_another_md5_is_refused(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "other.bam", 16569, md5="0" * 32)
    with pytest.raises(ValueError, match="M5"):
        BAMAdapter().extract_profile(bam)


@pytest.mark.parametrize("md5", [None, RCRS_MD5, RCRS_MD5.upper()])
def test_rcrs_contig_is_read(tmp_path: Path, md5: str | None) -> None:
    profile = BAMAdapter().extract_profile(_bam(tmp_path / "ok.bam", 16569, md5=md5))
    # Positions 1001-5000, less 3107 (N in rCRS)
    assert len(profile.covered_positions) == 3999


def test_nc_012920_name_is_read(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "nc.bam", 16569, contig="NC_012920.1")
    assert BAMAdapter().extract_profile(bam).covered_positions


def test_classify_names_the_problem(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "hg19.bam", HG19_CHRM_LENGTH)
    result = CliRunner().invoke(main, ["classify", bam, "--tree-type", "rcrs", "-q"])
    assert result.exit_code == 1
    assert "NC_001807" in result.output
    assert "rCRS" in result.output


def test_damage_estimate_refuses_hg19(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "hg19.bam", HG19_CHRM_LENGTH)
    with pytest.raises(ValueError, match="NC_001807"):
        DamageFilter().estimate_damage(bam)
