"""Which mtDNA contig of a BAM/CRAM is read, and naming the file refused (TASKS.md B16, B17).

With several inputs, "The BAM's mtDNA contig 'chrM' has M5 ..." did not say which file
was refused. The refusal now names it, from the adapter and from ``evehap damage`` (B17).
"""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.adapters.bam import BAMAdapter
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from tests.test_adapters.test_bam_contig_check import HG19_CHRM_LENGTH, _bam


@pytest.mark.parametrize(
    ("length", "md5"), [(HG19_CHRM_LENGTH, None), (16569, "0" * 32)], ids=["length", "m5"]
)
def test_the_refusal_names_the_file(tmp_path: Path, length: int, md5: str | None) -> None:
    bam = _bam(tmp_path / "other.bam", length, md5=md5)
    with pytest.raises(ValueError) as refused:
        BAMAdapter().extract_profile(bam)
    assert str(refused.value).startswith(f"{bam}: ")


def test_damage_names_the_refused_file(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "hg19.bam", HG19_CHRM_LENGTH)
    result = CliRunner().invoke(main, ["damage", bam])
    assert result.exit_code == 1
    assert f"{bam}: " in result.stderr


# TASKS.md B16: a header with both a 16,571-bp chrM (hg19) and an rCRS chrMT took the first
# known name, chrM, and refused the file, although chrMT is rCRS and holds the reads. Among
# the known names, the first that passes the rCRS check is used.

HG19_RCRS_SQ = ({"SN": "chrM", "LN": HG19_CHRM_LENGTH}, {"SN": "chrMT", "LN": 16569})


def _two_contig_bam(path: Path, sq: tuple = HG19_RCRS_SQ, mode: str = "wb", **kwargs) -> str:
    """Reads of rCRS sequence across the genome, all on the second contig."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [dict(entry) for entry in sq]}
    ref = rcrs_sequence()
    with pysam.AlignmentFile(str(path), mode, header=header, **kwargs) as out:
        for k, start in enumerate(range(0, 16400, 50)):
            read = pysam.AlignedSegment(out.header)
            read.query_name = f"r{k}"
            read.query_sequence = ref[start : start + 100]
            read.reference_id, read.reference_start = 1, start
            read.mapping_quality, read.cigartuples = 60, [(0, 100)]
            read.query_qualities = pysam.qualitystring_to_array("I" * 100)
            out.write(read)
    pysam.index(str(path))
    return str(path)


def test_the_rcrs_contig_is_read_beside_an_hg19_chrm(tmp_path: Path) -> None:
    profile = BAMAdapter().extract_profile(_two_contig_bam(tmp_path / "both.bam"))
    assert len(profile.covered_positions) > 16000


def test_classify_and_damage_read_the_rcrs_contig(tmp_path: Path) -> None:
    bam = _two_contig_bam(tmp_path / "both.bam")
    classify = CliRunner().invoke(main, ["classify", bam, "--tree-type", "rcrs", "-q"])
    assert classify.exit_code == 0, classify.stderr
    assert "\tH2a2a1\t" in classify.stdout
    damage = CliRunner().invoke(main, ["damage", bam])
    assert "16571" not in damage.output + damage.stderr


def test_a_cram_with_both_contigs_decodes_the_rcrs_one(tmp_path: Path) -> None:
    """Decoded with the bundled rCRS under chrMT's name, without --reference."""
    fasta = tmp_path / "both.fa"
    fasta.write_text(f">chrM\n{rcrs_sequence()}AC\n>chrMT\n{rcrs_sequence()}\n")
    pysam.faidx(str(fasta))
    cram = _two_contig_bam(tmp_path / "both.cram", mode="wc", reference_filename=str(fasta))
    fasta.rename(tmp_path / "moved.fa")
    profile = BAMAdapter().extract_profile(cram)
    assert len(profile.covered_positions) > 16000


def test_when_no_known_contig_is_rcrs_the_first_ones_reason_is_given(tmp_path: Path) -> None:
    sq = ({"SN": "chrM", "LN": HG19_CHRM_LENGTH}, {"SN": "chrMT", "LN": 16570})
    bam = _two_contig_bam(tmp_path / "neither.bam", sq)
    with pytest.raises(ValueError, match=r"contig 'chrM' is 16571 bp"):
        BAMAdapter().extract_profile(bam)


def test_the_first_known_name_wins_when_both_are_rcrs(tmp_path: Path) -> None:
    sq = ({"SN": "chrM", "LN": 16569}, {"SN": "chrMT", "LN": 16569})
    profile = BAMAdapter().extract_profile(_two_contig_bam(tmp_path / "two.bam", sq))
    assert not profile.covered_positions  # the reads are on chrMT; chrM is first
