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


def _two_contig_bam(
    path: Path, sq: tuple = HG19_RCRS_SQ, mode: str = "wb", on: tuple = (1,), **kwargs
) -> str:
    """Reads of rCRS sequence across the genome on each contig of ``on`` (by index in
    ``sq``; default: the second only)."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [dict(entry) for entry in sq]}
    ref = rcrs_sequence()
    with pysam.AlignmentFile(str(path), mode, header=header, **kwargs) as out:
        starts = [(contig, start) for contig in on for start in range(0, 16400, 50)]
        for k, (contig, start) in enumerate(sorted(starts)):
            read = pysam.AlignedSegment(out.header)
            read.query_name = f"r{k}"
            read.query_sequence = ref[start : start + 100]
            read.reference_id, read.reference_start = contig, start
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


# B16: a refused contig was passed over even when it held the reads, so a BAM
# whose reads are on hg19's chrM, beside an empty rCRS chrMT, gave NA, status ok, exit 0
# instead of the hg19 refusal. A contig that fails the rCRS check is passed over only if
# no read is aligned to it; reads on it refuse the file, whether or not the rCRS contig
# has reads too (reads split between two mtDNA references cannot be read as one sample).


def _cram(path: Path, on: tuple) -> str:
    fasta = path.with_suffix(".fa")
    fasta.write_text(f">chrM\n{rcrs_sequence()}AC\n>chrMT\n{rcrs_sequence()}\n")
    pysam.faidx(str(fasta))
    cram = _two_contig_bam(path, mode="wc", on=on, reference_filename=str(fasta))
    fasta.rename(path.with_suffix(".moved.fa"))
    return cram


def _alignments(tmp_path: Path, kind: str, on: tuple) -> str:
    if kind == "cram":
        return _cram(tmp_path / "reads.cram", on)
    return _two_contig_bam(tmp_path / "reads.bam", on=on)


@pytest.mark.parametrize("kind", ["bam", "cram"])
@pytest.mark.parametrize("on", [(0,), (0, 1)], ids=["hg19-only", "both"])
def test_reads_on_the_refused_contig_refuse_the_file(tmp_path: Path, kind: str, on: tuple) -> None:
    path = _alignments(tmp_path, kind, on)
    with pytest.raises(ValueError, match=r"contig 'chrM' is 16571 bp") as refused:
        BAMAdapter().extract_profile(path)
    assert str(refused.value).startswith(f"{path}: ")


@pytest.mark.parametrize("kind", ["bam", "cram"])
def test_classify_refuses_reads_on_the_refused_contig(tmp_path: Path, kind: str) -> None:
    path = _alignments(tmp_path, kind, (0,))
    result = CliRunner().invoke(main, ["classify", path, "--tree-type", "rcrs", "-q"])
    assert result.exit_code == 1
    header, line = result.stdout.splitlines()[:2]
    row = dict(zip(header.split("\t"), line.split("\t"), strict=True))
    assert row["status"] == "error"
    assert f"{path}: the mtDNA contig 'chrM' is 16571 bp" in row["error"]


@pytest.mark.parametrize("kind", ["bam", "cram"])
def test_damage_refuses_reads_on_the_refused_contig(tmp_path: Path, kind: str) -> None:
    path = _alignments(tmp_path, kind, (0,))
    result = CliRunner().invoke(main, ["damage", path])
    assert result.exit_code == 1
    assert f"{path}: the mtDNA contig 'chrM' is 16571 bp" in result.stderr


def test_a_cram_with_reads_on_the_rcrs_contig_only_is_still_read(tmp_path: Path) -> None:
    profile = BAMAdapter().extract_profile(_cram(tmp_path / "reads.cram", (1,)))
    assert len(profile.covered_positions) > 16000


# Without an index, whether the refused contig holds reads cannot be told, and
# "'chrM' holds reads ... Realign" was given even when only the rCRS contig had reads. The
# refusal says to index the file instead, and says so first: the contig's own
# "Realign to rCRS" advice is wrong when the reads are on the rCRS contig only.

NO_INDEX = "has no index"


@pytest.mark.parametrize("on", [(1,), (0,), (0, 1)], ids=["rcrs-only", "hg19-only", "both"])
def test_an_unindexed_file_with_both_contigs_is_refused_until_indexed(
    tmp_path: Path, on: tuple
) -> None:
    bam = _two_contig_bam(tmp_path / "reads.bam", on=on)
    Path(f"{bam}.bai").unlink()
    with pytest.raises(ValueError) as refused:
        BAMAdapter().extract_profile(bam)
    message = str(refused.value)
    assert message.startswith(f"{bam}: ")
    first = message.removeprefix(f"{bam}: ").split(". ")[0]
    assert NO_INDEX in first
    assert "samtools index" in first
    assert "holds reads" not in message
