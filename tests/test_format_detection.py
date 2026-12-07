"""Input format detection reads the file, not only its extension (TASKS.md B8).

``detect_format`` went by extension alone: ``.fas`` and ``.sam`` were unknown, every
``.txt`` or ``.csv`` was taken for a microarray export (an HSD or FASTA saved as ``.txt``
failed as one), and ``--format bogus`` was accepted.
"""

from __future__ import annotations

import gzip
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.inputs import detect_format

FIXTURES = Path(__file__).parent / "fixtures"
RCRS_FASTA = Path(__file__).parent.parent / "evehap" / "data" / "reference" / "rCRS.fasta"
HSD_TEXT = "SampleID\tRange\tHaplogroup\tPolymorphisms\nS1\t1-16569\t?\t73G\t263G\n"
VCF_TEXT = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
ARRAY_TEXT = "# rsid\tchromosome\tposition\tgenotype\nrs1\tMT\t73\tG\n"
SAM_TEXT = "@HD\tVN:1.6\n@SQ\tSN:chrM\tLN:16569\n"


def _write(path: Path, text: str) -> str:
    path.write_text(text)
    return str(path)


@pytest.mark.parametrize("name", ["s.fas", "s.fsa", "s.FASTA", "s.fas.gz"])
def test_more_fasta_extensions_are_fasta(tmp_path: Path, name: str) -> None:
    assert detect_format(_write(tmp_path / name, ">s\nACGT\n")) == "fasta"


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        (HSD_TEXT, "hsd"),
        (">s\nACGT\n", "fasta"),
        (VCF_TEXT, "vcf"),
        (ARRAY_TEXT, "microarray"),
        ("just some notes\n", "unknown"),
    ],
    ids=["hsd", "fasta", "vcf", "array", "notes"],
)
@pytest.mark.parametrize("suffix", [".txt", ".csv", ".data", ""])
def test_a_text_file_is_read_to_tell_its_format(
    tmp_path: Path, text: str, expected: str, suffix: str
) -> None:
    assert detect_format(_write(tmp_path / f"sample{suffix}", text)) == expected


def test_a_bam_without_its_extension_is_a_bam(tmp_path: Path) -> None:
    renamed = tmp_path / "sample.data"
    shutil.copy(FIXTURES / "ERR1341819.chrM.bam", renamed)
    assert detect_format(str(renamed)) == "bam"


def test_a_gzipped_vcf_without_its_extension_is_a_vcf(tmp_path: Path) -> None:
    path = tmp_path / "calls.gz"
    path.write_bytes(gzip.compress(VCF_TEXT.encode()))
    assert detect_format(str(path)) == "vcf"


def test_a_sam_file_is_named_and_refused_with_how_to_convert_it(tmp_path: Path) -> None:
    sam = _write(tmp_path / "reads.sam", SAM_TEXT)
    assert detect_format(sam) == "sam"
    result = CliRunner().invoke(main, ["classify", sam, "-q"])
    assert result.exit_code == 1
    assert "SAM" in result.stderr and "samtools" in result.stderr


def test_an_hsd_saved_as_txt_is_classified(tmp_path: Path) -> None:
    hsd = _write(tmp_path / "samples.txt", HSD_TEXT)
    result = CliRunner().invoke(main, ["classify", hsd, "-q"])
    assert result.exit_code == 0, result.stderr
    assert "\tS1\t" in result.stdout


def test_a_directory_or_missing_path_is_unknown(tmp_path: Path) -> None:
    assert detect_format(str(tmp_path)) == "unknown"
    assert detect_format(str(tmp_path / "missing.data")) == "unknown"


def test_an_unknown_format_option_is_a_usage_error() -> None:
    result = CliRunner().invoke(main, ["classify", str(RCRS_FASTA), "--format", "bogus"])
    assert result.exit_code == 2
    assert "bogus" in result.stderr
