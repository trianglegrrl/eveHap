"""What htslib would say about a VCF reaches the user in plain words (TASKS.md B12): a
record that cannot be read names its line, position and fault in the row's error, and a
FORMAT field the header does not declare is a warning on stderr naming the field. No
raw htslib line is printed, and htslib's verbosity is restored after every read."""

from __future__ import annotations

import errno
import gzip
import json
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.adapters.vcf import VCFAdapter, _open_vcf
from evehap.cli import BUNDLED_REFERENCE, main
from evehap.inputs import file_error_reason

HEAD = (
    "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
)
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
FIVE_SAMPLES = "\tS1\tS2\tS3\tS4\tS5\n"
GOOD_RECORD = "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\t1\t1\t1\t1\n"
#: Line 6 of SHORT_RECORD_VCF: one genotype column where the header declares five
SHORT_RECORD_VCF = (
    HEAD + COLUMNS + FIVE_SAMPLES + GOOD_RECORD + "chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"
)
#: Line 6 of BAD_POSITION_VCF: POS is not a number
BAD_POSITION_VCF = (
    HEAD
    + COLUMNS
    + FIVE_SAMPLES
    + GOOD_RECORD
    + "chrM\tXX\t.\tA\tG\t.\tPASS\t.\tGT\t1\t1\t1\t1\t1\n"
)
#: FORMAT DP and AD used on every record, declared nowhere: htslib reads them as text
UNDECLARED_VCF = (
    HEAD
    + COLUMNS
    + "\tS1\n"
    + "".join(
        f"chrM\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT:DP:AD\t1:30:0,30\n"
        for pos, ref, alt in [(73, "A", "G"), (263, "A", "G"), (750, "A", "G"), (1438, "A", "G")]
    )
)
#: A verbosity no eveHap code sets, so a restore to it is told from a reset
CALLER_VERBOSITY = 2


def _classify(path: Path, capfd: pytest.CaptureFixture) -> tuple:
    args = ["classify", str(path), "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args)
    htslib = capfd.readouterr().err  # htslib writes to file descriptor 2 itself
    return result, json.loads(result.stdout), htslib


def _bgzipped(tmp_path: Path, text: str) -> Path:
    plain = tmp_path / "plain.vcf"
    plain.write_text(text)
    out = tmp_path / "records.vcf.gz"
    pysam.tabix_compress(str(plain), str(out))
    return out


def _indexed(tmp_path: Path, text: str) -> Path:
    out = _bgzipped(tmp_path, text)
    pysam.tabix_index(str(out), preset="vcf")
    return out


def _plain(tmp_path: Path, text: str) -> Path:
    path = tmp_path / "records.vcf"
    path.write_text(text)
    return path


@pytest.mark.parametrize(
    "write", [_plain, _bgzipped, _indexed], ids=["vcf", "vcf.gz", "indexed-vcf.gz"]
)
def test_a_record_with_too_few_sample_columns_is_named(
    tmp_path: Path, capfd: pytest.CaptureFixture, write
) -> None:
    path = write(tmp_path, SHORT_RECORD_VCF)
    result, rows, htslib = _classify(path, capfd)
    assert result.exit_code == 1
    error = rows[0]["error"]
    assert error.startswith(f"{path}: ")
    assert "line 6 (chrM:263)" in error
    assert "1 sample column where the header declares 5" in error
    assert "[E::" not in htslib and "[W::" not in htslib


def test_an_indexed_file_names_the_mtdna_record_not_an_earlier_unread_one(
    tmp_path: Path, capfd: pytest.CaptureFixture
) -> None:
    """With an index htslib reads only the mtDNA contig's records: a short chr1 record
    before them is never read, so the fault named is the chrM one (review-u)."""
    text = (
        HEAD.replace("##contig", "##contig=<ID=chr1,length=1000>\n##contig", 1)
        + COLUMNS
        + FIVE_SAMPLES
        + "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t1\t1\n"
        + SHORT_RECORD_VCF.split(FIVE_SAMPLES, 1)[1]
    )
    path = _indexed(tmp_path, text)
    result, rows, htslib = _classify(path, capfd)
    assert result.exit_code == 1
    error = rows[0]["error"]
    assert "line 8 (chrM:263): 1 sample column where the header declares 5" in error
    assert "vcf_parse" not in error and "chr1" not in error
    assert "[E::" not in htslib


def test_an_indexed_file_with_a_fault_only_off_mtdna_is_classified(
    tmp_path: Path, capfd: pytest.CaptureFixture
) -> None:
    text = (
        HEAD.replace("##contig", "##contig=<ID=chr1,length=1000>\n##contig", 1)
        + COLUMNS
        + FIVE_SAMPLES
        + "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t1\t1\n"
        + GOOD_RECORD
    )
    result, rows, _ = _classify(_indexed(tmp_path, text), capfd)
    assert result.exit_code == 0, rows
    assert {row["status"] for row in rows} == {"ok"}


def test_a_record_whose_position_is_not_a_number_is_named(
    tmp_path: Path, capfd: pytest.CaptureFixture
) -> None:
    path = _plain(tmp_path, BAD_POSITION_VCF)
    result, rows, htslib = _classify(path, capfd)
    assert result.exit_code == 1
    assert "line 6: the position 'XX' is not a whole number" in rows[0]["error"]
    assert "[E::" not in htslib


def test_a_record_cut_short_is_named(tmp_path: Path, capfd: pytest.CaptureFixture) -> None:
    path = _plain(tmp_path, HEAD + COLUMNS + FIVE_SAMPLES + GOOD_RECORD + "chrM\t300\t.\tA\n")
    result, rows, htslib = _classify(path, capfd)
    assert result.exit_code == 1
    assert "line 6 (chrM:300): 4 columns where a record needs at least 8" in rows[0]["error"]
    assert "[E::" not in htslib


def test_undeclared_format_fields_are_read_and_named_on_stderr(
    tmp_path: Path, capfd: pytest.CaptureFixture
) -> None:
    path = _plain(tmp_path, UNDECLARED_VCF)
    result, rows, htslib = _classify(path, capfd)
    assert result.exit_code == 0, rows
    assert rows[0]["status"] == "ok"
    assert rows[0]["haplogroup"]
    for name in ("DP", "AD"):
        assert f"FORMAT field '{name}' is not declared in the header" in result.stderr
    assert result.stderr.count("'DP' is not declared") == 1
    assert "[W::" not in htslib


def test_two_samples_of_a_file_warn_once(tmp_path: Path) -> None:
    two = UNDECLARED_VCF.replace("\tS1\n", "\tS1\tS2\n").replace("0,30\n", "0,30\t1:30:0,30\n")
    path = _plain(tmp_path, two)
    result = CliRunner().invoke(main, ["classify", str(path), "-q"])
    assert result.exit_code == 0, result.output
    assert result.stderr.count("'DP' is not declared") == 1


@pytest.mark.parametrize(
    "text",
    [SHORT_RECORD_VCF, BAD_POSITION_VCF, UNDECLARED_VCF, "not a VCF\n"],
    ids=["short-record", "bad-position", "undeclared", "not-a-vcf"],
)
def test_htslib_verbosity_is_restored_after_a_read(tmp_path: Path, text: str) -> None:
    path = str(_plain(tmp_path, text))
    previous = pysam.set_verbosity(CALLER_VERBOSITY)
    try:
        adapter = VCFAdapter(str(BUNDLED_REFERENCE))
        for read in (adapter.list_samples, lambda p: list(adapter.extract_profiles(p))):
            try:
                read(path)
            except ValueError:
                pass
            assert pysam.get_verbosity() == CALLER_VERBOSITY
    finally:
        pysam.set_verbosity(previous)


def test_a_file_system_error_while_reading_is_raised_as_it_is(tmp_path: Path) -> None:
    # An error with an errno is the file system's, not a malformed record
    path = str(_plain(tmp_path, UNDECLARED_VCF))
    with pytest.raises(OSError) as raised:
        with _open_vcf(path):
            raise OSError(errno.EIO, "Input/output error")
    assert raised.type is OSError and raised.value.errno == errno.EIO


def test_a_sample_named_twice_in_a_gzipped_vcf_is_named(tmp_path: Path) -> None:
    twice = UNDECLARED_VCF.replace("\tS1\n", "\tS1\tS2\tS1\n")
    path = tmp_path / "twice.vcf.gz"
    path.write_bytes(gzip.compress(twice.encode()))
    result = CliRunner().invoke(main, ["classify", str(path), "-q"])
    assert result.exit_code == 1
    assert "the VCF header names sample 'S1' more than once" in result.stdout


def test_a_file_system_error_reads_as_its_reason() -> None:
    error = PermissionError(errno.EACCES, "Permission denied", "/data/x.hsd")
    assert file_error_reason(error) == "cannot be read: Permission denied"
