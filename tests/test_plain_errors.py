"""A file that cannot be read fails its row with one plain-English line naming the file
(TASKS.md B12): no byte-string quoting, no ``[Errno N]``, no traceback, and no htslib
message on stderr; ``classify`` exits 1."""

from __future__ import annotations

import gzip
import json
from collections.abc import Callable
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.cli import main

FIXTURES = Path(__file__).parent / "fixtures"
GOOD_BAM = FIXTURES / "ERR1341839.chrM.bam"

VCF_HEAD = (
    "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
)
DUPLICATE_SAMPLES_VCF = f"{VCF_HEAD}\tA\tB\tA\nchrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\t1\t1\n"
BAD_POSITION_VCF = f"{VCF_HEAD}\tA\nchrM\tnotanumber\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"


def _write(name: str, data: bytes) -> Callable[[Path], Path]:
    def make(tmp: Path) -> Path:
        path = tmp / name
        path.write_bytes(data)
        return path

    return make


def _truncated_bam(tmp: Path) -> Path:
    data = GOOD_BAM.read_bytes()
    return _write("truncated.bam", data[: len(data) // 2])(tmp)


def _truncated_vcf_gz(tmp: Path) -> Path:
    data = gzip.compress(DUPLICATE_SAMPLES_VCF.encode() * 50)
    return _write("truncated.vcf.gz", data[: len(data) // 2])(tmp)


def _headerless_bam(tmp: Path) -> Path:
    path = tmp / "noheader.bam"
    with pysam.BGZFile(str(path), "wb") as handle:
        handle.write(b"")
    return path


def _directory(name: str) -> Callable[[Path], Path]:
    def make(tmp: Path) -> Path:
        path = tmp / name
        path.mkdir()
        return path

    return make


#: name -> (writer, a phrase the row's error must hold)
BROKEN: dict[str, tuple] = {
    "truncated-bam": (_truncated_bam, "truncated"),
    "headerless-bam": (_headerless_bam, "alignment"),
    "text-as-bam": (_write("text.bam", b"hello, not a BAM\n"), "alignment"),
    "empty-bam": (_write("empty.bam", b""), "alignment"),
    "text-as-cram": (_write("text.cram", b"not a CRAM\n"), "alignment"),
    "vcf-bad-header": (_write("bad.vcf", b"##fileformat=VCFv4.2\n#CHROM\tPOS\n1\t2\n"), "VCF"),
    "vcf-binary": (_write("binary.vcf", b"\x00\x01binary\xff\xfe\n"), "not a VCF"),
    "vcf-duplicate-samples": (
        _write("dup.vcf", DUPLICATE_SAMPLES_VCF.encode()),
        "sample 'A' more than once",
    ),
    "vcf-bad-record": (_write("badpos.vcf", BAD_POSITION_VCF.encode()), "record"),
    "vcf-empty": (_write("empty.vcf", b""), "not a VCF"),
    "vcf-gz-truncated": (_truncated_vcf_gz, "truncated"),
    "vcf-gz-not-gzip": (_write("plain.vcf.gz", b"plain text\n"), "not a VCF"),
    "hsd-binary": (_write("binary.hsd", b"\xff\xfe\x00garbage\x80\n"), "not a text file"),
    "hsd-empty": (_write("empty.hsd", b""), "No samples"),
    "fasta-empty": (_write("empty.fasta", b""), "No samples"),
    "directory-bam": (_directory("dir.bam"), "is a directory"),
    "directory-vcf": (_directory("dir.vcf"), "is a directory"),
    "directory-hsd": (_directory("dir.hsd"), "is a directory"),
    "directory-fasta": (_directory("dir.fasta"), "is a directory"),
}


@pytest.mark.parametrize("case", sorted(BROKEN))
def test_a_broken_input_fails_its_row_in_plain_words(
    case: str, tmp_path: Path, capfd: pytest.CaptureFixture
) -> None:
    make, phrase = BROKEN[case]
    path = make(tmp_path)
    args = ["classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args)
    htslib = capfd.readouterr().err  # htslib writes to file descriptor 2 itself
    assert result.exit_code == 1, result.output
    (row,) = json.loads(result.stdout)
    error = row["error"]
    assert row["status"] == "error"
    assert str(path) in error
    assert phrase in error
    assert "\n" not in error and "Traceback" not in error
    assert "b'" not in error and "[Errno" not in error and "mode=" not in error
    assert "[E::" not in htslib and "[W::" not in htslib
