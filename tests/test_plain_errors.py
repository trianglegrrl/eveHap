"""A file that cannot be read fails its row with one plain-English line naming the file
(TASKS.md B12): no byte-string quoting, no ``[Errno N]``, no traceback, and no htslib
message on stderr; ``classify`` exits 1."""

from __future__ import annotations

import gzip
import json
import os
import random
from collections.abc import Callable
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.adapters.alignments import open_alignments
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


def _damaged_bam(tmp: Path) -> Path:
    """The good BAM with 64 bytes of its body overwritten, its index kept: the header
    reads, and htslib stops partway through the reads."""
    data = bytearray(GOOD_BAM.read_bytes())
    middle = len(data) // 2
    data[middle : middle + 64] = b"\x55" * 64
    path = _write("damaged.bam", bytes(data))(tmp)
    (tmp / "damaged.bam.bai").write_bytes(Path(f"{GOOD_BAM}.bai").read_bytes())
    return path


def _truncated_vcf_gz(tmp: Path) -> Path:
    data = gzip.compress(DUPLICATE_SAMPLES_VCF.encode() * 50)
    return _write("truncated.vcf.gz", data[: len(data) // 2])(tmp)


def _headerless_bam(tmp: Path) -> Path:
    path = tmp / "noheader.bam"
    with pysam.BGZFile(str(path), "wb", index=None) as handle:
        handle.write(b"")
    return path


#: 200 bytes that are no format: what follows a file's magic in the garbage cases
JUNK = bytes(random.Random(5).randrange(256) for _ in range(200))
#: The header of a BGZF block (gzip with the BC extra field), as a BAM or BCF begins
BGZF_BLOCK_HEADER = bytes([31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0])


def _bgzipped(name: str, data: bytes) -> Callable[[Path], Path]:
    def make(tmp: Path) -> Path:
        path = tmp / name
        with pysam.BGZFile(str(path), "wb", index=None) as handle:
            handle.write(data)
        return path

    return make


def _directory(name: str) -> Callable[[Path], Path]:
    def make(tmp: Path) -> Path:
        path = tmp / name
        path.mkdir()
        return path

    return make


#: name -> (writer, a phrase the row's error must hold)
BROKEN: dict[str, tuple] = {
    "truncated-bam": (_truncated_bam, "truncated: it has no end-of-file marker"),
    "damaged-bam-body": (_damaged_bam, "the file is damaged or cut short after"),
    "headerless-bam": (_headerless_bam, "alignment"),
    "text-as-bam": (_write("text.bam", b"hello, not a BAM\n"), "alignment"),
    "empty-bam": (_write("empty.bam", b""), "alignment"),
    "text-as-cram": (_write("text.cram", b"not a CRAM\n"), "alignment"),
    "cram-magic-garbage": (_write("garbage.cram", b"CRAM\x03\x00" + JUNK), "not a BAM or CRAM"),
    "bam-bgzf-garbage": (_write("garbage.bam", BGZF_BLOCK_HEADER + JUNK), "not a BAM or CRAM"),
    "bam-magic-garbage": (_bgzipped("magic.bam", b"BAM\x01" + JUNK), "not a BAM or CRAM"),
    "bcf-magic-garbage": (_write("garbage.bcf", b"BCF\x02\x02" + JUNK), "not a VCF or BCF"),
    "bcf-bgzf-garbage": (_bgzipped("magic.bcf", b"BCF\x02\x02" + JUNK), "not a VCF or BCF"),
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
    assert "\n" not in error
    assert "Traceback" not in error
    assert "b'" not in error
    assert "[Errno" not in error
    assert "mode=" not in error
    assert "[E::" not in htslib
    assert "[W::" not in htslib


@pytest.mark.parametrize("make", [_damaged_bam, _truncated_bam], ids=["damaged", "truncated"])
@pytest.mark.parametrize("command", ["info", "damage"])
def test_info_and_damage_say_a_broken_bam_is_damaged_in_plain_words(
    command: str, make: Callable[[Path], Path], tmp_path: Path, capfd: pytest.CaptureFixture
) -> None:
    path = make(tmp_path)
    result = CliRunner().invoke(main, [command, str(path)])
    htslib = capfd.readouterr().err
    assert result.exit_code == 1, result.output
    assert f"{path}: the file is" in result.stderr
    assert "No such file" not in result.stderr
    assert "[Errno" not in result.stderr
    assert "[E::" not in htslib
    assert "[W::" not in htslib


def test_a_damaged_bam_names_how_many_reads_were_read(tmp_path: Path) -> None:
    path = _damaged_bam(tmp_path)
    readable = 0
    previous = pysam.set_verbosity(0)
    try:
        with pysam.AlignmentFile(str(path)) as bam:
            readable = sum(1 for _ in bam.fetch(until_eof=True))
    except OSError:
        pass
    finally:
        pysam.set_verbosity(previous)
    with pytest.raises(
        ValueError,
        match=f"damaged or cut short after {readable:,} reads, or its index does not match it",
    ):
        with open_alignments(str(path)) as bam:
            for _ in bam.fetch(until_eof=True):
                pass


def test_htslib_verbosity_is_restored_after_probing_an_alignment_file(tmp_path: Path) -> None:
    garbage = _write("garbage.cram", b"CRAM\x03\x00" + JUNK)(tmp_path)
    previous = pysam.set_verbosity(2)  # a level eveHap never sets
    try:
        for path in (garbage, GOOD_BAM):
            try:
                with open_alignments(str(path)):
                    pass
            except ValueError:
                pass
            assert pysam.get_verbosity() == 2
    finally:
        pysam.set_verbosity(previous)


@pytest.mark.skipif(os.geteuid() == 0, reason="root reads a file without permission")
def test_an_alignment_file_without_read_permission_raises_the_file_system_error(
    tmp_path: Path,
) -> None:
    bam = _write("locked.bam", GOOD_BAM.read_bytes())(tmp_path)
    bam.chmod(0)
    try:
        with pytest.raises(PermissionError):
            with open_alignments(str(bam)):
                pass
    finally:
        bam.chmod(0o600)
