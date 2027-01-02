"""A VCF compressed with plain gzip is refused in plain words (TASKS.md B26).

htslib reads a compressed VCF only from BGZF blocks, which ``bgzip`` writes and ``gzip``
does not. A ``.vcf.gz`` made with ``gzip`` got one failed row saying "unexpected error
NotImplementedError: seek not implemented in files compressed by method 1 (a bug in
eveHap; ...)": pysam's words for it, and no bug of eveHap's. It now gets the same failed
row and exit code 1 with what is wrong and the command that puts it right, whichever VCF
reader is used, on any number of workers, with an index beside it or none.

The calls expected of the bgzipped copy are those of the text file it is made from.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner, Result

from evehap.adapters import vcf_records
from evehap.adapters.vcf_switch import ENGINE_ENV, ENGINES
from evehap.adapters.vcf_text import is_plain_gzip
from evehap.cli import main
from evehap.errors import InputError

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chrM,length=16569>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
)
#: The rCRS's own private variants and 73G, 7028T: position, REF, ALT
VARIANTS = (
    (73, "A", "G"),
    (263, "A", "G"),
    (750, "A", "G"),
    (1438, "A", "G"),
    (4769, "A", "G"),
    (7028, "C", "T"),
    (8860, "A", "G"),
    (15326, "A", "G"),
)
WHAT = "compressed with gzip, not bgzip"
PYSAMS_WORDS = "seek not implemented"
BUG_HINT = "a bug in eveHap"


def _text(samples: int) -> str:
    """A VCF of ``samples`` samples: the first carries every variant, the others all
    but 7028T."""
    names = "".join(f"\tS{number}" for number in range(1, samples + 1))
    lines = [HEADER + names]
    for position, ref, alt in VARIANTS:
        others = "\t0" if position == 7028 else "\t1"
        lines.append(
            f"chrM\t{position}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t1{others * (samples - 1)}"
        )
    return "\n".join(lines) + "\n"


def _plain_gzip(tmp_path: Path, samples: int, indexed: bool) -> Path:
    """The VCF compressed with gzip; if ``indexed``, beside the tabix index of its
    bgzipped copy, as a file compressed again after it was indexed has."""
    path = tmp_path / "calls.vcf.gz"
    if indexed:
        _bgzipped(tmp_path, samples, path.name)
        pysam.tabix_index(str(path), preset="vcf", force=True)
    path.write_bytes(gzip.compress(_text(samples).encode()))
    return path


def _bgzipped(tmp_path: Path, samples: int, name: str = "blocks.vcf.gz") -> Path:
    text = tmp_path / "calls.vcf"
    text.write_text(_text(samples))
    pysam.tabix_compress(str(text), str(tmp_path / name), force=True)
    return tmp_path / name


def _classify(path: Path, workers: int = 1) -> Result:
    args = ["classify", str(path), "--tree-type", "rcrs", "--output-format", "json"]
    return CliRunner().invoke(main, [*args, "--workers", str(workers)])


@pytest.fixture(params=ENGINES)
def reader(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> str:
    """Each test that asks for it runs with each of the two VCF readers."""
    monkeypatch.setenv(ENGINE_ENV, request.param)
    return str(request.param)


CASES = pytest.mark.parametrize(
    ("samples", "indexed", "workers"),
    [(1, False, 1), (2, False, 1), (1, True, 1), (2, True, 1), (1, False, 4), (2, False, 4)],
    ids=["one", "two", "one-indexed", "two-indexed", "one-4-workers", "two-4-workers"],
)


@CASES
def test_a_plain_gzip_vcf_exits_1(
    tmp_path: Path, reader: str, samples: int, indexed: bool, workers: int
) -> None:
    assert _classify(_plain_gzip(tmp_path, samples, indexed), workers).exit_code == 1


@CASES
def test_a_plain_gzip_vcf_is_one_failed_row_that_says_what_it_is(
    tmp_path: Path, reader: str, samples: int, indexed: bool, workers: int
) -> None:
    path = _plain_gzip(tmp_path, samples, indexed)
    rows = json.loads(_classify(path, workers).stdout)
    assert [(row["input"], row["status"], row["haplogroup"]) for row in rows] == [
        (str(path), "error", None)
    ]
    assert WHAT in rows[0]["error"]


@CASES
def test_a_plain_gzip_vcf_is_not_called_a_bug(
    tmp_path: Path, reader: str, samples: int, indexed: bool, workers: int
) -> None:
    result = _classify(_plain_gzip(tmp_path, samples, indexed), workers)
    assert BUG_HINT not in result.output
    assert PYSAMS_WORDS not in result.output


def test_the_refusal_gives_the_command_that_puts_it_right(tmp_path: Path, reader: str) -> None:
    path = _plain_gzip(tmp_path, 2, indexed=False)
    (row,) = json.loads(_classify(path).stdout)
    assert f"gzip -dc {path} | bgzip >" in row["error"]


def test_info_refuses_it_in_the_same_words(tmp_path: Path, reader: str) -> None:
    result = CliRunner().invoke(main, ["info", str(_plain_gzip(tmp_path, 2, indexed=False))])
    assert result.exit_code == 1
    assert WHAT in result.output
    assert BUG_HINT not in result.output


def test_the_bgzipped_copy_is_read_as_the_text_file_is(tmp_path: Path, reader: str) -> None:
    blocks = json.loads(_classify(_bgzipped(tmp_path, 2)).stdout)
    text = json.loads(_classify(tmp_path / "calls.vcf").stdout)
    assert [(row["sample_id"], row["haplogroup"]) for row in blocks] == [
        (row["sample_id"], row["haplogroup"]) for row in text
    ]
    assert [row["status"] for row in blocks] == ["ok", "ok"]


def test_a_plain_gzip_file_that_is_no_vcf_is_still_said_to_be_no_vcf(
    tmp_path: Path, reader: str
) -> None:
    """The header's own fault comes first: it would still be there once recompressed."""
    path = tmp_path / "junk.vcf.gz"
    path.write_bytes(gzip.compress(b"garbage\n"))
    (row,) = json.loads(_classify(path).stdout)
    assert "not a VCF or BCF file" in row["error"]


def test_a_pysam_that_opens_one_still_refuses_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """pysam 0.24 refuses it when opening; another that reads one gives the same row."""
    path = _plain_gzip(tmp_path, 2, indexed=False)
    text = tmp_path / "calls.vcf"
    text.write_text(_text(2))
    opens = pysam.VariantFile
    monkeypatch.setattr(vcf_records.pysam, "VariantFile", lambda name: opens(str(text)))
    with pytest.raises(InputError, match=WHAT):
        with vcf_records._open_vcf(str(path)):
            pass


def _member(extra: bytes) -> bytes:
    """The start of a gzip member whose extra field is ``extra`` (RFC 1952)."""
    return b"\x1f\x8b\x08\x04" + bytes(6) + len(extra).to_bytes(2, "little") + extra


BGZF = b"BC\x02\x00\x1b\x00"
OTHER = b"XY\x03\x00abc"


def test_a_file_gzip_wrote_is_plain_gzip(tmp_path: Path) -> None:
    assert is_plain_gzip(str(_plain_gzip(tmp_path, 1, indexed=False)))


def test_a_file_bgzip_wrote_is_not_plain_gzip(tmp_path: Path) -> None:
    assert not is_plain_gzip(str(_bgzipped(tmp_path, 1)))


def test_a_text_file_is_not_plain_gzip(tmp_path: Path) -> None:
    _bgzipped(tmp_path, 1)
    assert not is_plain_gzip(str(tmp_path / "calls.vcf"))


def test_a_file_that_is_not_there_is_not_plain_gzip(tmp_path: Path) -> None:
    assert not is_plain_gzip(str(tmp_path / "none.vcf.gz"))


def test_a_gzip_member_with_another_extra_field_is_plain_gzip(tmp_path: Path) -> None:
    path = tmp_path / "other.gz"
    path.write_bytes(_member(OTHER))
    assert is_plain_gzip(str(path))


def test_a_bgzf_block_with_another_subfield_first_is_not_plain_gzip(tmp_path: Path) -> None:
    path = tmp_path / "both.gz"
    path.write_bytes(_member(OTHER + BGZF))
    assert not is_plain_gzip(str(path))
