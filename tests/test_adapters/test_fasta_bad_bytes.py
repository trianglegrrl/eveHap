"""A FASTA record holding a byte that is not text fails alone (review-p, TASKS.md B3).

A bad byte in record 3 made the whole file one failed row: the records before it were
never classified, because the file was read whole (for its ids, and for the fragment
note) before the first record was. Each record is now decoded on its own: records 1 and
2 get their calls, record 3 a failed row naming the line and the byte, and the run exits 1.
"""

from __future__ import annotations

import gzip
import json
import shlex
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import BUNDLED_REFERENCE, main
from evehap.exit_codes import EXIT_INPUT_FAILED
from tests.truth.haplotype import haplotype

GENOME = haplotype("rcrs", "J1c2").sequence().encode()


def _write(path: Path, records: list[tuple[bytes, bytes]]) -> Path:
    path.write_bytes(b"".join(b">" + name + b"\n" + seq + b"\n" for name, seq in records))
    return path


def _run(path: Path) -> Result:
    args = ["classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    return CliRunner().invoke(main, args)


@pytest.mark.parametrize(
    ("bad", "line"),
    [((b"s3", GENOME[:900] + b"\xff" + GENOME[900:]), 6), ((b"s3\xff", GENOME), 5)],
    ids=["in-the-sequence", "in-the-header"],
)
def test_a_bad_byte_fails_its_record_only(
    tmp_path: Path, bad: tuple[bytes, bytes], line: int
) -> None:
    path = _write(tmp_path / "bad.fasta", [(b"s1", GENOME), (b"s2", GENOME), bad])
    result = _run(path)
    rows = json.loads(result.stdout)
    assert result.exit_code == EXIT_INPUT_FAILED
    assert [row["status"] for row in rows] == ["ok", "ok", "error"]
    assert [row["haplogroup"] for row in rows[:2]] == ["J1c2", "J1c2"]
    assert "0xff" in rows[2]["error"] and f"line {line}:" in rows[2]["error"]


def test_records_after_a_bad_one_are_still_read(tmp_path: Path) -> None:
    bad = GENOME[:10] + b"\xc3" + GENOME[10:]
    path = _write(tmp_path / "bad.fasta", [(b"s1", bad), (b"s2", GENOME)])
    rows = json.loads(_run(path).stdout)
    assert [row["status"] for row in rows] == ["error", "ok"]
    assert "0xc3" in rows[0]["error"]


def test_a_bad_byte_in_a_reference_is_still_an_error(tmp_path: Path) -> None:
    path = _write(tmp_path / "ref.fasta", [(b"ref", GENOME[:50] + b"\xff")])
    adapter = FASTAAdapter(str(path))
    with pytest.raises(ValueError, match="0xff"):
        adapter._get_reference()
    assert BUNDLED_REFERENCE.exists()


@pytest.mark.parametrize("byte", [b"\x80", b"\xff"], ids=["lowest", "highest"])
def test_every_byte_from_0x80_to_0xff_alone_fails_its_record(tmp_path: Path, byte: bytes) -> None:
    """A lone byte of 0x80-0xFF is never UTF-8 text; both ends of that range are caught."""
    path = _write(tmp_path / "bad.fasta", [(b"s1", GENOME[:10] + byte + GENOME[10:])])
    rows = json.loads(_run(path).stdout)
    assert rows[0]["status"] == "error"
    assert f"byte 0x{byte.hex()} at column 11 is not UTF-8 text" in rows[0]["error"]


def test_an_id_holding_a_bad_byte_is_shown_once_escaped(tmp_path: Path) -> None:
    """The id is already shown as t\\xffwo; quoting it again doubled the backslash
    (review-r: "sample 't\\\\xffwo'")."""
    path = _write(tmp_path / "bad.fasta", [(b"t\xffwo", GENOME)])
    result = _run(path)
    rows = json.loads(result.stdout)
    assert rows[0]["sample_id"] == "t\\xffwo"
    assert "sample 't\\xffwo': line 1:" in rows[0]["error"]
    assert "\\\\" not in rows[0]["error"] + result.stderr


def test_a_gzip_compressed_fasta_says_so(tmp_path: Path) -> None:
    """It said "No samples found" (review-r): the compressed bytes hold no '>' header."""
    path = tmp_path / "gz.fasta"
    path.write_bytes(gzip.compress(b">s1\n" + GENOME + b"\n"))
    result = _run(path)
    rows = json.loads(result.stdout)
    assert result.exit_code == EXIT_INPUT_FAILED
    assert rows[0]["status"] == "error"
    assert "is gzip-compressed" in rows[0]["error"] and "gunzip" in rows[0]["error"]


@pytest.mark.parametrize("name", ["gz.fasta.gz", "gz.fa.gz", "gz.fna.gz", "GZ.FASTA.GZ"])
def test_a_compressed_fasta_named_so_says_how_to_decompress_it(tmp_path: Path, name: str) -> None:
    """A .fasta.gz or .fa.gz said "Cannot detect format" (review-t); the command now
    names the file as typed, in its own folder."""
    path = tmp_path / "in" / name
    path.parent.mkdir()
    path.write_bytes(gzip.compress(b">s1\n" + GENOME + b"\n"))
    error = json.loads(_run(path).stdout)[0]["error"]
    stem = name.split(".")[0]
    decompressed = tmp_path / "in" / f"{stem}-decompressed.fasta"
    assert error == (
        f"{path} is gzip-compressed: decompress it (gunzip -c {path} > {decompressed}) "
        "and classify the decompressed file"
    )


def test_the_decompress_command_quotes_the_path(tmp_path: Path) -> None:
    """A path with a space or shell character was pasted into the command as is."""
    path = tmp_path / "my run; $HOME" / "s 1.fasta.gz"
    path.parent.mkdir()
    path.write_bytes(gzip.compress(b">s1\n" + GENOME + b"\n"))
    error = json.loads(_run(path).stdout)[0]["error"]
    command = error.split("decompress it (", 1)[1].rsplit(") and classify", 1)[0]
    decompressed = path.parent / "s 1-decompressed.fasta"
    assert shlex.split(command) == ["gunzip", "-c", str(path), ">", str(decompressed)]
