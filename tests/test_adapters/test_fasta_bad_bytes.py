"""A FASTA record holding a byte that is not text fails alone (TASKS.md B3).

A bad byte in record 3 made the whole file one failed row: the records before it were
never classified, because the file was read whole (for its ids, and for the fragment
note) before the first record was. Each record is now decoded on its own: records 1 and
2 get their calls, record 3 a failed row naming the line and the byte, and the run exits 1.
"""

from __future__ import annotations

import gzip
import json
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import main
from evehap.core.profile import AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError
from evehap.exit_codes import EXIT_INPUT_FAILED
from evehap.resources import RCRS_FASTA, RSRS_FASTA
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
    assert "0xff" in rows[2]["error"]
    assert f"line {line}:" in rows[2]["error"]


def test_records_after_a_bad_one_are_still_read(tmp_path: Path) -> None:
    bad = GENOME[:10] + b"\xc3" + GENOME[10:]
    path = _write(tmp_path / "bad.fasta", [(b"s1", bad), (b"s2", GENOME)])
    rows = json.loads(_run(path).stdout)
    assert [row["status"] for row in rows] == ["error", "ok"]
    assert "0xc3" in rows[0]["error"]


def test_a_reference_that_is_not_the_rcrs_is_refused(tmp_path: Path) -> None:
    """Samples are aligned to the bundled rCRS (TASKS.md I1), so a ``reference_path``
    holding another sequence is refused rather than silently not used."""
    path = _write(tmp_path / "ref.fasta", [(b"ref", GENOME[:50] + b"\xff")])
    sample = _write(tmp_path / "s.fasta", [(b"s1", GENOME)])
    with pytest.raises(InputError, match="ref.fasta"):
        FASTAAdapter(str(path)).extract_profile(str(sample))


def test_a_reference_holding_the_rcrs_is_read_as_the_bundled_one(tmp_path: Path) -> None:
    path = _write(tmp_path / "ref.fasta", [(b"chrM", rcrs_sequence().encode())])
    sample = _write(tmp_path / "s.fasta", [(b"s1", GENOME)])
    profile = FASTAAdapter(str(path)).extract_profile(str(sample))
    bundled = FASTAAdapter(str(RCRS_FASTA)).extract_profile(str(sample))
    assert profile.observations == bundled.observations


def _rcrs_reference(directory: Path, compress: bool = False) -> Path:
    directory.mkdir()
    body = b">chrM\n" + rcrs_sequence().encode() + b"\n"
    if compress:
        path = directory / "ref.fasta.gz"
        path.write_bytes(gzip.compress(body))
    else:
        path = directory / "ref.fasta"
        path.write_bytes(body)
    return path


def _profile_with(reference: Path, tmp_path: Path) -> AlleleProfile:
    sample = _write(tmp_path / "s.fasta", [(b"s1", GENOME)])
    return FASTAAdapter(str(reference)).extract_profile(str(sample))


def test_a_reference_in_a_read_only_directory_is_read(tmp_path: Path) -> None:
    """c8eab22 read it; an index cannot be written beside it, and none is needed."""
    reference = _rcrs_reference(tmp_path / "ro")
    reference.parent.chmod(0o555)
    try:
        profile = _profile_with(reference, tmp_path)
    finally:
        reference.parent.chmod(0o755)
    assert profile.sample_id == "s1"


def test_a_plain_gzip_reference_is_read(tmp_path: Path) -> None:
    reference = _rcrs_reference(tmp_path / "gz", compress=True)
    assert _profile_with(reference, tmp_path).sample_id == "s1"


def test_checking_a_reference_leaves_no_index_beside_it(tmp_path: Path) -> None:
    reference = _rcrs_reference(tmp_path / "ref")
    _profile_with(reference, tmp_path)
    assert sorted(p.name for p in reference.parent.iterdir()) == ["ref.fasta"]


def test_the_rsrs_is_refused_as_a_reference(tmp_path: Path) -> None:
    rsrs = tmp_path / "RSRS.fasta"
    shutil.copy(RSRS_FASTA, rsrs)
    with pytest.raises(InputError, match="RSRS.fasta"):
        _profile_with(rsrs, tmp_path)


def test_an_unreadable_reference_is_an_input_error_with_a_fix(tmp_path: Path) -> None:
    reference = _rcrs_reference(tmp_path / "locked")
    reference.chmod(0)
    try:
        with pytest.raises(InputError, match="ref.fasta: .*; give a FASTA"):
            _profile_with(reference, tmp_path)
    finally:
        reference.chmod(0o644)


@pytest.mark.parametrize("byte", [b"\x80", b"\xff"], ids=["lowest", "highest"])
def test_every_byte_from_0x80_to_0xff_alone_fails_its_record(tmp_path: Path, byte: bytes) -> None:
    """A lone byte of 0x80-0xFF is never UTF-8 text; both ends of that range are caught."""
    path = _write(tmp_path / "bad.fasta", [(b"s1", GENOME[:10] + byte + GENOME[10:])])
    rows = json.loads(_run(path).stdout)
    assert rows[0]["status"] == "error"
    assert f"byte 0x{byte.hex()} at column 11 is not UTF-8 text" in rows[0]["error"]


def test_an_id_holding_a_bad_byte_is_shown_once_escaped(tmp_path: Path) -> None:
    """The id is already shown as t\\xffwo; quoting it again doubled the backslash
    ("sample 't\\\\xffwo'")."""
    path = _write(tmp_path / "bad.fasta", [(b"t\xffwo", GENOME)])
    result = _run(path)
    rows = json.loads(result.stdout)
    assert rows[0]["sample_id"] == "t\\xffwo"
    assert "sample 't\\xffwo': line 1:" in rows[0]["error"]
    assert "\\\\" not in rows[0]["error"] + result.stderr
