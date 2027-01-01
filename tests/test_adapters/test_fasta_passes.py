"""A FASTA file is gone through twice, not three times (TASKS.md R19): once for its
records' ids and lengths, without building a sequence, and once to read them.

``scan`` must say of every file what ``_records`` says: the same ids, the same lengths, the
same refusal with the same words.
"""

from __future__ import annotations

import gzip
from collections.abc import Callable
from pathlib import Path
from typing import TextIO

import pytest
from click.testing import CliRunner

from evehap.adapters import fasta_reading
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_reading import _records, scan
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError
from evehap.resources import RCRS_FASTA

REF = rcrs_sequence()


def _wrapped(sequence: str, width: int = 70) -> str:
    return "\n".join(sequence[i : i + width] for i in range(0, len(sequence), width))


#: Files by what is odd about them, as bytes
FILES: dict[str, bytes] = {
    "two records": f">a one\n{_wrapped(REF)}\n>b\n{_wrapped(REF[:900])}\n".encode(),
    "one unwrapped line": f">a\n{REF}\n".encode(),
    "no newline at the end": f">a\n{REF[:100]}".encode(),
    "windows line ends": f">a\r\n{REF[:140]}\r\n{REF[140:200]}\r\n".encode(),
    "blanks inside and around lines": b">a\n  AC GT\tAC \n\n GT\n>b\n\n",
    "a form feed and a no-break space in a line": ">a\nAC\x0cGT\u00a0AC\n".encode(),
    "lines before the first header": b"ACGT\nnot a record\n>a\nACGT\n",
    "a header and nothing else": b">a\n",
    "a header without a name": b">\nACGT\n> \nAC\n",
    "an indented header": b"  >a b\nACGT\n",
    "a greater-than sign inside a line": b">a\nAC>GT\nAC\n",
    "a byte order mark": b"\xef\xbb\xbf>a\nACGT\n",
    "a byte that is not text in a sequence": b">a\nAC\xffGT\n>b\nACGT\n",
    "a byte that is not text in an id": b">a\xff\nACGT\n",
    "a letter outside ASCII": ">a\nAC\u00dfGT\u00e9\n".encode(),
    "an id on two headers": b">a\nACGT\n>a\nAC\n>b\nA\n",
    "empty": b"",
    "no header at all": b"ACGT\nACGT\n",
}


def _both(path: Path) -> tuple[list[tuple[str, int]], list[tuple[str, int]]]:
    return list(scan(str(path))), [(r.id, len(r.sequence)) for r in _records(str(path))]


@pytest.mark.parametrize("name", sorted(FILES))
def test_the_scan_gives_each_record_s_id_and_length(tmp_path: Path, name: str) -> None:
    path = tmp_path / "in.fasta"
    path.write_bytes(FILES[name])
    scanned, read = _both(path)
    assert scanned == read


@pytest.mark.parametrize("name", sorted(FILES))
def test_the_scan_of_a_gzipped_file_is_the_same(tmp_path: Path, name: str) -> None:
    path = tmp_path / "in.fasta.gz"
    path.write_bytes(gzip.compress(FILES[name]))
    scanned, read = _both(path)
    assert scanned == read


def test_the_scan_of_two_records_by_hand(tmp_path: Path) -> None:
    path = tmp_path / "in.fasta"
    path.write_bytes(FILES["two records"])
    assert list(scan(str(path))) == [("a", 16569), ("b", 900)]


def test_a_header_longer_than_a_chunk_is_one_record(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(fasta_reading, "READ_CHUNK", 16)
    path = tmp_path / "in.fasta"
    path.write_text(">a " + "x" * 50 + " >b\nACGTACGTACGTACGTACGTACGT\n>c\nAC\n")
    scanned, read = _both(path)
    assert (scanned, scanned) == (read, [("a", 24), ("c", 2)])


def test_a_record_too_long_to_hold_has_the_length_its_reading_has(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Its bases are dropped when it is read, so its sequence is empty."""
    monkeypatch.setattr(fasta_reading, "MAX_RECORD_BASES", 10)
    path = tmp_path / "in.fasta"
    path.write_text(">a\nACGTACGT\nACGTACGT\nAC\n>b\nACGTACGTAC\n>c\nACGTACGTACG\n")
    scanned, read = _both(path)
    assert (scanned, scanned) == (read, [("a", 0), ("b", 10), ("c", 0)])


def _refusal(read: Callable[[], object]) -> str:
    with pytest.raises(InputError) as refused:
        read()
    return str(refused.value)


def test_a_file_of_too_many_records_is_refused_in_the_same_words(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(fasta_reading, "MAX_FILE_RECORDS", 3)
    path = tmp_path / "in.fasta"
    path.write_text(">a\nA\n>b\nA\n>c\nA\n>d\nA\n")
    scanned = _refusal(lambda: list(scan(str(path))))
    assert scanned == _refusal(lambda: list(_records(str(path))))


def test_a_file_of_as_many_records_as_allowed_is_scanned(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(fasta_reading, "MAX_FILE_RECORDS", 3)
    path = tmp_path / "in.fasta"
    path.write_text(">a\nA\n>b\nA\n>c\nA\n")
    assert len(list(scan(str(path)))) == 3


def _damaged() -> dict[str, bytes]:
    whole = gzip.compress(FILES["two records"])
    spoiled = bytearray(whole)
    spoiled[len(spoiled) // 2] ^= 0xFF
    return {
        "cut short": whole[: len(whole) // 2],
        "bytes after the data": whole + b"junk after the member",
        "a spoiled byte": bytes(spoiled),
        "a bad checksum": whole[:-8] + b"\x00\x00\x00\x00" + whole[-4:],
    }


@pytest.mark.parametrize("name", sorted(_damaged()))
def test_damaged_gzip_data_is_refused_in_the_same_words(tmp_path: Path, name: str) -> None:
    path = tmp_path / "in.fasta.gz"
    path.write_bytes(_damaged()[name])
    scanned = _refusal(lambda: list(scan(str(path))))
    assert scanned == _refusal(lambda: list(_records(str(path))))


# --- how often the file is gone through ---------------------------------------------------------


def _opened(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """Records each time a FASTA is opened to be gone through."""
    opened: list[str] = []
    real = fasta_reading._open_text

    def counting(file_path: str) -> TextIO:
        opened.append(file_path)
        return real(file_path)

    monkeypatch.setattr(fasta_reading, "_open_text", counting)
    return opened


def _three_records(tmp_path: Path) -> Path:
    path = tmp_path / "in.fasta"
    path.write_text(f">a\n{_wrapped(REF)}\n>b\n{_wrapped(REF)}\n>c\n{_wrapped(REF[:500])}\n")
    return path


def test_the_command_goes_through_a_fasta_twice(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path = _three_records(tmp_path)
    opened = _opened(monkeypatch)
    out = tmp_path / "calls.tsv"
    result = CliRunner().invoke(main, ["classify", str(path), "-q", "-o", str(out)])
    assert (result.exit_code, opened.count(str(path))) == (0, 2)


def test_the_notes_and_the_profiles_share_one_scan(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path = _three_records(tmp_path)
    adapter = FASTAAdapter(str(RCRS_FASTA))
    opened = _opened(monkeypatch)
    adapter.file_notes(str(path))
    ids = [profile.sample_id for profile in adapter.extract_profiles(str(path))]
    assert (ids, len(opened)) == (["a", "b", "c"], 2)


def test_profiles_without_the_notes_scan_for_themselves(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path = _three_records(tmp_path)
    opened = _opened(monkeypatch)
    profiles = list(FASTAAdapter(str(RCRS_FASTA)).extract_profiles(str(path)))
    assert (len(profiles), len(opened)) == (3, 2)


def test_a_file_written_again_is_scanned_again(tmp_path: Path) -> None:
    """The scan is kept for the file as it was: its size or its time changed, it is not."""
    path = _three_records(tmp_path)
    adapter = FASTAAdapter(str(RCRS_FASTA))
    adapter.file_notes(str(path))
    path.write_text(f">x\n{_wrapped(REF)}\n")
    assert [p.sample_id for p in adapter.extract_profiles(str(path))] == ["x"]


def test_another_file_is_scanned_for_itself(tmp_path: Path) -> None:
    path = _three_records(tmp_path)
    other = tmp_path / "other.fasta"
    other.write_text(f">x\n{_wrapped(REF)}\n")
    adapter = FASTAAdapter(str(RCRS_FASTA))
    adapter.file_notes(str(path))
    assert [p.sample_id for p in adapter.extract_profiles(str(other))] == ["x"]


def test_fragments_are_still_warned_of(tmp_path: Path) -> None:
    path = tmp_path / "in.fasta"
    path.write_text(f">a\n{REF[:500]}\n>b\n{REF[600:1200]}\n")
    notes = FASTAAdapter(str(RCRS_FASTA)).file_notes(str(path))
    assert "all 2 records are shorter than" in notes[0]


def test_the_scan_holds_no_sequence(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """B3 and B5: memory is bounded by one record, and the scan needs none. Joining the
    pieces of a record is what building its sequence is."""
    path = _three_records(tmp_path)

    def refuse(*args: object) -> None:
        raise AssertionError("the scan built a record")

    monkeypatch.setattr(fasta_reading, "FastaRecord", refuse)
    assert len(list(scan(str(path)))) == 3
