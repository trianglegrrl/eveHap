"""A FASTA file with more than MAX_FILE_RECORDS records is refused (TASKS.md B20).

The B5 bound limits the bases of one record, not the number of records: a 76 KB
``.fa.gz`` of 10.5 million one-base records ran for minutes (the file is read three
times: the fragment note, the ids, the records). Past MAX_FILE_RECORDS the file fails
with a message naming it and the cap.
"""

from __future__ import annotations

import gzip
import json
import time
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters import fasta_reading
from evehap.adapters.fasta_reading import MAX_FILE_RECORDS, _records
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError
from evehap.exit_codes import EXIT_INPUT_FAILED

#: Records in the reviewer's 76 KB .fa.gz
MANY = 10_500_000
#: Seconds the whole file may take to be refused (about 2 s on the Mac: the first
#: MAX_FILE_RECORDS records are read once)
REFUSAL_SECONDS = 20


def _write(path: Path, count: int, sequence: str = "A") -> Path:
    path.write_text("".join(f">r{i}\n{sequence}\n" for i in range(count)))
    return path


def test_the_cap_is_far_above_any_mtdna_collection() -> None:
    """GenBank holds about 100,000 complete human mtDNA genomes."""
    assert MAX_FILE_RECORDS >= 10 * 100_000


def test_a_file_over_the_cap_names_itself_and_the_cap(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(fasta_reading, "MAX_FILE_RECORDS", 3)
    path = _write(tmp_path / "many.fasta", 4)
    with pytest.raises(InputError) as raised:
        list(_records(str(path)))
    assert str(raised.value) == (
        f"{path}: more than 3 records; eveHap reads at most 3 from one FASTA file. "
        "Split it into files of fewer records"
    )


def test_a_file_at_the_cap_is_read(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(fasta_reading, "MAX_FILE_RECORDS", 3)
    path = _write(tmp_path / "three.fasta", 3)
    assert [record.id for record in _records(str(path))] == ["r0", "r1", "r2"]


def test_a_small_gzipped_file_of_millions_of_records_fails_fast(tmp_path: Path) -> None:
    path = tmp_path / "tiny.fa.gz"
    path.write_bytes(gzip.compress(b">r\nA\n" * MANY, compresslevel=9))
    assert path.stat().st_size < 100_000
    start = time.perf_counter()
    result = CliRunner().invoke(
        main, ["classify", str(path), "-q", "--output-format", "json"], catch_exceptions=False
    )
    assert time.perf_counter() - start < REFUSAL_SECONDS
    assert result.exit_code == EXIT_INPUT_FAILED
    rows = json.loads(result.stdout)
    assert len(rows) == 1
    assert rows[0]["status"] == "error"
    assert str(path) in rows[0]["error"]
    assert f"more than {MAX_FILE_RECORDS:,} records" in rows[0]["error"]


def test_a_genome_file_under_the_cap_is_classified(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(fasta_reading, "MAX_FILE_RECORDS", 2)
    path = _write(tmp_path / "two.fasta", 2, rcrs_sequence())
    result = CliRunner().invoke(main, ["classify", str(path), "-q", "--output-format", "json"])
    assert result.exit_code == 0, result.output
    assert [row["haplogroup"] for row in json.loads(result.stdout)] == ["H2a2a1"] * 2
