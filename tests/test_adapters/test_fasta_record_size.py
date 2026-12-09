"""A FASTA record far longer than any mtDNA record is refused while it is read, without
holding it in memory (TASKS.md B5).

Every record was read whole into one string before its length was judged, so a nuclear
chromosome or a whole-genome FASTA given by mistake took gigabytes before it was refused.
Past MAX_RECORD_BASES its bases are no longer kept; the record fails with the reason and
the other records of the file are read.
"""

from __future__ import annotations

import tracemalloc
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters import fasta_reading
from evehap.adapters.fasta_reading import _records
from evehap.cli import main
from evehap.core.roots import rcrs_sequence

LINE = 60


def _write(path: Path, records: list[tuple[str, str]]) -> str:
    with open(path, "w") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), LINE):
                handle.write(sequence[start : start + LINE] + "\n")
    return str(path)


def test_the_bound_is_far_above_a_padded_genome() -> None:
    """A genome with 500 kb of N on each side is still read (test_fasta_long_records)."""
    assert fasta_reading.MAX_RECORD_BASES >= 10 * 1_000_000


def test_a_record_over_the_bound_is_refused_without_its_bases(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(fasta_reading, "MAX_RECORD_BASES", 1_000)
    path = _write(tmp_path / "s.fasta", [("big", "ACGT" * 1_000), ("small", "ACGT" * 10)])
    big, small = list(_records(path))
    assert big.sequence == ""
    assert big.error is not None
    assert "1,000" in big.error
    assert "bases" in big.error
    assert small.sequence == "ACGT" * 10
    assert small.error is None


def test_classify_reports_the_long_record_and_reads_the_others(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(fasta_reading, "MAX_RECORD_BASES", 20_000)
    path = _write(tmp_path / "s.fasta", [("chr1", "ACGT" * 10_000), ("rcrs", rcrs_sequence())])
    result = CliRunner().invoke(main, ["classify", path, "-q"])
    assert result.exit_code == 1
    rows = [line.split("\t") for line in result.stdout.splitlines()[1:]]
    assert [row[1] for row in rows] == ["chr1", "rcrs"]
    assert "20,000" in result.stderr
    assert "H2a2a1" in result.stdout


# Review of B5: a record on one unwrapped line was still read whole (``for raw in
# handle``) before the bound was checked, so a 20 Mb line took 20 Mb and more.

ONE_LINE_BASES = 20_000_000
#: Peak memory allowed while reading the 20 Mb line: the bases kept up to the bound
#: (10 Mb) and a read buffer, well under the line itself
PEAK_BYTES = 16_000_000


def test_a_single_20_mb_line_is_refused_without_reading_it_whole(tmp_path: Path) -> None:
    path = tmp_path / "chr1.fasta"
    with open(path, "w") as handle:
        handle.write(">chr1\n")
        chunk = "ACGT" * 250_000
        for _ in range(ONE_LINE_BASES // len(chunk)):
            handle.write(chunk)
        handle.write("\n>rcrs\n" + rcrs_sequence() + "\n")
    tracemalloc.start()
    try:
        big, small = list(_records(str(path)))
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    assert big.sequence == ""
    assert big.error is not None
    assert "10,000,000" in big.error
    assert small.id == "rcrs"
    assert small.sequence == rcrs_sequence()
    assert small.error is None
    assert peak < PEAK_BYTES, f"peak {peak:,} bytes"


def test_a_header_longer_than_a_read_chunk_is_one_header(tmp_path: Path) -> None:
    path = tmp_path / "s.fasta"
    path.write_text(">s " + "x" * 200_000 + "\nACGT\n>t\nGGCC\n")
    records = list(_records(str(path)))
    assert [(r.id, r.sequence) for r in records] == [("s", "ACGT"), ("t", "GGCC")]


def test_a_wrapped_record_is_read_as_before(tmp_path: Path) -> None:
    path = _write(tmp_path / "s.fasta", [("a", "ACGT" * 100), ("b", "TTGG" * 50)])
    assert [(r.id, r.sequence) for r in _records(path)] == [
        ("a", "ACGT" * 100),
        ("b", "TTGG" * 50),
    ]
