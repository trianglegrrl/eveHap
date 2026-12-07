"""A FASTA record far longer than any mtDNA record is refused while it is read, without
holding it in memory (TASKS.md B5).

Every record was read whole into one string before its length was judged, so a nuclear
chromosome or a whole-genome FASTA given by mistake took gigabytes before it was refused.
Past MAX_RECORD_BASES its bases are no longer kept; the record fails with the reason and
the other records of the file are read.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters import fasta
from evehap.adapters.fasta import _records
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
    assert fasta.MAX_RECORD_BASES >= 10 * 1_000_000


def test_a_record_over_the_bound_is_refused_without_its_bases(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(fasta, "MAX_RECORD_BASES", 1_000)
    path = _write(tmp_path / "s.fasta", [("big", "ACGT" * 1_000), ("small", "ACGT" * 10)])
    big, small = list(_records(path))
    assert big.sequence == ""
    assert big.error is not None and "1,000" in big.error and "bases" in big.error
    assert (small.sequence, small.error) == ("ACGT" * 10, None)


def test_classify_reports_the_long_record_and_reads_the_others(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(fasta, "MAX_RECORD_BASES", 20_000)
    path = _write(tmp_path / "s.fasta", [("chr1", "ACGT" * 10_000), ("rcrs", rcrs_sequence())])
    result = CliRunner().invoke(main, ["classify", path, "-q"])
    assert result.exit_code == 1
    rows = [line.split("\t") for line in result.stdout.splitlines()[1:]]
    assert [row[1] for row in rows] == ["chr1", "rcrs"]
    assert "20,000" in result.stderr and "H2a2a1" in result.stdout
