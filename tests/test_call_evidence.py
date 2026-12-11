"""Every row says what kind of call it is and the evidence it rests on (TASKS.md G2).

A row gave a haplogroup and a score; whether the call was a best-scoring node or an
ancestor the back-off settled on, and how many of its defining states were seen, needed
the JSON's ``backed_off_from`` and the expected/found lists.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.output.result import (
    CALL_ANCESTOR,
    CALL_CALLED,
    CALL_NO_CALL,
    EVIDENCE_FIELDS,
    HaplogroupResult,
)
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta

FIXTURES = Path(__file__).parent / "fixtures"
BACKED_OFF_BAM = FIXTURES / "ERR1341839.chrM.bam"
NA_BAM = FIXTURES / "ERR1341819.chrM.bam"


def _json(path: Path, *args: str) -> dict:
    result = CliRunner().invoke(
        main, ["classify", str(path), "-q", "--output-format", "json", *args]
    )
    assert result.exit_code == 0, result.output
    rows: list[dict] = json.loads(result.stdout)
    (row,) = rows
    return row


def _tsv(path: Path) -> dict:
    result = CliRunner().invoke(main, ["classify", str(path), "-q"])
    header, line = result.stdout.splitlines()
    return dict(zip(header.split("\t"), line.split("\t"), strict=True))


def _consistent(row: dict) -> None:
    """Each count is a part of the one before it. The branch need not be part of the
    path: a branch whose change reverts to the root's state is not in the path, which is
    the call's net difference from the root."""
    for part in ("path", "branch"):
        sites, observed = row[f"{part}_sites"], row[f"{part}_observed"]
        supporting, conflicting = row[f"{part}_supporting"], row[f"{part}_conflicting"]
        assert supporting + conflicting == observed <= sites


def test_a_full_sequence_call_is_called_with_its_whole_path_seen(tmp_path: Path) -> None:
    fasta = write_fasta(tmp_path / "j.fasta", [("s", haplotype("rcrs", "J1c2f").sequence())])
    row = _json(fasta)
    assert row["haplogroup"] == "J1c2f"
    assert row["call_status"] == CALL_CALLED
    assert row["tied_nodes"] == 1
    _consistent(row)
    assert row["path_conflicting"] == 0
    assert row["path_observed"] == row["path_sites"] > 20
    assert row["branch_supporting"] >= 1


def test_a_backed_off_call_is_resolved_to_an_ancestor() -> None:
    row = _json(BACKED_OFF_BAM)
    assert "BACKED_OFF" in row["warnings"]
    assert row["call_status"] == CALL_ANCESTOR
    assert row["tied_nodes"] == len(row["best_haplogroups"])
    _consistent(row)
    assert row["path_observed"] < row["path_sites"]


def test_a_no_call_has_the_same_fields_empty() -> None:
    row = _json(NA_BAM)
    assert row["haplogroup"] == "NA"
    assert row["call_status"] == CALL_NO_CALL
    assert all(row[name] is None for name in EVIDENCE_FIELDS if name != "tied_nodes")
    tsv = _tsv(NA_BAM)
    assert tsv["call_status"] == CALL_NO_CALL
    assert all(tsv[name] == "" for name in EVIDENCE_FIELDS if name != "tied_nodes")


def test_tsv_has_the_same_values_as_json(tmp_path: Path) -> None:
    fasta = write_fasta(tmp_path / "h.fasta", [("s", haplotype("rcrs", "H1").sequence())])
    row, tsv = _json(fasta), _tsv(fasta)
    for name in ("call_status", *EVIDENCE_FIELDS):
        assert tsv[name] == str(row[name])


@pytest.mark.parametrize("fmt", ["tsv", "json"])
def test_a_failed_row_has_them_empty(fmt: str) -> None:
    failed = HaplogroupResult.failed("s", "unreadable")
    if fmt == "json":
        values = failed.to_dict()
        assert values["call_status"] is None
        assert all(values[name] is None for name in EVIDENCE_FIELDS)
    else:
        header = HaplogroupResult.tsv_header().split("\t")
        fields = dict(zip(header, failed.to_tsv_row().split("\t"), strict=True))
        assert all(fields[name] == "" for name in ("call_status", *EVIDENCE_FIELDS))
