"""A failure in the minor-allele summary never costs the row its call (TASKS.md H3)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

import evehap.core.classifier as classifier
from evehap.cli import main
from evehap.core.minor_haplotype import MinorSummaryWarning

FIXTURE = Path(__file__).parent / "fixtures" / "ERR1341839.chrM.bam"
#: The summary as eveHap has it, before a test replaces it
_ORIGINAL = classifier.summarize


def _row() -> dict:
    args = ["classify", str(FIXTURE), "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    row: dict = json.loads(result.stdout)[0]
    return row


def _raise(*_: object) -> None:
    raise RuntimeError("summary broke")


@pytest.fixture
def failing(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(classifier, "summarize", _raise)


def test_the_row_keeps_its_call_when_the_summary_fails(failing: None) -> None:
    expected = {key: value for key, value in _plain_row().items() if not _minor(key)}
    with pytest.warns(MinorSummaryWarning):
        row = _row()
    assert {key: value for key, value in row.items() if not _minor(key)} == expected


def test_a_failed_summary_says_so(failing: None) -> None:
    with pytest.warns(MinorSummaryWarning):
        assert _row()["minor_verdict"] == "error"


def test_a_failed_summary_gives_no_minor_haplogroup(failing: None) -> None:
    with pytest.warns(MinorSummaryWarning):
        assert _row()["minor_haplogroup"] is None


def _plain_row() -> dict:
    """The fixture's row with the working summary put back for the run."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(classifier, "summarize", _ORIGINAL)
        return _row()


def _minor(key: str) -> bool:
    return key.startswith("minor_") or key in ("mixed_site_list", "damage_removed_mixed_sites")
