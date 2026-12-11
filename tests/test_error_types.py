"""Errors eveHap raises on purpose are typed; the commands catch those, not every
exception (TASKS.md B6, B10).

``classify`` caught every exception while loading the tree and exited 3, and ``info``
caught every exception reading a file and exited 1, so a bug looked like a bad tree or a
bad file. They now catch the errors a bad file raises; anything else is an unexpected
error (one line, or its traceback under ``--debug``).
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.contigs import no_mtdna_contig
from evehap.cli import main
from evehap.errors import EveHapError, InputError
from evehap.inputs import SAM_REFUSAL, get_adapter

RCRS_FASTA = str(Path(__file__).parent.parent / "evehap" / "data" / "reference" / "rCRS.fasta")


def _bug(*args: object, **kwargs: object) -> None:
    raise TypeError("a bug")


def test_input_errors_are_value_errors_eveHap_raised() -> None:
    error = no_mtdna_contig("s.bam", ["chr1"])
    assert isinstance(error, InputError)
    assert isinstance(error, EveHapError)
    assert isinstance(error, ValueError)
    with pytest.raises(InputError, match="samtools") as refused:
        get_adapter("sam")
    assert str(refused.value) == SAM_REFUSAL


def test_a_bug_while_the_tree_loads_is_not_a_bad_tree(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("evehap.cli.Phylotree.load", _bug)
    result = CliRunner().invoke(main, ["classify", RCRS_FASTA, "-q"])
    assert result.exit_code == 1
    assert "unexpected error TypeError: a bug" in result.stderr
    assert "Error loading phylotree" not in result.stderr


def test_a_bug_in_info_is_not_a_bad_file(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("evehap.cli._first_profile", _bug)
    result = CliRunner().invoke(main, ["info", RCRS_FASTA])
    assert result.exit_code == 1
    assert "unexpected error TypeError: a bug" in result.stderr
    assert "Error reading file" not in result.stderr


def test_a_bad_file_in_info_is_still_said_plainly(tmp_path: Path) -> None:
    bad = tmp_path / "bad.hsd"
    bad.write_text("no tab here\n")
    result = CliRunner().invoke(main, ["info", str(bad)])
    assert result.exit_code == 1
    assert "Error reading file" in result.stderr
    assert "unexpected" not in result.stderr


# A plain ValueError was taken for a bad input wherever it came from, so a bug raising one
# (int() of a bad string, a failed check) was reported as a problem with the user's file.
# Only InputError, which the readers raise on purpose, is a bad input now.


def _raise(error: Exception) -> Callable[..., None]:
    def raising(*args: object, **kwargs: object) -> None:
        raise error

    return raising


@pytest.mark.parametrize(
    "where", ["evehap.core.classifier.Classifier.classify", "evehap.inputs.get_adapter"]
)
def test_a_plain_value_error_is_an_unexpected_error(
    monkeypatch: pytest.MonkeyPatch, where: str
) -> None:
    monkeypatch.setattr(where, _raise(ValueError("a bug")))
    result = CliRunner().invoke(main, ["classify", RCRS_FASTA, "-q"])
    assert result.exit_code == 1
    assert "unexpected error ValueError: a bug" in result.stderr


@pytest.mark.parametrize(
    "where", ["evehap.core.classifier.Classifier.classify", "evehap.inputs.get_adapter"]
)
def test_an_input_error_is_a_bad_input(monkeypatch: pytest.MonkeyPatch, where: str) -> None:
    monkeypatch.setattr(where, _raise(InputError("the file is bad")))
    result = CliRunner().invoke(main, ["classify", RCRS_FASTA, "-q"])
    assert result.exit_code == 1
    assert "the file is bad" in result.stderr
    assert "unexpected" not in result.stderr


def test_a_plain_value_error_in_info_is_unexpected(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("evehap.cli._first_profile", _raise(ValueError("a bug")))
    result = CliRunner().invoke(main, ["info", RCRS_FASTA])
    assert result.exit_code == 1
    assert "unexpected error ValueError: a bug" in result.stderr
