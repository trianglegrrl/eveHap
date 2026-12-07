"""``evehap --debug`` shows the traceback of an error; without it the message is short
(TASKS.md B12).

An error eveHap did not expect ended in a Python traceback, and one it caught (a file
that could not be read) left no way to see where it came from.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main

RCRS_FASTA = str(Path(__file__).parent.parent / "evehap" / "data" / "reference" / "rCRS.fasta")


def _boom(*args: object, **kwargs: object) -> None:
    raise RuntimeError("boom")


def test_an_unexpected_error_is_one_line_without_debug(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("evehap.cli._load_classifier", _boom)
    result = CliRunner().invoke(main, ["classify", RCRS_FASTA, "-q"])
    assert result.exit_code == 1
    assert isinstance(result.exception, SystemExit)
    assert "Traceback" not in result.stderr
    assert "unexpected error RuntimeError: boom" in result.stderr
    assert "--debug" in result.stderr


def test_an_unexpected_error_is_raised_with_debug(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("evehap.cli._load_classifier", _boom)
    result = CliRunner().invoke(main, ["--debug", "classify", RCRS_FASTA, "-q"])
    assert result.exit_code == 1
    assert isinstance(result.exception, RuntimeError)


def test_a_failed_file_shows_its_traceback_with_debug(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("evehap.inputs.get_adapter", _boom)
    plain = CliRunner().invoke(main, ["classify", RCRS_FASTA, "-q"])
    debug = CliRunner().invoke(main, ["--debug", "classify", RCRS_FASTA, "-q"])
    assert plain.exit_code == debug.exit_code == 1
    assert "Traceback" not in plain.stderr
    assert "Traceback (most recent call last)" in debug.stderr
    assert "RuntimeError: boom" in debug.stderr


def test_a_bad_input_shows_its_traceback_with_debug(tmp_path: Path) -> None:
    bad = tmp_path / "bad.hsd"
    bad.write_text("no tab here\n")
    debug = CliRunner().invoke(main, ["--debug", "classify", str(bad), "-q"])
    assert debug.exit_code == 1
    assert "Traceback (most recent call last)" in debug.stderr


def test_a_tree_that_cannot_be_read_shows_its_traceback_with_debug(tmp_path: Path) -> None:
    tree = tmp_path / "tree.json"
    tree.write_text("[1, 2]")
    args = ["classify", RCRS_FASTA, "-q", "--tree", str(tree)]
    plain = CliRunner().invoke(main, args)
    debug = CliRunner().invoke(main, ["--debug", *args])
    assert plain.exit_code == debug.exit_code == 3
    assert "Traceback" not in plain.stderr
    assert "Traceback (most recent call last)" in debug.stderr
