"""``classify -o`` into a directory that does not exist, or onto a directory.

``open(output, "w")`` ran after every sample was classified and ended in an uncaught
FileNotFoundError traceback. The path is now checked when the option is parsed, before
any work, and a write that still fails is a click error naming the path.
"""

from pathlib import Path

import click
import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.output.output_path import write_output

RCRS_FASTA = str(Path(__file__).parent.parent / "evehap" / "data" / "reference" / "rCRS.fasta")
USAGE_ERROR = 2


def _classify(output: Path) -> "click.testing.Result":
    return CliRunner().invoke(
        main, ["classify", RCRS_FASTA, "--tree-type", "rcrs", "-q", "-o", str(output)]
    )


def _no_work(*args: object, **kwargs: object) -> None:
    raise AssertionError("the classifier was loaded before the output path was checked")


@pytest.mark.parametrize("where", ["missing-directory", "a-directory"])
def test_a_bad_output_path_is_refused_before_any_work(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, where: str
) -> None:
    output = tmp_path / "missing" / "out.tsv" if where == "missing-directory" else tmp_path
    monkeypatch.setattr("evehap.cli._load_classifier", _no_work)
    result = _classify(output)
    assert result.exit_code == USAGE_ERROR, result.output
    assert isinstance(result.exception, SystemExit)
    assert "Traceback" not in result.output
    error_lines = [line for line in result.output.splitlines() if line.startswith("Error")]
    assert len(error_lines) == 1 and str(output) in error_lines[0]


def test_a_good_output_path_is_written(tmp_path: Path) -> None:
    output = tmp_path / "out.tsv"
    result = _classify(output)
    assert result.exit_code == 0, result.output
    assert "H2a2a1" in output.read_text()


def test_a_write_that_fails_later_is_a_click_error_naming_the_path(tmp_path: Path) -> None:
    """The directory can vanish between the check and the write."""
    output = tmp_path / "gone" / "out.tsv"
    with pytest.raises(click.FileError) as err:
        write_output(str(output), "text")
    assert str(output) in err.value.format_message()
