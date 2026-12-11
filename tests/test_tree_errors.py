"""A bad tree or BAM is an InputError; a ValueError out of the loaders or the damage
commands is a bug (TASKS.md B10).
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.damage import count_reads
from evehap.core.phylotree import Phylotree
from evehap.errors import InputError

RCRS_FASTA = str(Path(__file__).parent.parent / "evehap" / "data" / "reference" / "rCRS.fasta")

BAD_TREES = {
    ".xml": [
        "not a tree",
        "<tree/>",
        '<phylotree><haplogroup name="A"><details><poly>73Q</poly></details></haplogroup></phylotree>',
        '<phylotree><haplogroup name="A"><details><poly>99999G</poly></details></haplogroup></phylotree>',
        '<phylotree><haplogroup name="A"/><haplogroup name="A"/></phylotree>',
    ],
    ".json": ["{", "[]", '{"name":"L","HG":"73Q"}'],
}


@pytest.mark.filterwarnings("ignore::UserWarning")
@pytest.mark.parametrize(
    ("suffix", "text"), [(sfx, t) for sfx, texts in BAD_TREES.items() for t in texts]
)
def test_a_bad_tree_is_an_input_error(tmp_path: Path, suffix: str, text: str) -> None:
    path = tmp_path / f"t{suffix}"
    path.write_text(text)
    with pytest.raises(InputError):
        Phylotree.load(str(path))


# A ValueError out of the loader is a bug, an InputError a bad tree.


def _raise(error: Exception) -> Callable[..., None]:
    def raising(*args: object, **kwargs: object) -> None:
        raise error

    return raising


def test_a_value_error_loading_a_tree_is_unexpected(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("evehap.cli.Phylotree.load", _raise(ValueError("a bug")))
    result = CliRunner().invoke(main, ["classify", RCRS_FASTA, "-q"])
    assert result.exit_code == 1
    assert "unexpected error ValueError: a bug" in result.stderr
    assert "Error loading phylotree" not in result.stderr


def test_an_input_error_loading_a_tree_exits_3(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("evehap.cli.Phylotree.load", _raise(InputError("the tree is bad")))
    result = CliRunner().invoke(main, ["classify", RCRS_FASTA, "-q"])
    assert result.exit_code == 3
    assert "the tree is bad" in result.stderr


def test_a_value_error_reading_a_tree_in_info_is_unexpected(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    tree = tmp_path / "t.json"
    tree.write_text('{"name":"L"}')
    monkeypatch.setattr("evehap.cli.Phylotree.load", _raise(ValueError("a bug")))
    result = CliRunner().invoke(main, ["info", str(tree)])
    assert result.exit_code == 1
    assert "unexpected error ValueError: a bug" in result.stderr


# Damage: "No mtDNA contig" is a bad file, any other ValueError a bug.


def _bam_without_mtdna(tmp_path: Path) -> str:
    path = str(tmp_path / "x.bam")
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(path, "wb", header=header):
        pass
    pysam.index(path)
    return path


def test_no_mtdna_contig_in_damage_is_an_input_error(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="no mtDNA contig"):
        count_reads(_bam_without_mtdna(tmp_path), ())


def test_damage_says_a_file_with_no_mtdna_contig_plainly(tmp_path: Path) -> None:
    result = CliRunner().invoke(main, ["damage", _bam_without_mtdna(tmp_path)])
    assert result.exit_code == 1
    assert "could not estimate damage" in result.stderr
    assert "unexpected" not in result.stderr


def test_a_value_error_in_damage_is_unexpected(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("evehap.cli.measure_libraries", _raise(ValueError("a bug")))
    result = CliRunner().invoke(main, ["damage", _bam_without_mtdna(tmp_path)])
    assert result.exit_code == 1
    assert "unexpected error ValueError: a bug" in result.stderr


def test_a_value_error_in_the_library_fit_is_not_swallowed(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from evehap.inputs import warn_on_library_mismatch
    from evehap.output.result import HaplogroupResult

    result = HaplogroupResult.__new__(HaplogroupResult)  # the fit never reads it
    monkeypatch.setattr("evehap.inputs.fit_library", _raise(ValueError("a bug")))
    with pytest.raises(ValueError, match="a bug"):
        warn_on_library_mismatch("x.bam", "double-stranded", result, True)
