"""A tree file scored with another tree's weights is warned of, under ``-q`` too (TASKS.md
H11): an XML ``--tree`` that is not the bundled tree of its ``--tree-type`` is scored with
that type's weights, which only an information line said, and ``-q`` hides those.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.cli import main
from evehap.resources import TREE_TYPES
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd

RCRS_TREE = Path(TREE_TYPES["rcrs"]["tree"])
BUILD17_TREE = Path(TREE_TYPES["rcrs17"]["tree"])
LEAF = Path(__file__).resolve().parent / "fixtures" / "mitoleaf" / "tree-fragment.json"
SAID = "is scored with the weights of --tree-type"


@pytest.fixture
def custom(tmp_path: Path) -> Path:
    """The bundled rCRS tree with a comment added: another file, the same tree."""
    tree = tmp_path / "custom.xml"
    tree.write_bytes(RCRS_TREE.read_bytes() + b"<!-- edited -->\n")
    return tree


def _classify(tmp_path: Path, *args: str) -> Result:
    hsd = write_hsd(tmp_path / "s.hsd", [("s1", haplotype("rcrs", "H1"))])
    return CliRunner().invoke(main, ["classify", str(hsd), "-q", *args])


def _warnings(result: Result) -> list[str]:
    return [line for line in result.stderr.splitlines() if line.startswith("Warning:")]


def test_a_custom_tree_is_warned_of_under_quiet(tmp_path: Path, custom: Path) -> None:
    result = _classify(tmp_path, "--tree", str(custom))
    assert result.exit_code == 0, result.output
    assert _warnings(result) == [
        f"Warning: {custom}: this is not the bundled rcrs tree, and {SAID} rcrs, which "
        "were made for that tree"
    ]


def test_the_warning_names_the_tree_type_given(tmp_path: Path, custom: Path) -> None:
    result = _classify(tmp_path, "--tree", str(custom), "--tree-type", "rcrs17", "--root", "rcrs")
    assert f"{SAID} rcrs17" in result.stderr


def test_a_tree_found_by_name_is_warned_of(tmp_path: Path, custom: Path, monkeypatch) -> None:
    monkeypatch.setenv("EVEHAP_DATA_DIR", str(custom.parent))
    monkeypatch.chdir(tmp_path.parent)
    result = _classify(tmp_path, "--tree", custom.name)
    assert len(_warnings(result)) == 1
    assert SAID in result.stderr


def test_a_copy_of_the_bundled_tree_of_its_type_is_not_warned_of(tmp_path: Path) -> None:
    copy = tmp_path / "copy.xml"
    shutil.copy(RCRS_TREE, copy)
    result = _classify(tmp_path, "--tree", str(copy))
    assert result.exit_code == 0, result.output
    assert _warnings(result) == []


def test_a_bundled_tree_type_is_not_warned_of(tmp_path: Path) -> None:
    assert _warnings(_classify(tmp_path)) == []


def test_a_mitoleaf_tree_has_no_weights_to_warn_of(tmp_path: Path) -> None:
    result = _classify(tmp_path, "--tree", str(LEAF))
    assert SAID not in result.stderr


def test_build_17_under_another_type_keeps_its_one_warning(tmp_path: Path) -> None:
    copy = tmp_path / "b17.xml"
    shutil.copy(BUILD17_TREE, copy)
    result = _classify(tmp_path, "--tree", str(copy))
    assert len(_warnings(result)) == 1
    assert "--tree-type rcrs17" in result.stderr


def test_a_tree_that_cannot_be_loaded_gets_its_error_and_no_warning(tmp_path: Path) -> None:
    bad = tmp_path / "bad.xml"
    bad.write_text("not a tree")
    result = _classify(tmp_path, "--tree", str(bad))
    assert result.exit_code == 3, result.output
    assert _warnings(result) == []
