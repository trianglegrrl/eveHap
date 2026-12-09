"""Haplogroup names are stripped and normalised at load (TASKS.md E3)."""

from pathlib import Path

import pytest

from evehap.core.names import DuplicateHaplogroupError, normalise_name
from evehap.core.phylotree import Phylotree

RSRS_TREE = Path(__file__).resolve().parents[2] / "evehap" / "data" / "phylotree" / "tree-rsrs.xml"


@pytest.mark.parametrize(
    ("raw", "name"),
    [("L3b1a+152C! ", "L3b1a+152C!"), ("M4’’67", "M4''67"), (" H2a2a1", "H2a2a1")],
)
def test_normalise_name(raw, name):
    assert normalise_name(raw) == name


def test_empty_name_is_rejected():
    with pytest.raises(ValueError):
        normalise_name("  ")


def test_bundled_rsrs_names_are_clean():
    names = set(Phylotree.load(str(RSRS_TREE)).nodes)
    assert {"L3b1a+152C!", "M4''67", "M4''67+16311!"} <= names
    assert all(name == name.strip() and name.isascii() for name in names)


def test_duplicate_after_normalisation_fails_the_load(tmp_path):
    tree = tmp_path / "tree.xml"
    tree.write_text(
        '<phylotree><haplogroup name="A"><haplogroup name="A "/></haplogroup></phylotree>'
    )
    with pytest.raises(DuplicateHaplogroupError, match="'A'"):
        Phylotree.load(str(tree))
