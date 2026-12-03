"""Tests for evehap.core.roots: the root sequences of the bundled trees."""

import pytest

from evehap.core.phylotree import Phylotree
from evehap.core.roots import RCRS_TREE, RootSequenceError, rcrs_sequence, rsrs_root_sequence

RSRS_TREE = RCRS_TREE.with_name("tree-rsrs.xml")
# Positions where the RSRS root and rCRS are both bases and differ
RSRS_RCRS_DIFFERENCES = 49


def test_rsrs_root_differs_from_rcrs_at_the_known_positions():
    root, rcrs = rsrs_root_sequence(), rcrs_sequence()
    assert len(root) == len(rcrs)
    differences = {i + 1: b for i, (a, b) in enumerate(zip(rcrs, root)) if a != b}
    assert len(differences) == RSRS_RCRS_DIFFERENCES
    assert (differences[73], differences[263], differences[825], differences[16311]) == (
        "G",
        "G",
        "A",
        "C",
    )


def test_rsrs_tree_replays_to_rcrs_at_h2a2a1():
    """The derived root is consistent with the RSRS tree: its rCRS node expects nothing."""
    tree = Phylotree.load(str(RSRS_TREE))
    assert tree.polarity is not None and tree.polarity.root == rsrs_root_sequence()
    assert tree.expected_mutations(tree.nodes["H2a2a1"]) == ()


def test_rcrs_tree_is_rooted_at_rcrs():
    tree = Phylotree.load(str(RCRS_TREE))
    assert tree.polarity is not None and tree.polarity.root_differences == ()
    assert tree.expected_mutations(tree.nodes["H2a2a1"]) == ()


def test_wrong_root_fails_the_load():
    """A root that differs where the path to H2a2a1 never mutates cannot give rCRS there."""
    root = rsrs_root_sequence()
    wrong = ("A" if root[0] != "A" else "C") + root[1:]
    with pytest.raises(RootSequenceError, match="H2a2a1 does not replay to rCRS"):
        Phylotree.load(str(RSRS_TREE), root_sequence=wrong)


def _custom_tree(tmp_path, top, child="X"):
    path = tmp_path / "tree.xml"
    path.write_text(
        f'<phylotree><haplogroup name="{top}"><haplogroup name="{child}">'
        "<details><poly>73G</poly></details></haplogroup></haplogroup></phylotree>"
    )
    return str(path)


def test_unrecognised_root_is_assumed_rcrs_with_a_warning(tmp_path):
    with pytest.warns(UserWarning) as record:
        tree = Phylotree.load(_custom_tree(tmp_path, "Custom"))
    messages = " ".join(str(w.message) for w in record)
    assert "assuming the tree is rooted at rCRS" in messages
    assert "cannot be verified" in messages
    assert tree.polarity is not None and tree.polarity.root == rcrs_sequence()


def test_unrecognised_root_is_checked_when_the_tree_has_h2a2a1(tmp_path):
    with pytest.warns(UserWarning, match="assuming"):
        with pytest.raises(RootSequenceError):
            Phylotree.load(_custom_tree(tmp_path, "Custom", child="H2a2a1"))


def test_custom_rcrs_rooted_tree_loads_without_warning(tmp_path, recwarn):
    Phylotree.load(_custom_tree(tmp_path, "H2a2a1"))
    assert not [w for w in recwarn if issubclass(w.category, UserWarning)]
