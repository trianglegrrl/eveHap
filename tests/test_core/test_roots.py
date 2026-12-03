"""Tests for evehap.core.roots: the root sequences of the bundled trees."""

from evehap.core.phylotree import Phylotree
from evehap.core.roots import RCRS_TREE, rcrs_sequence, rsrs_root_sequence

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
