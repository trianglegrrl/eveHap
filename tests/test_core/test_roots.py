"""Tests for evehap.core.roots: the root sequences of the bundled trees."""

import pytest

from evehap.core.phylotree import Phylotree, UnweightedTreeWarning
from evehap.core.roots import (
    DATA_DIR,
    MAX_REDUNDANT_FRACTION,
    MIN_ROOT_VOTES,
    RSRS_ROOT_DIFFERENCES,
    RootSequenceError,
    rcrs_sequence,
    redundant_substitutions,
    rsrs_root_sequence,
)

RCRS_TREE = DATA_DIR / "phylotree" / "tree-rcrs.xml"
RSRS_TREE = RCRS_TREE.with_name("tree-rsrs.xml")
# Positions where the RSRS root and rCRS are both bases and differ
RSRS_RCRS_DIFFERENCES = 49


def test_rsrs_root_differs_from_rcrs_at_the_known_positions():
    root, rcrs = rsrs_root_sequence(), rcrs_sequence()
    assert len(root) == len(rcrs)
    differences = {i + 1: b for i, (a, b) in enumerate(zip(rcrs, root, strict=True)) if a != b}
    assert len(differences) == RSRS_RCRS_DIFFERENCES
    assert differences[73] == "G"
    assert differences[263] == "G"
    assert differences[825] == "A"
    assert differences[16311] == "C"


def test_rsrs_tree_replays_to_rcrs_at_h2a2a1():
    """The derived root is consistent with the RSRS tree: its rCRS node expects nothing."""
    tree = Phylotree.load(str(RSRS_TREE))
    assert tree.polarity is not None
    assert tree.polarity.root == rsrs_root_sequence()
    assert tree.expected_mutations(tree.nodes["H2a2a1"]) == ()


def test_rcrs_tree_is_rooted_at_rcrs():
    tree = Phylotree.load(str(RCRS_TREE))
    assert tree.polarity is not None
    assert tree.polarity.root_differences == ()
    assert tree.expected_mutations(tree.nodes["H2a2a1"]) == ()


def test_wrong_root_fails_the_load():
    """A root that differs where the path to H2a2a1 never mutates cannot give rCRS there."""
    root = rsrs_root_sequence()
    wrong = ("A" if root[0] != "A" else "C") + root[1:]
    with pytest.raises(RootSequenceError, match="H2a2a1 does not replay to rCRS"):
        Phylotree.load(str(RSRS_TREE), root_sequence=wrong)


# The RSRS states of the first MIN_ROOT_VOTES root differences (73G, 146C, ...):
# each redundant from RSRS only, so each a vote for rCRS
RCRS_VOTES = "".join(f"<poly>{p}{b}</poly>" for p, b in RSRS_ROOT_DIFFERENCES[:MIN_ROOT_VOTES])


def _custom_tree(tmp_path, top, child="X"):
    path = tmp_path / "tree.xml"
    path.write_text(
        f'<phylotree><haplogroup name="{top}"><haplogroup name="{child}">'
        f"<details>{RCRS_VOTES}</details></haplogroup></haplogroup></phylotree>"
    )
    return str(path)


def test_tree_without_h2a2a1_gets_its_root_from_evidence_and_a_warning(tmp_path):
    """73G, 146C, ... restate RSRS's states: redundant from RSRS, so the root is rCRS."""
    with pytest.warns(UserWarning, match="cannot be verified"):
        tree = Phylotree.load(_custom_tree(tmp_path, "Custom"))
    assert tree.polarity is not None
    assert tree.polarity.root == rcrs_sequence()


def test_wrong_h2a2a1_fails_whatever_the_top_name(tmp_path):
    with pytest.raises(RootSequenceError):
        Phylotree.load(_custom_tree(tmp_path, "Custom", child="H2a2a1"))


def test_custom_rcrs_rooted_tree_loads_without_warning(tmp_path, recwarn):
    Phylotree.load(_custom_tree(tmp_path, "H2a2a1"))
    root_warnings = [
        w
        for w in recwarn
        if issubclass(w.category, UserWarning)
        and not issubclass(w.category, UnweightedTreeWarning)  # about weights, not the root
    ]
    assert not root_warnings


def test_rsrs_differences_are_the_rcrs_tree_path_to_mt_mrca():
    """The shipped constant is what the bundled rCRS tree's path to mt-MRCA gives."""
    tree = Phylotree.load(str(RCRS_TREE))
    path = tree.expected_mutations(tree.nodes["mt-MRCA"])
    assert all(m.kind == "substitution" for m in path)
    assert tuple((m.position, m.derived) for m in path) == RSRS_ROOT_DIFFERENCES


@pytest.mark.parametrize(
    ("tree_file", "right", "wrong"),
    [("tree-rcrs.xml", "rcrs", "rsrs"), ("tree-rsrs.xml", "rsrs", "rcrs")],
)
def test_redundant_substitutions_tell_the_roots_apart(tree_file, right, wrong):
    roots = {"rcrs": rcrs_sequence(), "rsrs": rsrs_root_sequence()}
    tree = Phylotree.load(str(RCRS_TREE.with_name(tree_file)))
    fit, misfit = (redundant_substitutions(tree, roots[k]) for k in (right, wrong))
    assert fit.fraction < MAX_REDUNDANT_FRACTION < misfit.fraction


@pytest.mark.parametrize(
    ("tree_file", "top"), [("tree-rsrs.xml", "mtMRCA"), ("tree-rcrs.xml", "H2a2a1")]
)
@pytest.mark.filterwarnings("ignore:tree has no H2a2a1")
def test_renamed_top_node_keeps_the_root(tmp_path, tree_file, top):
    """The root is chosen by the tree's substitutions, not by its top node's name."""
    source = RCRS_TREE.with_name(tree_file).read_text()
    renamed = tmp_path / "renamed.xml"
    renamed.write_text(source.replace(f'name="{top}"', 'name="Top"', 1))
    tree = Phylotree.load(str(renamed))
    expected_root = rsrs_root_sequence() if top == "mtMRCA" else rcrs_sequence()
    assert tree.polarity is not None
    assert tree.polarity.root == expected_root


def test_tree_that_fits_neither_root_fails_the_load(tmp_path):
    """Substitutions to the state already present, at positions where both roots agree."""
    reference = rcrs_sequence()
    polys = "".join(f"<poly>{p}{reference[p - 1]}</poly>" for p in (5, 6, 7))
    path = tmp_path / "tree.xml"
    path.write_text(
        f'<phylotree><haplogroup name="Top"><haplogroup name="X"><details>{polys}'
        "</details></haplogroup></haplogroup></phylotree>"
    )
    with pytest.raises(RootSequenceError, match="fits neither"):
        Phylotree.load(str(path))
