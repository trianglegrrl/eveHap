"""A tree loaded without a stated root gets one only on enough evidence (TASKS.md E8).

Subtrees exported from the bundled trees lack the branches above their top node, so few
of their substitutions tell rCRS from RSRS, and some of those mislead. Each one either
loads with its source tree's root or is refused with ``RootNotInferredError``; none
loads with the other root. With the root stated, each loads with that root; a stated
root that the evidence would reject for the other one is refused.
"""

from __future__ import annotations

import warnings
from pathlib import Path
from types import SimpleNamespace
from typing import cast

import pytest

from evehap.core.phylotree import Phylotree
from evehap.core.roots import (
    DATA_DIR,
    RootContradictedError,
    RootNotInferredError,
    choose_root,
    rcrs_sequence,
    root_votes,
    rsrs_root_sequence,
)
from tests.subtrees import SOURCE_ROOTS, write_subtree

ROOTS = {"rCRS": rcrs_sequence(), "RSRS": rsrs_root_sequence()}

#: (bundled tree, subtree's top haplogroup, root it is inferred with; None: refused)
SUBTREES = [
    ("rcrs", "P", None),
    ("rcrs", "P2", None),
    ("rcrs", "K1a4c1", None),
    ("rcrs", "L2e1", None),
    ("rcrs", "M35b2", None),
    ("rcrs", "U", "rCRS"),
    ("rcrs", "U5", "rCRS"),
    ("rcrs", "L0", None),
    ("rcrs", "L3e1", "rCRS"),
    ("rsrs", "P", None),
    ("rsrs", "P2", None),
    ("rsrs", "K1a4c1", None),
    ("rsrs", "L2e1", None),
    ("rsrs", "M35b2", None),
    ("rsrs", "U", None),
    ("rsrs", "U5", None),
    ("rsrs", "L0", "RSRS"),
    ("rsrs", "L3e1", None),
]


def _load(path: Path, root: str | None = None) -> Phylotree:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # no H2a2a1, no weights: not what is tested
        return Phylotree.load(str(path), root_sequence=root)


def _root_name(tree: Phylotree) -> str:
    assert tree.polarity is not None
    return next(name for name, seq in ROOTS.items() if seq == tree.polarity.root)


@pytest.mark.parametrize(("source", "top", "inferred"), [s for s in SUBTREES if s[2]])
def test_a_subtree_with_enough_evidence_gets_its_source_root(tmp_path, source, top, inferred):
    tree = _load(write_subtree(source, top, tmp_path / "sub.xml"))
    assert _root_name(tree) == inferred


@pytest.mark.parametrize(("source", "top"), [s[:2] for s in SUBTREES if s[2] is None])
def test_a_subtree_with_too_little_evidence_is_refused(tmp_path, source, top):
    with pytest.raises(RootNotInferredError):
        _load(write_subtree(source, top, tmp_path / "sub.xml"))


@pytest.mark.parametrize(("source", "top"), [s[:2] for s in SUBTREES])
def test_a_stated_root_is_used_as_given(tmp_path, source, top):
    root = SOURCE_ROOTS[source]
    tree = _load(write_subtree(source, top, tmp_path / "sub.xml"), ROOTS[root])
    assert _root_name(tree) == root


def test_the_refusal_says_how_many_substitutions_tell_the_roots_apart(tmp_path):
    with pytest.raises(
        RootNotInferredError, match=r"0 substitutions fit only rCRS and 0 only RSRS"
    ):
        _load(write_subtree("rsrs", "K1a4c1", tmp_path / "sub.xml"))


@pytest.mark.parametrize("source", sorted(SOURCE_ROOTS))
def test_no_subtree_of_a_bundled_tree_is_inferred_with_the_other_root(source):
    """Every haplogroup's subtree, inferred in place: right root, or refused."""
    tree = _load(DATA_DIR / "phylotree" / f"tree-{source}.xml")
    wrong = []
    for name, node in tree.nodes.items():
        subtree = SimpleNamespace(root=SimpleNamespace(children=[node]))
        try:
            root = choose_root(cast(Phylotree, subtree))  # a stand-in: only root.children
        except RootNotInferredError:
            continue
        if root != ROOTS[SOURCE_ROOTS[source]]:
            wrong.append(name)
    assert wrong == []


@pytest.mark.parametrize(("source", "stated"), [("rcrs", "RSRS"), ("rsrs", "rCRS")])
def test_a_stated_root_the_tree_contradicts_is_refused(source, stated):
    other = SOURCE_ROOTS[source]
    with pytest.raises(RootContradictedError, match=f"point to {other} .*, not {stated}"):
        _load(DATA_DIR / "phylotree" / f"tree-{source}.xml", ROOTS[stated])


@pytest.mark.parametrize("stated", sorted(ROOTS))
def test_a_stated_root_is_kept_for_a_tree_with_little_evidence(tmp_path, stated):
    """73G restates RSRS's state: one vote for rCRS, too few to overrule a stated RSRS."""
    path = tmp_path / "thin.xml"
    path.write_text(
        '<phylotree><haplogroup name="Top"><haplogroup name="X">'
        "<details><poly>73G</poly></details></haplogroup></haplogroup></phylotree>"
    )
    assert _root_name(_load(path, ROOTS[stated])) == stated


def test_a_substitution_after_a_deletion_at_its_position_is_no_vote(tmp_path):
    """73G below 73d changes a deleted position: not the first state there, so it says
    nothing about the root's base at 73."""
    path = tmp_path / "deleted.xml"
    path.write_text(
        '<phylotree><haplogroup name="A"><details><poly>73d</poly></details>'
        '<haplogroup name="B"><details><poly>73G</poly></details></haplogroup>'
        "</haplogroup></phylotree>"
    )
    tree = _load(path, ROOTS["rCRS"])
    assert root_votes(tree) == {"rCRS": 0, "RSRS": 0}


def test_the_refusal_counts_one_substitution_in_the_singular(tmp_path):
    path = tmp_path / "thin.xml"
    path.write_text(
        '<phylotree><haplogroup name="Top"><haplogroup name="X">'
        "<details><poly>73G</poly></details></haplogroup></haplogroup></phylotree>"
    )
    with pytest.raises(RootNotInferredError, match="1 substitution fits only rCRS and 0 only"):
        _load(path)
