"""The back-off rule's parts (TASKS.md A1): phylogenetic parents, common ancestor, branch
evidence."""

from __future__ import annotations

import warnings
from functools import lru_cache

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.backoff import (
    BranchEvidence,
    branch_evidence,
    common_ancestor,
    phylogenetic_parents,
    place,
)
from evehap.core.classifier import KulczynskiScorer
from evehap.core.phylotree import Phylotree


@lru_cache(maxsize=None)
def _tree_and_parents(tree_type: str):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = Phylotree.load(str(TREE_TYPES[tree_type]["tree"]))
    scorer = KulczynskiScorer(tree)
    return tree, phylogenetic_parents(tree, scorer.expected_states)


@pytest.mark.parametrize(("tree_type", "root"), [("rcrs", "mt-MRCA"), ("rsrs", "mtMRCA")])
def test_both_trees_are_rooted_at_the_common_ancestor(tree_type, root):
    _, parents = _tree_and_parents(tree_type)
    assert parents[root] is None
    assert parents["N"] == "L3"
    assert parents["L3"] == "L3'4"
    assert parents["H2a2a1"] == "H2a2a"
    assert parents["J1c2"] == "J1c"


def test_common_ancestor_of_branches_on_the_rcrs_spine():
    """Written rooted at rCRS, the rCRS tree puts L3 under N; descent runs the other way."""
    _, parents = _tree_and_parents("rcrs")
    assert common_ancestor(["J1c2", "L3e2"], parents) == "L3"
    assert common_ancestor(["H1", "L0"], parents) == "mt-MRCA"
    assert common_ancestor(["J1c2"], parents) == "J1c2"


def test_common_ancestor_needs_a_node():
    with pytest.raises(ValueError):
        common_ancestor([], {})


def test_branch_evidence_counts_added_and_dropped_states():
    parent = {(73, "G"), (263, "G"), (2232, ".1A")}
    own = {(73, "G"), (750, "G")}  # adds 750G; drops 263G and the insertion
    observed = {(750, "G"): True, (263, "G"): False, (2232, ".1A"): None}
    evidence = branch_evidence(own, parent, lambda pos, key: observed[(pos, key)])
    assert evidence == BranchEvidence(support=2, conflict=0, unobserved=1)
    assert evidence.is_supported


def test_a_weakly_supported_branch_with_a_conflict_is_not_supported():
    evidence = branch_evidence({(750, "G"), (1438, "G")}, set(), lambda pos, key: pos == 750)
    assert evidence == BranchEvidence(support=1, conflict=1, unobserved=0)
    assert not evidence.is_supported


@pytest.mark.parametrize(
    ("support", "conflict", "supported"),
    [(1, 0, True), (2, 1, False), (3, 1, True), (5, 1, True), (5, 2, False), (0, 0, False)],
)
def test_one_conflict_is_tolerated_on_a_well_supported_branch(support, conflict, supported):
    """One state against a branch (a sequencing error, private back mutation or recurrent
    site) does not cost a level when at least three others are observed as expected."""
    evidence = BranchEvidence(support=support, conflict=conflict, unobserved=0)
    assert evidence.is_supported is supported


def test_a_branch_with_nothing_observed_is_not_supported():
    assert not branch_evidence({(750, "G")}, set(), lambda pos, key: None).is_supported


def test_placement_names_every_node_tied_for_the_best_score():
    tree, parents = _tree_and_parents("rcrs")
    scorer = KulczynskiScorer(tree)
    scores = [("J1c2", 0.9), ("U5b1", 0.9), ("H1", 0.5)]
    placement = place(tree, parents, scores, scorer.expected_states, lambda pos, key: True)
    assert placement.tied == ("J1c2", "U5b1")
    assert placement.start == common_ancestor(["J1c2", "U5b1"], parents)
