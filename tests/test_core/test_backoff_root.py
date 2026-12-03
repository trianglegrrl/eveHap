"""Reaching the root gives the same answer on both bundled trees (TASKS.md A1, A26).

The root (mt-MRCA on the rCRS tree, mtMRCA on the RSRS tree) is the node whose states are
the RSRS's. Its branch, for the back-off, is its difference from rCRS: the RSRS state at 49
positions. That set is the same on both trees, so the same evidence gives the same outcome.

The root is every sample's ancestor, so reporting it was never wrong, only uninformative,
and it was what a sample with no evidence below it got. By the owner's decision (A26) it
is reported only when positively supported: each branch just below it (L0 and
L1'2'3'4'5'6) has a site observed in the root's state and none observed in the branch's
own. A sample showing the root states and nothing on those branches is NA
(NO_SUPPORTED_NODE), and its JSON still says where the back-off stopped.
"""

from __future__ import annotations

import warnings
from functools import lru_cache

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.backoff import _base_at, _rsrs_states, branch_states, phylogenetic_parents
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence

ROOTS = {"rcrs": "mt-MRCA", "rsrs": "mtMRCA"}


@lru_cache(maxsize=None)
def _classifier(tree_type: str) -> Classifier:
    config = TREE_TYPES[tree_type]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = Phylotree.load(str(config["tree"]), str(config["weights"]))
    return Classifier(tree, reference=rcrs_sequence(), weights_path=str(config["weights"]))


def _observed(states) -> AlleleProfile:
    profile = AlleleProfile(sample_id="s", source_format="FASTA")
    rcrs = rcrs_sequence()
    for pos, base in sorted(states):
        profile.add_observation(
            AlleleObservation(position=pos, ref_allele=rcrs[pos - 1], alleles={base: 1.0})
        )
    return profile


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_both_trees_test_the_root_on_the_same_states(tree_type):
    classifier = _classifier(tree_type)
    tree, scorer = classifier.phylotree, classifier._scorer
    root = ROOTS[tree_type]
    assert phylogenetic_parents(tree, scorer.expected_states)[root] is None
    assert scorer.expected_states(tree.nodes[root]) == set(_rsrs_states())


def _child_sites_in_root_state(tree_type: str, children=None) -> set:
    """For the branches just below the root (or those named), each site the branch
    changes, observed in the root's state."""
    classifier = _classifier(tree_type)
    tree, scorer = classifier.phylotree, classifier._scorer
    root = ROOTS[tree_type]
    parents = phylogenetic_parents(tree, scorer.expected_states)
    own = scorer.expected_states(tree.nodes[root])
    sites = set()
    for name, parent in parents.items():
        if parent != root or (children is not None and name not in children):
            continue
        added, dropped = branch_states(scorer.expected_states(tree.nodes[name]), own)
        sites |= {(p, _base_at(own, p)) for p, _ in added | dropped}
    return sites


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_sample_showing_only_the_root_states_is_the_root_on_both_trees(tree_type):
    """The root states include sites of both child branches in the root's state (263G
    for L0, 146C and others for L1'2'3'4'5'6)."""
    result = _classifier(tree_type).classify(_observed(_rsrs_states()))
    assert result.haplogroup == ROOTS[tree_type]
    assert result.backed_off_to is None


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_root_with_both_child_branches_ancestral_is_the_root(tree_type):
    states = set(_rsrs_states()) | _child_sites_in_root_state(tree_type)
    result = _classifier(tree_type).classify(_observed(states))
    assert result.haplogroup == ROOTS[tree_type]
    assert result.backed_off_to is None


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("child", ["L0", "L1'2'3'4'5'6"])
def test_one_child_branch_unobserved_is_not_the_root(tree_type, child):
    """Ancestral on one side of the root says nothing about the other side."""
    other = {"L0": "L1'2'3'4'5'6", "L1'2'3'4'5'6": "L0"}[child]
    states = set(_rsrs_states()) | _child_sites_in_root_state(tree_type, {other})
    shown = {p for p, _ in _child_sites_in_root_state(tree_type, {child})}
    states = {(p, b) for p, b in states if p not in shown}
    result = _classifier(tree_type).classify(_observed(states))
    assert result.haplogroup == "NA"
    assert result.backed_off_to == ROOTS[tree_type]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_one_site_per_child_branch_is_enough(tree_type):
    """The least evidence on each side: one site of each child branch in the root state."""
    shown = {p for p, _ in _child_sites_in_root_state(tree_type)}
    states = {(p, b) for p, b in _rsrs_states() if p not in shown}
    for child in ("L0", "L1'2'3'4'5'6"):
        states.add(max(_child_sites_in_root_state(tree_type, {child})))
    result = _classifier(tree_type).classify(_observed(states))
    assert result.haplogroup == ROOTS[tree_type]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_derived_child_site_is_not_the_root(tree_type):
    """L0 shown in the root state, L1'2'3'4'5'6 at one site against it and none for it:
    not the root (and not enough for L1'2'3'4'5'6, so NA)."""
    rcrs = rcrs_sequence()
    shown = {p for p, _ in _child_sites_in_root_state(tree_type, {"L1'2'3'4'5'6"})}
    states = {(p, b) for p, b in _rsrs_states() if p not in shown}
    # 146: L1'2'3'4'5'6 drops the root's 146C, back to rCRS's T
    states.add((146, rcrs[145]))
    result = _classifier(tree_type).classify(_observed(states))
    assert result.haplogroup != ROOTS[tree_type]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_same_positions_in_the_rcrs_state_are_not_the_root(tree_type):
    rcrs = rcrs_sequence()
    result = _classifier(tree_type).classify(
        _observed({(p, rcrs[p - 1]) for p, _ in _rsrs_states()})
    )
    assert result.haplogroup != ROOTS[tree_type]
