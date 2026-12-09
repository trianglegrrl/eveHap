"""The one scorer of truth tests and the simulation: exact, ancestor, NA or wrong."""

from __future__ import annotations

import dataclasses

import pytest

from tests.truth.haplotype import all_haplotypes
from tests.truth.outcome import Outcome, score_call


def test_the_truth_itself_is_exact():
    assert score_call("rcrs", "H1", "H1") is Outcome.EXACT


@pytest.mark.parametrize("call", ["NA", "", None])
def test_no_haplogroup_is_na(call):
    assert score_call("rcrs", "H1", call) is Outcome.NA


def test_an_ancestor_of_the_truth_is_ancestor():
    assert score_call("rcrs", "H1", "H") is Outcome.ANCESTOR


def test_a_node_on_another_lineage_is_wrong():
    assert score_call("rcrs", "H1", "J1") is Outcome.WRONG


def test_a_name_the_tree_does_not_hold_is_wrong():
    assert score_call("rcrs", "H1", "NoSuchNode") is Outcome.WRONG


def test_a_descendant_the_sample_does_not_carry_is_wrong():
    assert score_call("rcrs", "H1", "H1a") is Outcome.WRONG


def test_a_descendant_whose_states_the_perturbed_sample_carries_is_exact():
    """A sample perturbed into its child's sequence is the child: calling it is exact."""
    haps = all_haplotypes("rcrs")
    sample = dataclasses.replace(haps["H1"], substitutions=haps["H1a"].substitutions)
    assert score_call("rcrs", "H1", "H1a", sample) is Outcome.EXACT


def test_a_descendant_that_undoes_a_state_the_sample_shows_is_wrong():
    """Carrying the child's substitutions is not enough when the child also lost one the
    sample still shows (a back mutation on the child's branch)."""
    haps = all_haplotypes("rcrs")
    parent, child = _parent_and_back_mutated_child()
    sample = dataclasses.replace(
        haps[parent],
        substitutions=tuple(
            sorted(set(haps[parent].substitutions) | set(haps[child].substitutions))
        ),
    )
    assert score_call("rcrs", parent, child, sample) is Outcome.WRONG


def _parent_and_back_mutated_child() -> tuple[str, str]:
    from tests.truth.tree import load_tree

    tree = load_tree("rcrs")
    haps = all_haplotypes("rcrs")
    for name, node in sorted(tree.nodes.items()):
        if node.parent is None or name not in haps or node.parent not in haps:
            continue
        child_positions = {p for p, _ in haps[name].substitutions}
        lost = {p for p, _ in haps[node.parent].substitutions} - child_positions
        gained = set(haps[name].substitutions) - set(haps[node.parent].substitutions)
        if lost and gained and haps[name].is_resolved:
            return node.parent, name
    raise AssertionError("no back-mutated child on the rCRS tree")
