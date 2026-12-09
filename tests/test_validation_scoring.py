"""The validation scorer places each call against the expected haplogroup on the tree.

A call is exact, an ancestor of the expected node (less specific), a descendant of it (more
specific), on another lineage, or no call. Rates carry a 95% Wilson interval. The old
metric, "same letters before the first digit", matched ``L3`` with ``L0a1a``.
"""

import math

import pytest

from evehap.core.phylotree import PhyloNode, Phylotree
from validation.scoring import (
    Outcome,
    score_call,
    scoring_root,
    summarise,
    wilson_interval,
)


def _tree() -> Phylotree:
    """root -> L0 -> L0a -> L0a1;  root -> L3 -> H, root -> L3 -> U"""
    tree = Phylotree()
    shape = {"L0": "root", "L0a": "L0", "L0a1": "L0a", "L3": "root", "H": "L3", "U": "L3"}
    tree.root = PhyloNode("root")
    tree.nodes["root"] = tree.root
    for name, parent_name in shape.items():
        parent = tree.nodes[parent_name]
        node = PhyloNode(name, parent=parent)
        parent.children.append(node)
        tree.nodes[name] = node
    return tree


@pytest.mark.parametrize(
    ("expected", "called", "outcome"),
    [
        ("L0a", "L0a", Outcome.EXACT),
        ("L0a1", "L0", Outcome.ANCESTOR),
        ("L0a1", "root", Outcome.ANCESTOR),
        ("L0", "L0a1", Outcome.DESCENDANT),
        ("L0a1", "L3", Outcome.OTHER),
        ("H", "U", Outcome.OTHER),
        ("H", "NA", Outcome.NO_CALL),
        ("H", "", Outcome.NO_CALL),
        ("H", None, Outcome.NO_CALL),
        ("H", "Q9", Outcome.OTHER),
        ("Q9", "H", Outcome.EXPECTED_NOT_IN_TREE),
        (" H ", "H", Outcome.EXACT),
    ],
)
def test_a_call_is_placed_against_the_expected_node(
    expected: str, called: "str | None", outcome: Outcome
) -> None:
    assert score_call(_tree(), expected, called) is outcome


def test_a_shared_first_letter_is_not_a_match() -> None:
    """``L3`` and ``L0a1`` both start with ``L``; they are different lineages."""
    assert score_call(_tree(), "L0a1", "L3") is Outcome.OTHER


def test_the_wilson_interval_of_81_in_263() -> None:
    low, high = wilson_interval(81, 263)
    assert round(low, 4) == 0.2553
    assert round(high, 4) == 0.3662


def test_the_wilson_interval_stays_inside_zero_and_one() -> None:
    assert wilson_interval(0, 10)[0] == 0.0
    assert wilson_interval(10, 10)[1] == pytest.approx(1.0)
    assert 0.0 < wilson_interval(10, 10)[0] < 1.0


def test_the_wilson_interval_of_no_samples_is_undefined() -> None:
    low, high = wilson_interval(0, 0)
    assert math.isnan(low)
    assert math.isnan(high)


def test_the_summary_counts_each_outcome_over_the_scored_samples() -> None:
    outcomes = [Outcome.EXACT] * 3 + [Outcome.ANCESTOR, Outcome.NO_CALL]
    outcomes += [Outcome.EXPECTED_NOT_IN_TREE] * 2
    summary = summarise(outcomes)
    assert summary["n"] == 5
    assert summary["expected_not_in_tree"] == 2
    assert summary["outcomes"]["exact"]["count"] == 3
    assert summary["outcomes"]["exact"]["rate"] == pytest.approx(0.6)
    low, high = summary["outcomes"]["exact"]["wilson_95"]
    assert low < 0.6 < high
    assert summary["outcomes"]["descendant"]["count"] == 0
    assert set(summary["outcomes"]) == {"exact", "ancestor", "descendant", "other", "no_call"}


def test_the_summary_of_no_scored_samples_has_no_rates() -> None:
    summary = summarise([Outcome.EXPECTED_NOT_IN_TREE])
    assert summary["n"] == 0
    exact = summary["outcomes"]["exact"]
    assert exact["count"] == 0
    assert exact["rate"] is None
    assert exact["wilson_95"] is None
    assert exact["share_of_expected"] == 0.0  # of the one expected sample


def _rcrs_style_tree() -> Phylotree:
    """Rooted like the rcrs file, at H2a, with the spine to L0 reversed:
    root -> H2a -> H -> N -> L3 -> L123 -> mt-MRCA -> L0, and H -> H66.
    The true tree is mt-MRCA -> {L0, L123 -> L3 -> N -> H -> {H2a, H66}}."""
    tree = Phylotree()
    shape = {"H2a": "root", "H": "H2a", "N": "H", "L3": "N", "L123": "L3"}
    shape |= {"mt-MRCA": "L123", "L0": "mt-MRCA"}
    shape["H66"] = "H"
    tree.root = PhyloNode("root")
    tree.nodes["root"] = tree.root
    for name, parent_name in shape.items():
        parent = tree.nodes[parent_name]
        node = PhyloNode(name, parent=parent)
        parent.children.append(node)
        tree.nodes[name] = node
    return tree


@pytest.mark.parametrize(
    ("expected", "called", "outcome"),
    [
        ("H66", "N", Outcome.ANCESTOR),  # the file puts N under H
        ("N", "H", Outcome.DESCENDANT),  # the file puts H above N
        ("H2a", "L3", Outcome.ANCESTOR),
        ("L0", "L123", Outcome.OTHER),  # siblings under the true root
        ("L0", "mt-MRCA", Outcome.ANCESTOR),
        ("L123", "mt-MRCA", Outcome.ANCESTOR),
        ("mt-MRCA", "H66", Outcome.DESCENDANT),
        ("L3", "L0", Outcome.OTHER),
        ("H66", "H2a", Outcome.OTHER),
        ("H66", "H", Outcome.ANCESTOR),
        ("H", "H", Outcome.EXACT),
    ],
)
def test_an_rcrs_rooted_tree_is_scored_from_the_true_root(
    expected: str, called: str, outcome: Outcome
) -> None:
    assert score_call(_rcrs_style_tree(), expected, called, root="mt-MRCA") is outcome


def test_a_tree_is_scored_from_its_mt_mrca_node() -> None:
    assert scoring_root(_rcrs_style_tree()) == "mt-MRCA"


def test_either_spelling_of_the_mrca_node_is_found() -> None:
    tree = _tree()
    mrca = PhyloNode("mtMRCA", parent=tree.root)
    tree.nodes["mtMRCA"] = mrca
    assert scoring_root(tree) == "mtMRCA"
    assert scoring_root(_tree()) is None  # no mt-MRCA node: the file's root


def test_each_outcome_is_also_a_share_of_every_expected_sample() -> None:
    """A rate over n hides samples left out of n; the share over all expected does not."""
    outcomes = [Outcome.EXACT] * 3 + [Outcome.NO_CALL] + [Outcome.EXPECTED_NOT_IN_TREE] * 4
    summary = summarise(outcomes)
    assert summary["expected_total"] == 8
    assert summary["outcomes"]["exact"]["rate"] == pytest.approx(0.75)
    assert summary["outcomes"]["exact"]["share_of_expected"] == pytest.approx(3 / 8)
    low, high = summary["outcomes"]["exact"]["share_of_expected_wilson_95"]
    assert low < 3 / 8 < high


def test_a_blank_expected_haplogroup_is_counted_apart() -> None:
    assert score_call(_tree(), "", "H") is Outcome.EXPECTED_BLANK
    assert score_call(_tree(), "  ", None) is Outcome.EXPECTED_BLANK
    summary = summarise([Outcome.EXPECTED_BLANK, Outcome.EXACT])
    assert summary["n"] == 1
    assert summary["expected_blank"] == 1
    assert summary["expected_not_in_tree"] == 0
