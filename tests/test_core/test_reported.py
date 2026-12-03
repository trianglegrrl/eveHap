"""The numbers reported for a placed sample describe the reported node (TASKS.md G9)."""

from __future__ import annotations

import pytest

from evehap.core.backoff import BranchEvidence, Placement
from evehap.core.classifier import KulczynskiScorer
from evehap.core.profile import AlleleProfile
from evehap.core.reported import (
    backed_off_quality,
    backed_off_score,
    branch_score,
    coverage_adjusted,
    own_branch_evidence,
    placed_result,
    quality,
)
from tests.test_core.test_backoff import _tree_and_parents

NO_EVIDENCE = BranchEvidence(support=0, conflict=0, unobserved=0)


@pytest.mark.parametrize(
    ("support", "conflict", "unobserved", "score"),
    [(2, 0, 9, 1.0), (3, 1, 0, 0.75), (0, 0, 5, 0.0), (0, 2, 0, 0.0)],
)
def test_branch_score_is_the_observed_fraction_as_expected(support, conflict, unobserved, score):
    evidence = BranchEvidence(support=support, conflict=conflict, unobserved=unobserved)
    assert branch_score(evidence) == score


def test_a_backed_off_score_is_at_most_the_best_scoring_node_score():
    own = BranchEvidence(support=4, conflict=0, unobserved=0)
    assert backed_off_score(own, 0.73) == 0.73
    assert backed_off_score(BranchEvidence(3, 1, 0), 0.9) == 0.75


@pytest.mark.parametrize(
    ("support", "weak_support", "confidence", "label"),
    [
        (1, 0, 0.95, "medium"),
        (2, 1, 0.95, "medium"),
        (2, 0, 0.95, "high"),
        (1, 0, 0.5, "low"),
    ],
)
def test_a_backed_off_call_on_one_state_is_at_most_medium(support, weak_support, confidence, label):
    own = BranchEvidence(support=support, conflict=0, unobserved=0, weak_support=weak_support)
    assert backed_off_quality(confidence, own) == label


@pytest.mark.parametrize(
    ("coverage", "factor"),
    [(1.0, 1.0), (0.5, 1.0), (0.49, 0.7), (0.25, 0.7), (0.2, 0.5), (0.1, 0.5), (0.05, 0.3)],
)
def test_coverage_adjustment_is_unchanged(coverage, factor):
    assert coverage_adjusted(0.8, coverage) == pytest.approx(0.8 * factor)


def test_quality_thresholds_are_unchanged():
    assert [quality(c) for c in (0.95, 0.9, 0.8, 0.7, 0.3)] == [
        "high",
        "high",
        "medium",
        "medium",
        "low",
    ]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_own_branch_evidence_is_the_node_branch_alone(tree_type):
    """L3'4'6 on a sample that shows only 4104A and 10810T: 4104A is its own branch's
    support; 10810T is its parent L2'3'4'6's and is not counted."""
    tree, parents = _tree_and_parents(tree_type)
    shown = {4104: "A", 10810: "T"}
    evidence = own_branch_evidence(
        tree,
        parents,
        "L3'4'6",
        KulczynskiScorer(tree).expected_states,
        lambda pos, key: (shown[pos] == key) if pos in shown else None,
    )
    assert (evidence.support, evidence.conflict) == (1, 0)


@pytest.mark.parametrize(
    ("start", "best", "tied", "called", "backed_off_from"),
    [
        # A tie resolved at the tied nodes' common ancestor, without walking further
        ("H1", "H1a", ("H1a", "H1b"), "H1", "H1a"),
        # The walk went above the tied nodes' common ancestor
        ("H1", "H1a", ("H1a", "H1b"), "H", "H1"),
        # One best node, backed off from it
        ("H1a", "H1a", ("H1a",), "H", "H1a"),
    ],
)
def test_every_backed_off_call_names_where_the_back_off_started(
    start, best, tied, called, backed_off_from
):
    tree, _ = _tree_and_parents("rcrs")
    placement = Placement(node=tree.nodes[called], start=start, best=best, tied=tied)
    profile = AlleleProfile(sample_id="s", source_format="BAM")
    result = placed_result(profile, tree, placement, [(n, 0.5) for n in tied], 0.0, NO_EVIDENCE)
    assert "BACKED_OFF" in result.warnings
    assert result.backed_off_from == backed_off_from
    assert result.best_haplogroups == list(tied)
