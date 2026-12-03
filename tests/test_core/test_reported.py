"""The numbers reported for a placed sample describe the reported node (TASKS.md G9)."""

from __future__ import annotations

import pytest

from evehap.core.backoff import BranchEvidence
from evehap.core.classifier import KulczynskiScorer
from evehap.core.reported import coverage_adjusted, lineage_evidence, lineage_score, quality
from tests.test_core.test_backoff import _tree_and_parents


@pytest.mark.parametrize(
    ("support", "conflict", "unobserved", "score"),
    [(2, 0, 9, 1.0), (3, 1, 0, 0.75), (0, 0, 5, 0.0), (0, 2, 0, 0.0)],
)
def test_lineage_score_is_the_observed_fraction_as_expected(support, conflict, unobserved, score):
    evidence = BranchEvidence(support=support, conflict=conflict, unobserved=unobserved)
    assert lineage_score(evidence) == score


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
def test_lineage_evidence_sums_the_branches_below_the_root(tree_type):
    """L3'4'6 on a sample that shows only 4104A and 10810T: each is its own branch's
    support (L3'4'6 and L2'3'4'6); the root's difference from rCRS is not counted."""
    tree, parents = _tree_and_parents(tree_type)
    shown = {4104: "A", 10810: "T"}
    evidence = lineage_evidence(
        tree,
        parents,
        "L3'4'6",
        KulczynskiScorer(tree).expected_states,
        lambda pos, key: (shown[pos] == key) if pos in shown else None,
    )
    assert (evidence.support, evidence.conflict) == (2, 0)
