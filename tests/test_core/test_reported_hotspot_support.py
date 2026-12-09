"""A call supported only at hotspot states is never "high" (TASKS.md A17, owner decision of
2026-12-07).

A twig the tree defines by a recurrent state (16311C, 16189C, 195T) scores within a few
hundredths of its parent, and full coverage leaves its confidence near 1: one wrong base at
such a site was a wrong call labelled "high" (A2an called A2+(64T)+16189T!, L3e5 called
L3e5+195T!). When every state of the called node's own branch observed as expected is one
the tree changes on HOTSPOT_BRANCHES or more branches, the call is at most "medium", and
its confidence stays below the "high" threshold.
"""

from __future__ import annotations

import pytest

from evehap.core.reported import HIGH_QUALITY_SCORE, HOTSPOT_BRANCHES
from tests.test_core.test_backoff_contradicted_ancestor import _classifier, _whole


@pytest.mark.parametrize(("tree_type", "node"), [("rcrs", "H1+16311"), ("rsrs", "A+16189!")])
def test_a_call_resting_on_a_hotspot_state_is_not_high(tree_type, node):
    """The whole sequence of the node itself: the call is right, but its own branch is
    one recurrent state (16311C on 182 branches of the rCRS tree, 16189C on more than 100
    of the RSRS tree)."""
    assert HOTSPOT_BRANCHES == 20
    result = _classifier(tree_type).classify(_whole(tree_type, node, {}))
    assert result.haplogroup == node
    assert result.quality == "medium"
    assert result.confidence < HIGH_QUALITY_SCORE


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_call_resting_on_a_stable_state_is_still_high(tree_type):
    """H3b's own branch is 2581G, changed on few branches."""
    result = _classifier(tree_type).classify(_whole(tree_type, "H3b", {}))
    assert result.haplogroup == "H3b"
    assert result.quality == "high"
