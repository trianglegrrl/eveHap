"""The root rule with damage-like and mixed evidence on the branches just below the root
(TASKS.md A26; review-j's surviving mutants).

The sample is shown only at the sites given; the root's own states (its differences from
rCRS) are shown too, so that the root's branch is supported and the walk can stop there.
"""

from __future__ import annotations

from functools import cache

import pytest

from evehap.core.backoff import (
    _base_at,
    _rsrs_states,
    kept_root_child_states,
    phylogenetic_parents,
    place,
    root_is_confirmed,
)
from tests.test_core.test_backoff_root import (
    KEPT_POSITIONS,
    ROOTS,
    _child_sites_in_root_state,
    _classifier,
)

L0, L1 = "L0", "L1'2'3'4'5'6"
#: L1'2'3'4'5'6 adds 182T; most of its descendants carry 182C (the root's) again, so the
#: site is not kept, but a sample showing 182T is still not shown to be at the root
OWN_STATE_SITE = (182, "T")
#: Kept L1'2'3'4'5'6 sites where the root's base (T) is a C>T change from the branch's
DAMAGE_LIKE_ROOT_SITES = (4312, 10664)
#: A kept L1'2'3'4'5'6 site where the root's base is not a damage-like change
PLAIN_ROOT_SITE = 10915


@cache
def _setup(tree_type: str):
    classifier = _classifier(tree_type)
    tree, expected = classifier.phylotree, classifier._scorer.expected_states
    parents = phylogenetic_parents(tree, expected)
    root = ROOTS[tree_type]
    return tree, parents, root, expected, kept_root_child_states(tree, parents, root, expected)


def _root_base(tree_type: str, pos: int) -> str:
    tree, _, root, expected, _ = _setup(tree_type)
    return _base_at(expected(tree.nodes[root]), pos)


def _shown(tree_type: str, l1_root_sites, extra=()) -> dict:
    """The root's states away from the branches just below it, L0 in the root's state at
    its kept sites, L1'2'3'4'5'6 in the root's state at ``l1_root_sites``, and ``extra``
    (position, base) observations."""
    every = {p for p, _ in _child_sites_in_root_state(tree_type)}
    shown = {p: b for p, b in _rsrs_states() if p not in every}
    for pos in KEPT_POSITIONS[L0] | set(l1_root_sites):
        shown[pos] = _root_base(tree_type, pos)
    return {**shown, **dict(extra)}


def _carries(shown: dict):
    return lambda pos, key: (shown[pos] == key) if pos in shown else None


def _weak_at(*positions: int):
    return lambda pos, state: pos in positions


def _confirmed(tree_type: str, shown: dict, weak=None) -> bool:
    tree, parents, root, expected, kept = _setup(tree_type)
    return root_is_confirmed(tree, parents, root, expected, _carries(shown), weak, kept)


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_every_kept_site_in_the_root_state_confirms_the_root(tree_type):
    assert _confirmed(tree_type, _shown(tree_type, KEPT_POSITIONS[L1]))


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_child_site_in_its_own_state_rules_the_root_out(tree_type):
    """Even at a site that does not count towards confirming the root (182)."""
    shown = _shown(tree_type, KEPT_POSITIONS[L1], [OWN_STATE_SITE])
    assert not _confirmed(tree_type, shown)


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_weak_support_for_a_child_does_not_rule_the_root_out(tree_type):
    """182T on one damaged read is too weak to place the sample on L1'2'3'4'5'6."""
    shown = _shown(tree_type, KEPT_POSITIONS[L1], [OWN_STATE_SITE])
    assert _confirmed(tree_type, shown, _weak_at(OWN_STATE_SITE[0]))


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_damage_like_root_states_do_not_confirm_the_root(tree_type):
    """4312T and 10664T are what deamination makes of the branch's C: weak, they are not
    two sites in the root's state."""
    shown = _shown(tree_type, DAMAGE_LIKE_ROOT_SITES)
    assert _confirmed(tree_type, shown)
    assert not _confirmed(tree_type, shown, _weak_at(*DAMAGE_LIKE_ROOT_SITES))


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_mixed_child_evidence_counts_the_strong_sites(tree_type):
    """One damage-like and one other root-state site is one strong site; with a second
    strong one the root is confirmed."""
    weak = _weak_at(DAMAGE_LIKE_ROOT_SITES[0])
    assert not _confirmed(
        tree_type, _shown(tree_type, [DAMAGE_LIKE_ROOT_SITES[0], PLAIN_ROOT_SITE]), weak
    )
    both = _shown(tree_type, [*DAMAGE_LIKE_ROOT_SITES, PLAIN_ROOT_SITE])
    assert _confirmed(tree_type, both, weak)


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_back_off_applies_the_weak_test_at_the_root(tree_type):
    """``place`` hands its ``weak`` test to the root check: 182T on one damaged read leaves
    the root confirmed; read as strong it rules the root out."""
    tree, parents, root, expected, kept = _setup(tree_type)
    carries = _carries(_shown(tree_type, KEPT_POSITIONS[L1], [OWN_STATE_SITE]))
    scores = [(root, 1.0)]
    weak = _weak_at(OWN_STATE_SITE[0])
    placed = place(tree, parents, scores, expected, carries, weak, kept)
    assert placed.node is not None and placed.node.haplogroup == root
    unweak = place(tree, parents, scores, expected, carries, None, kept)
    assert (unweak.node, unweak.stopped_at) == (None, root)
