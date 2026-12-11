"""Which sites can confirm the root, and why MIN_KEPT_SHARE is 0.95 (TASKS.md A26).

A site of a branch just below the root counts towards confirming the root only if at least
MIN_KEPT_SHARE of the branch's descendants keep its state (``kept_branch_states``). On the
bundled trees the shares fall in two groups with a gap between 0.94 and 0.97, and 0.95
was chosen inside it (see the constant's comment). The shares come from the trees, so a
tree update can move a site across the threshold without any code changing: the first
tests below pin, per bundled tree, every count, and fail with a message saying what to
re-derive. The last two pin the rule itself on a small synthetic tree.
"""

from __future__ import annotations

from fractions import Fraction
from types import SimpleNamespace

import pytest

from evehap.core.backoff import (
    MIN_KEPT_SHARE,
    branch_keeping,
    kept_branch_states,
    phylogenetic_parents,
)
from evehap.core.roots import rcrs_sequence
from tests.test_core.test_backoff_root import ROOTS, _classifier

#: Per tree and branch just below the root: state -> (descendants keeping it, descendants)
PINNED = {
    "rcrs": {
        "L0": {
            (263, "G"): (130, 188), (1048, "T"): (188, 188), (3516, "A"): (188, 188),
            (5442, "C"): (188, 188), (6185, "C"): (188, 188), (9042, "T"): (188, 188),
            (9347, "G"): (182, 188), (10589, "A"): (188, 188), (12007, "A"): (188, 188),
            (12720, "G"): (177, 188),
        },
        "L1'2'3'4'5'6": {
            (146, "C"): (5319, 6190), (182, "T"): (239, 6190), (4312, "T"): (6190, 6190),
            (10664, "T"): (6190, 6190), (10915, "C"): (6150, 6190), (11914, "A"): (5751, 6190),
            (13276, "G"): (6190, 6190), (16230, "G"): (6182, 6190),
        },
    },
    "rsrs": {
        # The RSRS tree's written top node, below its root, changes nothing
        "root": {},
        "L0": {
            (263, "G"): (108, 156), (1048, "T"): (156, 156), (3516, "A"): (156, 156),
            (5442, "C"): (156, 156), (6185, "C"): (156, 156), (9042, "T"): (156, 156),
            (9347, "G"): (151, 156), (10589, "A"): (156, 156), (12007, "A"): (156, 156),
            (12720, "G"): (146, 156),
        },
        "L1'2'3'4'5'6": {
            (146, "C"): (4609, 5276), (182, "T"): (176, 5276), (4312, "T"): (5276, 5276),
            (10664, "T"): (5276, 5276), (10915, "C"): (5242, 5276), (11914, "A"): (4946, 5276),
            (13276, "G"): (5276, 5276), (16230, "G"): (5271, 5276),
        },
    },
}  # fmt: skip

#: How far, in descendants, every share must be from MIN_KEPT_SHARE: one, so that one more
#: or one fewer descendant keeping a state cannot move it across. The closest today are
#: 12720 on L0 (rCRS tree 177 of 188, 1.6 descendants below 0.95; RSRS tree 146 of 156,
#: 2.2 below) and 9347 on L0 (RSRS tree 151 of 156, 2.8 above).
MIN_DESCENDANTS_FROM_THRESHOLD = 1

RE_DERIVE = (
    "The bundled {tree} tree's root-confirming sites changed. Re-derive MIN_KEPT_SHARE "
    "(evehap/core/backoff.py): list every share below, find the gap the threshold sits "
    "in, re-run the measurements its comment cites (false roots on random probes, nodes "
    "one reversion from a false root, the RSRS N-masked), then update PINNED here."
)


def _counts(tree_type: str) -> dict:
    classifier = _classifier(tree_type)
    tree, expected = classifier.phylotree, classifier._scorer.expected_states
    parents = phylogenetic_parents(tree, expected)
    return {
        name: dict(branch_keeping(tree, parents, name, expected))
        for name, parent in parents.items()
        if parent == ROOTS[tree_type]
    }


def _shares(counts: dict) -> str:
    return "; ".join(
        f"{name} {pos}{key} {kept}/{total} = {kept / total:.4f}"
        for name, states in counts.items()
        for (pos, key), value in states.items()
        if value is not None
        for kept, total in [value]
    )


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_counts_behind_the_root_confirming_sites_are_pinned(tree_type):
    counts = _counts(tree_type)
    message = RE_DERIVE.format(tree=tree_type) + " Shares now: " + _shares(counts)
    assert counts == PINNED[tree_type], message


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_no_share_sits_within_a_descendant_of_the_threshold(tree_type):
    near = {
        (name, state): f"{kept}/{total}"
        for name, states in PINNED[tree_type].items()
        for state, (kept, total) in states.items()
        if abs(kept - MIN_KEPT_SHARE * total) < MIN_DESCENDANTS_FROM_THRESHOLD
    }
    assert not near, RE_DERIVE.format(tree=tree_type) + f" Near {MIN_KEPT_SHARE}: {near}"


def _synthetic(below_root: set, leaves: list, hotspots=()) -> tuple:
    """A tree R -> C -> leaves, as ``kept_branch_states`` reads one: C's states and each
    leaf's are given; R has none."""
    names = ["R", "C", *(f"leaf{i}" for i in range(len(leaves)))]
    states = {"R": set(), "C": set(below_root), **{f"leaf{i}": s for i, s in enumerate(leaves)}}
    nodes = {name: SimpleNamespace(haplogroup=name) for name in names}
    parents = {"R": None, "C": "R", **{f"leaf{i}": "C" for i in range(len(leaves))}}
    tree = SimpleNamespace(nodes=nodes, hotspot_polys=tuple(hotspots))
    return tree, parents, lambda node: states[node.haplogroup]


def test_a_share_exactly_at_the_threshold_is_kept():
    """MIN_KEPT_SHARE of the descendants keep the state, exactly: it is kept (``>=``)."""
    share = Fraction(MIN_KEPT_SHARE).limit_denominator(1000)
    assert float(share) == MIN_KEPT_SHARE
    rcrs = rcrs_sequence()
    state = (100, "G" if rcrs[99] != "G" else "A")
    leaves = [{state}] * share.numerator + [set()] * (share.denominator - share.numerator)
    tree, parents, expected = _synthetic({state}, leaves)
    assert kept_branch_states(tree, parents, "C", expected) == frozenset({state})
    # One descendant fewer keeping it: below the threshold, not kept
    leaves = [{state}] * (share.numerator - 1) + [set()] * (share.denominator - share.numerator + 1)
    tree, parents, expected = _synthetic({state}, leaves)
    assert kept_branch_states(tree, parents, "C", expected) == frozenset()


def test_a_hotspot_state_just_below_the_root_is_never_kept():
    """16519C, on Haplogrep's hotspot list, kept by every descendant: still not kept,
    since hotspot polys are left out of every sample (TASKS.md A20)."""
    hotspot, other = (16519, "C"), (100, "G" if rcrs_sequence()[99] != "G" else "A")
    assert rcrs_sequence()[16518] != "C"
    leaves = [{hotspot, other}] * 5
    tree, parents, expected = _synthetic({hotspot, other}, leaves, hotspots=("16519C",))
    assert kept_branch_states(tree, parents, "C", expected) == frozenset({other})


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_rooting_carries_its_kept_sites(tree_type: str) -> None:
    """The parents and the kept sites are built together (``Rooting``), so a classifier
    cannot hold parents without kept sites, which would never confirm the root."""
    from evehap.core.backoff import Rooting, kept_root_child_states, root_tree

    classifier = _classifier(tree_type)
    tree, expected = classifier.phylotree, classifier._scorer.expected_states
    rooting = root_tree(tree, expected)
    root = ROOTS[tree_type]
    assert rooting.parents == phylogenetic_parents(tree, expected)
    assert rooting.kept == kept_root_child_states(tree, rooting.parents, root, expected)
    assert not rooting.root_assumed
    with pytest.raises(TypeError):
        # Wrong on purpose: checks the TypeError
        Rooting(parents=rooting.parents)  # type: ignore[call-arg]
    assert not hasattr(classifier, "_kept")
    assert not hasattr(classifier, "_parents")
