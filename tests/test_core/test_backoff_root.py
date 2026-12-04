"""Reaching the root gives the same answer on both bundled trees (TASKS.md A1, A26).

The root (mt-MRCA on the rCRS tree, mtMRCA on the RSRS tree) is the node whose states are
the RSRS's. Its branch, for the back-off, is its difference from rCRS: the RSRS state at 49
positions. That set is the same on both trees, so the same evidence gives the same outcome.

The root is every sample's ancestor, so reporting it was never wrong, only uninformative,
and it was what a sample with no evidence below it got. By the owner's decision (A26) it
is reported only when positively supported: each branch just below it (L0 and
L1'2'3'4'5'6) has two sites observed in the root's state, at sites the branch's
descendants keep, and none observed in the branch's own. A sample showing the root states
and too little on those branches is NA (NO_SUPPORTED_NODE), and its JSON still says where
the back-off stopped.
"""

from __future__ import annotations

import random
import warnings
from functools import lru_cache

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.backoff import (
    MAX_ROOT_DIFFERENCES,
    MIN_ROOT_ANCESTRAL_SITES,
    ROOT_TOO_DISTANT,
    _base_at,
    _rsrs_states,
    branch_states,
    kept_root_child_states,
    phylogenetic_parents,
    root_difference_limit,
)
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.reported import ROOT_PARTLY_SHOWN
from evehap.core.roots import rcrs_sequence
from evehap.output.result import QC_WARNINGS
from tests.truth.haplotype import all_haplotypes

ROOTS = {"rcrs": "mt-MRCA", "rsrs": "mtMRCA"}
TRANSITIONS = {"A": "G", "G": "A", "C": "T", "T": "C"}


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
def test_a_sample_showing_only_the_root_states_is_not_the_root(tree_type):
    """The root's states (its differences from rCRS) show L1'2'3'4'5'6 in the root's state
    at its kept sites, but L0 only at 263G, which a third of L0's descendants carry
    again: nothing shows the sample is not on L0."""
    result = _classifier(tree_type).classify(_observed(_rsrs_states()))
    assert (result.haplogroup, result.backed_off_to) == ("NA", ROOTS[tree_type])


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


#: The sites of each branch just below the root that its descendants keep (at least
#: MIN_KEPT_SHARE of them), on both trees. 263 (L0), 12720 (L0), 146, 182 and 11914
#: (L1'2'3'4'5'6) are back in the root's state in 6-97% of the branch's descendants.
KEPT_POSITIONS = {
    "L0": {1048, 3516, 5442, 6185, 9042, 9347, 10589, 12007},
    "L1'2'3'4'5'6": {4312, 10664, 10915, 13276, 16230},
}


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_only_sites_the_descendants_keep_can_confirm_the_root(tree_type):
    classifier = _classifier(tree_type)
    tree, scorer = classifier.phylotree, classifier._scorer
    parents = phylogenetic_parents(tree, scorer.expected_states)
    kept = kept_root_child_states(tree, parents, ROOTS[tree_type], scorer.expected_states)
    shown = {name: {p for p, _ in states} for name, states in kept.items() if states}
    assert shown == KEPT_POSITIONS


def _root_side(tree_type: str, per_child: dict) -> set:
    """The root's states, with each child branch shown in the root's state only at the
    positions given for it."""
    every = {p for p, _ in _child_sites_in_root_state(tree_type)}
    states = {(p, b) for p, b in _rsrs_states() if p not in every}
    for child, positions in per_child.items():
        sites = _child_sites_in_root_state(tree_type, {child})
        states |= {(p, b) for p, b in sites if p in positions}
    return states


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("shown", [1, 2])
def test_two_kept_sites_per_child_branch_confirm_the_root(tree_type, shown):
    """The least evidence on each side is MIN_ROOT_ANCESTRAL_SITES (2) kept sites."""
    assert MIN_ROOT_ANCESTRAL_SITES == 2
    per_child = {child: sorted(KEPT_POSITIONS[child])[:shown] for child in KEPT_POSITIONS}
    result = _classifier(tree_type).classify(_observed(_root_side(tree_type, per_child)))
    if shown == 2:
        assert result.haplogroup == ROOTS[tree_type]
    else:
        assert (result.haplogroup, result.backed_off_to) == ("NA", ROOTS[tree_type])


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_sites_the_descendants_revert_do_not_confirm_the_root(tree_type):
    """L1'2'3'4'5'6 shown in the root's state only at 146, 182 and 11914, where most of
    the samples below it are back in the root's state (review-j F1: an H2a1 sample
    masked except 182 was the root, "high"); L0 at all its kept sites."""
    per_child = {"L0": KEPT_POSITIONS["L0"], "L1'2'3'4'5'6": {146, 182, 11914}}
    result = _classifier(tree_type).classify(_observed(_root_side(tree_type, per_child)))
    assert (result.haplogroup, result.backed_off_to) == ("NA", ROOTS[tree_type])


#: review-j's probe (rootfind.py, seed 7): 60 random tree positions of D1g4, in D1g4's
#: state. It rested the root on 1048C (L0) and 11914A (L1'2'3'4'5'6, back in the root's
#: state on D1g4's lineage) and was called mt-MRCA on the rCRS tree.
D1G4_PROBE = (
    (103, "G"), (200, "A"), (215, "A"), (241, "A"), (437, "C"), (574, "A"), (1048, "C"),
    (1656, "A"), (1699, "C"), (1733, "C"), (1766, "T"), (3084, "A"), (3564, "A"),
    (3820, "C"), (4234, "A"), (4928, "T"), (5130, "T"), (5492, "T"), (5509, "T"),
    (5586, "C"), (6092, "T"), (6345, "T"), (6383, "G"), (6425, "T"), (6515, "T"),
    (6723, "G"), (6975, "T"), (7112, "C"), (7675, "C"), (8386, "C"), (8628, "C"),
    (8645, "A"), (9301, "C"), (9754, "A"), (9770, "T"), (9779, "C"), (10071, "T"),
    (11248, "A"), (11854, "T"), (11914, "A"), (12061, "C"), (12151, "A"), (12403, "C"),
    (12406, "G"), (13661, "A"), (13855, "C"), (14209, "A"), (14530, "T"), (14750, "A"),
    (14819, "T"), (14914, "A"), (14971, "T"), (15304, "C"), (15326, "G"), (15469, "A"),
    (15487, "A"), (15530, "T"), (15638, "A"), (16216, "A"), (16320, "C"),
)  # fmt: skip


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_sparse_d1g4_sample_is_not_the_root(tree_type):
    result = _classifier(tree_type).classify(_observed(D1G4_PROBE))
    assert result.haplogroup != ROOTS[tree_type]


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


def _full(sequence: str) -> AlleleProfile:
    return _observed({(i + 1, base) for i, base in enumerate(sequence)})


def _rsrs_with_changes(tree_type: str, count: int, seed: int = 1) -> AlleleProfile:
    """The full RSRS with ``count`` transitions at random positions off the branches just
    below the root (review-j: an outgroup-like sequence was accepted as the root)."""
    rsrs = all_haplotypes(tree_type)[ROOTS[tree_type]].sequence()
    child_sites = {p for p, _ in _child_sites_in_root_state(tree_type)}
    candidates = [
        p for p in range(1, len(rsrs) + 1) if p not in child_sites and rsrs[p - 1] in TRANSITIONS
    ]
    changed = set(random.Random(seed).sample(candidates, count))
    return _full("".join(TRANSITIONS[b] if i + 1 in changed else b for i, b in enumerate(rsrs)))


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("count", [0, 5, 20, MAX_ROOT_DIFFERENCES])
def test_the_rsrs_with_few_private_changes_is_the_root(tree_type, count):
    result = _classifier(tree_type).classify(_rsrs_with_changes(tree_type, count))
    assert result.haplogroup == ROOTS[tree_type]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("count", [MAX_ROOT_DIFFERENCES + 1, 50, 100, 400])
def test_a_sequence_further_from_the_root_than_any_branch_is_not_the_root(tree_type, count):
    """More differences than the longest branch of the tree changes: an outgroup-like
    sequence, NA with a warning that says so (it was the root, "medium" or "low")."""
    result = _classifier(tree_type).classify(_rsrs_with_changes(tree_type, count))
    assert (result.haplogroup, result.backed_off_to) == ("NA", ROOTS[tree_type])
    assert ROOT_TOO_DISTANT in result.warnings
    assert "NO_SUPPORTED_NODE" not in result.warnings


def _rsrs_half_shown(tree_type: str, count: int) -> AlleleProfile:
    """The RSRS with ``count`` transitions at even positions off the branches just below
    the root, every odd position hidden except the root's own states and the sites of
    those branches: about half the genome shown, every change among it (TASKS.md A32)."""
    rsrs = all_haplotypes(tree_type)[ROOTS[tree_type]].sequence()
    always = {p for p, _ in _child_sites_in_root_state(tree_type)} | {p for p, _ in _rsrs_states()}
    candidates = [
        p for p in range(2, len(rsrs) + 1, 2) if p not in always and rsrs[p - 1] in TRANSITIONS
    ]
    changed = set(random.Random(1).sample(candidates, count))
    return _observed(
        {
            (p, TRANSITIONS[rsrs[p - 1]] if p in changed else rsrs[p - 1])
            for p in range(1, len(rsrs) + 1)
            if p % 2 == 0 or p in always
        }
    )


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("count", [18, 20])
def test_the_difference_limit_scales_with_the_share_shown(tree_type, count):
    """Half the genome shown, 18 or 20 changes among it: as far from the root per base
    shown as 36 or 40 changes in a full sequence, so NA, though both are under
    MAX_ROOT_DIFFERENCES."""
    profile = _rsrs_half_shown(tree_type, count)
    assert 0.5 <= profile.coverage_fraction() < 0.51
    result = _classifier(tree_type).classify(profile)
    assert (result.haplogroup, result.backed_off_to) == ("NA", ROOTS[tree_type])
    assert ROOT_TOO_DISTANT in result.warnings


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_root_at_the_scaled_limit_is_the_root(tree_type):
    """As many changes as MAX_ROOT_DIFFERENCES times the share shown, to the nearest
    whole site (16.5-16.8 at about half: 17): still the root."""
    profile = _rsrs_half_shown(tree_type, 17)
    assert 16.5 <= MAX_ROOT_DIFFERENCES * profile.coverage_fraction() < 17
    result = _classifier(tree_type).classify(profile)
    assert result.haplogroup == ROOTS[tree_type]


@pytest.mark.parametrize(
    "shown, limit",
    [(1.0, 33), (16568 / 16569, 33), (0.75, 25), (0.5, 17), (0.25, 8), (1 / 66, 1), (0.0, 0)],
)
def test_the_root_difference_limit_is_rounded_to_the_nearest_site(shown, limit):
    assert MAX_ROOT_DIFFERENCES == 33
    assert root_difference_limit(shown) == limit


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_full_sequence_at_the_limit_is_the_root(tree_type):
    """A full sequence has no call at 3107 (rCRS's placeholder N), so it shows 16,568 of
    16,569 positions: the limit, rounded to a whole site, is still MAX_ROOT_DIFFERENCES
    (review-l: the RSRS + 33 FASTA must stay the root)."""
    full = _rsrs_with_changes(tree_type, MAX_ROOT_DIFFERENCES)
    profile = _observed(
        {(p, obs.major_allele) for p, obs in full.observations.items() if p != 3107}
    )
    assert profile.coverage_fraction() == 16568 / 16569
    result = _classifier(tree_type).classify(profile)
    assert result.haplogroup == ROOTS[tree_type]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_full_rsrs_is_the_root_with_high_quality(tree_type):
    rsrs = all_haplotypes(tree_type)[ROOTS[tree_type]].sequence()
    result = _classifier(tree_type).classify(_full(rsrs))
    assert (result.haplogroup, result.quality) == (ROOTS[tree_type], "high")
    assert ROOT_PARTLY_SHOWN not in result.warnings


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_root_shown_at_only_some_kept_sites_is_not_high(tree_type):
    """The full RSRS with three of L0's kept sites unobserved: still the root, but
    confirmed by fewer sites than it can be, so capped as a backed-off call is."""
    rsrs = all_haplotypes(tree_type)[ROOTS[tree_type]].sequence()
    hidden = set(sorted(KEPT_POSITIONS["L0"])[:3])
    profile = _observed({(i + 1, b) for i, b in enumerate(rsrs) if i + 1 not in hidden})
    result = _classifier(tree_type).classify(profile)
    assert result.haplogroup == ROOTS[tree_type]
    assert result.quality == "medium"
    assert result.confidence < 0.9
    # The cap is explained, in every format, by its own warning
    assert ROOT_PARTLY_SHOWN in result.warnings
    assert "BACKED_OFF" not in result.warnings
    assert ROOT_PARTLY_SHOWN in QC_WARNINGS
