"""In ancient DNA, a damage-like state seen on one read is not enough to report a node
(TASKS.md A1).

Post-mortem deamination turns C into T (G into A on the other strand) near read ends. At
about 1x one damaged read decides the consensus base, and a node whose own branch is that
one C>T is then reported with no other evidence: on the reviewer's damaged 0.1x BAMs read
with --damage-filter, 97 of 400 calls were wrong on the rCRS tree. In input the damage
filter ran on, such a state still counts with other support on the branch, and when two or
more reads show it; in modern input (no filter) it counts as before.
"""

from __future__ import annotations

import warnings
from functools import cache

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.backoff import (
    MAX_DAMAGE_LIKE_END_DISTANCE,
    BranchEvidence,
    branch_evidence,
    damage_like_on_few_reads,
)
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import DAMAGE_FILTERED, AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import all_haplotypes

#: G1a1b's own branch is 12178T alone; the parent's state there is rCRS's C
DAMAGE_LIKE = (12178, "T")
#: G1a1's bases at 2000-2999 give the input more than the minimum of informative sites
SHOWN = range(2000, 3000)
#: G1a1's own branch, also shown (neither change is damage-like): in read input a node
#: below a branch with nothing observed needs two strong states of its own
#: (MIN_SUPPORT_BELOW_UNOBSERVED), which would decide these calls before the damage rule
PARENT = {15860: "G", 16325: "C"}


@cache
def _classifier(tree_type: str) -> Classifier:
    config = TREE_TYPES[tree_type]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = Phylotree.load(str(config["tree"]), str(config["weights"]))
    return Classifier(tree, reference=rcrs_sequence(), weights_path=str(config["weights"]))


def _profile(depth: int, ancient: bool = True, end_distance: int | None = None) -> AlleleProfile:
    """G1a1's bases at SHOWN and PARENT, and DAMAGE_LIKE's T, on ``depth`` reads; the T's
    read has it ``end_distance`` bases from its nearer end (None: not recorded)."""
    profile = AlleleProfile(sample_id="s", source_format="BAM")
    profile.metadata[DAMAGE_FILTERED] = ancient
    rcrs = rcrs_sequence()
    own = dict(all_haplotypes("rcrs")["G1a1"].substitutions)
    bases = {pos: own.get(pos, rcrs[pos - 1]) for pos in SHOWN} | PARENT
    for pos, base in sorted({**bases, DAMAGE_LIKE[0]: DAMAGE_LIKE[1]}.items()):
        damaged = pos == DAMAGE_LIKE[0]
        profile.add_observation(
            AlleleObservation(
                position=pos,
                ref_allele=rcrs[pos - 1],
                alleles={base: 1.0},
                depth=depth,
                read_end_distance=end_distance if damaged else None,
            )
        )
    return profile


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_one_read_with_a_c_to_t_does_not_place_the_sample(tree_type):
    """The sample is G1a1 apart from the damaged base: the call must be G1a1, supported by
    its own branch shown, not G1a1b."""
    result = _classifier(tree_type).classify(_profile(depth=1))
    assert result.haplogroup == "G1a1"
    assert result.backed_off_from == "G1a1b"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("end_distance", [3, MAX_DAMAGE_LIKE_END_DISTANCE - 1])
def test_one_read_with_the_c_to_t_near_a_read_end_does_not_place_the_sample(
    tree_type, end_distance
):
    """The filter masks the last DEFAULT_END_POSITIONS bases; deamination reaches further
    in, so a T a few bases inside the mask is still damage-like."""
    result = _classifier(tree_type).classify(_profile(depth=1, end_distance=end_distance))
    assert result.haplogroup != "G1a1b"
    assert result.backed_off_from == "G1a1b"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("end_distance", [MAX_DAMAGE_LIKE_END_DISTANCE, 42])
def test_one_read_with_the_c_to_t_inside_its_read_still_counts(tree_type, end_distance):
    """Deamination is rarest in a read's interior: the T on one read 42 bases from either
    end (as ERR1341839's 4104A is) is G1a1b's branch observed."""
    profile = _profile(depth=1, end_distance=end_distance)
    assert _classifier(tree_type).classify(profile).haplogroup == "G1a1b"


@pytest.mark.parametrize(
    ("end_distance", "weak"), [(0, True), (19, True), (20, False), (29, False)]
)
def test_the_damage_like_cut_off_is_20_bases_from_a_read_end(end_distance, weak):
    """Owner decision (TASKS.md A31): within 20 bases, not 10. With damage that decays over
    20 bases, 10 gave 28 wrong calls against 12 at 20 on the reviewer's sets. Literal
    distances, so a cut-off of 5, 10 or 30 fails here."""
    is_weak = damage_like_on_few_reads(_profile(depth=1, end_distance=end_distance))
    assert is_weak(DAMAGE_LIKE[0], "C") is weak


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_two_reads_with_the_c_to_t_still_count(tree_type):
    assert _classifier(tree_type).classify(_profile(depth=2)).haplogroup == "G1a1b"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_in_modern_input_one_read_still_counts(tree_type):
    """Without the damage filter the input is not ancient: one read of 12178T is G1a1b's
    branch observed, as before."""
    profile = _profile(depth=1, ancient=False)
    assert _classifier(tree_type).classify(profile).haplogroup == "G1a1b"


def test_weak_support_alone_does_not_support_a_branch():
    weak = lambda pos, state: pos == 750  # noqa: E731
    alone = branch_evidence({(750, "G")}, set(), lambda pos, key: True, weak)
    assert alone == BranchEvidence(support=1, conflict=0, unobserved=0, weak_support=1)
    assert not alone.is_supported
    with_other = branch_evidence({(750, "G"), (1438, "G")}, set(), lambda p, k: True, weak)
    assert with_other.is_supported


def test_a_weak_conflict_is_not_counted_against_a_branch():
    """The other half of the rule: a damage-like change away from the node's state, on one
    read near a read end, says no more against the branch than it would say for it."""
    weak = lambda pos, state: pos == 750  # noqa: E731
    evidence = branch_evidence({(750, "G"), (1438, "G")}, set(), lambda p, k: p != 750, weak)
    assert evidence == BranchEvidence(support=1, conflict=0, unobserved=1)
    assert evidence.is_supported


def test_weak_is_asked_from_the_parent_state_for_support_and_the_node_state_for_conflict():
    asked = []

    def weak(pos: int, state: str) -> bool:
        asked.append((pos, state))
        return False

    parent = {(4104, "G"), (9540, "C")}
    own = {(9540, "T")}  # changes 9540 C>T; drops 4104G, so 4104 goes back to rCRS's A
    branch_evidence(own, parent, lambda pos, key: pos == 9540 or None, weak)
    assert asked == [(9540, "C")]
    asked.clear()
    branch_evidence(own, parent, lambda pos, key: False, weak)
    # 9540 is not T: a conflict, asked from the node's T; 4104 does not carry the parent's
    # G: support, asked from the parent's G
    assert sorted(asked) == [(4104, "G"), (9540, "T")]


def _one_read(base: str, depth: int = 1, end_distance: int = 2) -> AlleleProfile:
    profile = AlleleProfile(sample_id="s", source_format="BAM")
    profile.metadata[DAMAGE_FILTERED] = True
    profile.add_observation(
        AlleleObservation(
            position=750,
            ref_allele="A",
            alleles={base: 1.0},
            depth=depth,
            read_end_distance=end_distance,
        )
    )
    return profile


@pytest.mark.parametrize(
    ("seen", "state", "depth", "end_distance", "weak"),
    [
        ("A", "G", 1, 2, True),  # G>A on one read near an end
        ("T", "C", 1, 2, True),  # C>T
        ("A", "C", 1, 2, False),  # not a deamination change
        ("G", "A", 1, 2, False),  # A>G is not one either
        ("A", "G", 2, 2, False),  # two reads
        ("A", "G", 1, 42, False),  # in the read's interior
    ],
)
def test_damage_like_on_few_reads_reads_the_observed_base(seen, state, depth, end_distance, weak):
    test = damage_like_on_few_reads(_one_read(seen, depth, end_distance))
    assert test(750, state) is weak


@pytest.mark.parametrize(
    ("support", "weak_support", "supported"), [(3, 0, True), (3, 1, False), (4, 1, True)]
)
def test_weak_support_does_not_count_towards_outweighing_a_conflict(
    support, weak_support, supported
):
    """One state against a branch is tolerated beside three states as expected; a damage-like
    state on one read is not one of the three."""
    evidence = BranchEvidence(support=support, conflict=1, unobserved=0, weak_support=weak_support)
    assert evidence.is_supported is supported
