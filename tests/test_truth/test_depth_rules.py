"""The candidate back-off rules of ``tests.truth.simulation.depth_rules``: measurement
only. ``current`` is eveHap's rule (on complete input by count, and A30 only for a sample
no nearer the start node than the reference, since TASKS.md A42) and ``before`` the rule
before that; ``E`` was eveHap's on complete input at 1bb03c2 and ``EHC`` is now; the
others were never eveHap's.

The branch tests are hand-worked on literal outcomes (whether the sample is on the branch
at a site, whether weakly, the change). The walks run on the bundled rCRS tree, on a
node's own sequence with one of the tree's states put back to rCRS's base; the expected
node of each rule is read from the tree's branches and its weights file by hand (see each
test).
"""

from __future__ import annotations

import warnings
from functools import cache

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.backoff import root_tree
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.output.result import NO_CALL
from evehap.resources import PHYLOTREE_DIR
from tests.truth.haplotype import all_haplotypes
from tests.truth.simulation import depth_rules
from tests.truth.simulation.depth_rules import (
    MIN_COMPLETE_COVERAGE,
    MIN_COMPLETE_READ_DEPTH,
    RULES,
    count_supported,
    current_supported,
    is_complete,
    standing_supported,
    weight_supported,
)

FOR_A = (True, False, (100, "A"))
FOR_B = (True, False, (200, "C"))
FOR_C = (True, False, (300, "G"))
WEAK_FOR = (True, True, (400, "T"))
AGAINST = (False, False, (500, "T"))
AGAINST_2 = (False, False, (600, "T"))
WEAK_AGAINST = (False, True, (700, "A"))
UNSEEN = (None, False, (800, "C"))
WEIGHTS = {(100, "A"): 2.0, (200, "C"): 3.0, (300, "G"): 10.0, (400, "T"): 10.0}
AGAINST_WEIGHTS = {(500, "T"): 5.0, (600, "T"): 1.0, (700, "A"): 10.0}


def _weight(change):
    return (WEIGHTS | AGAINST_WEIGHTS)[change]


def test_the_candidates_are_named_as_the_task_names_them():
    assert tuple(RULES) == (
        "current",
        "before",
        "A",
        "B",
        "C",
        "D",
        "E",
        "H",
        "EH",
        "EHN",
        "EHC",
        "EHCS",
        "EHCA",
        "EHCW",
        "EHCAW",
        "EHCW5",
        "EHCW20",
        "EHCWw",
        "EHCWR",
        "EHCAR",
    )


@pytest.mark.parametrize(
    "name, branch, a30",
    [
        ("current", "current", "current"),
        ("before", "standing", "now"),
        ("A", "any", "off"),
        ("B", "weight", "off"),
        ("C", "weight", "waived"),
        ("D", "weight", "now"),
        ("E", "count", "now"),
        ("H", "standing", "off"),
        ("EH", "count", "off"),
        ("EHN", "count", "beside_reference"),
        ("EHC", "count", "nearer_reference"),
        ("EHCS", "count", "nearer_reference"),
        ("EHCA", "count", "nearer_reference"),
        ("EHCW", "count", "nearer_reference_or_unstable"),
        ("EHCAW", "count", "nearer_reference_or_unstable_and_outnumbered"),
        ("EHCW5", "count", "nearer_reference_or_unstable_at_5"),
        ("EHCW20", "count", "nearer_reference_or_unstable_at_20"),
        ("EHCWw", "count", "nearer_reference_or_light"),
        ("EHCWR", "count", "nearer_reference_or_commoner"),
        ("EHCAR", "count", "nearer_reference_or_commoner_and_outnumbered"),
    ],
)
def test_each_candidate_pairs_a_branch_test_with_a_reading_of_a30(name, branch, a30):
    assert (RULES[name].branch, RULES[name].a30) == (branch, a30)


@pytest.mark.parametrize(
    "name, stretch",
    [
        ("current", "current"),
        ("before", "none"),
        ("E", "none"),
        ("EH", "none"),
        ("EHC", "none"),
        ("EHCS", "supported"),
        ("EHCA", "a30"),
        ("EHCW", "none"),
        ("EHCAW", "none"),
    ],
)
def test_each_candidate_names_the_stretch_it_sums(name, stretch):
    assert RULES[name].stretch == stretch


def test_weight_rule_refuses_a_branch_whose_support_weighs_no_more_than_the_conflict():
    # 2 + 3 for, 5 against: equal weight is not more
    assert not weight_supported([FOR_A, FOR_B, AGAINST], _weight)


def test_weight_rule_accepts_a_branch_whose_support_outweighs_the_conflict():
    # 10 for, 5 against
    assert weight_supported([FOR_C, AGAINST], _weight)


def test_weight_rule_sums_every_site_against():
    # 2 + 3 for, 5 + 1 against
    assert not weight_supported([FOR_A, FOR_B, AGAINST, AGAINST_2], _weight)


def test_weight_rule_accepts_any_support_with_nothing_against():
    assert weight_supported([FOR_A, UNSEEN], _weight)


def test_weight_rule_refuses_a_branch_with_no_support():
    assert not weight_supported([UNSEEN], _weight)


def test_weight_rule_does_not_count_weak_support():
    # weak 10 for is not counted: nothing strong is left
    assert not weight_supported([WEAK_FOR, AGAINST], _weight)


def test_weight_rule_reads_a_weak_conflict_as_unobserved():
    # 2 for; the 10 against is weak
    assert weight_supported([FOR_A, WEAK_AGAINST], _weight)


def test_count_rule_accepts_more_sites_for_than_against():
    assert count_supported([FOR_A, FOR_B, AGAINST])


def test_count_rule_refuses_as_many_against_as_for():
    assert not count_supported([FOR_A, AGAINST])


def test_count_rule_refuses_a_branch_with_no_support():
    assert not count_supported([UNSEEN])


def test_count_rule_does_not_count_weak_support():
    assert not count_supported([FOR_A, WEAK_FOR, AGAINST, AGAINST_2])


@pytest.mark.parametrize(
    "outcomes, supported",
    [
        ([FOR_A], True),
        ([FOR_A, FOR_B, AGAINST], False),
        ([FOR_A, FOR_B, FOR_C, AGAINST], True),
        ([FOR_A, FOR_B, FOR_C, AGAINST, AGAINST_2], False),
        ([WEAK_FOR], False),
        ([UNSEEN], False),
    ],
)
def test_standing_rule_is_one_conflict_tolerated_with_three_for(outcomes, supported):
    """TOLERATED_CONFLICTS = 1 and MIN_SUPPORT_WITH_CONFLICT = 3 (``BranchEvidence``)."""
    assert standing_supported(outcomes) is supported


def test_non_read_input_showing_the_whole_genome_is_complete():
    assert is_complete(reads=False, coverage=1.0, depth=None)


def test_non_read_input_at_the_coverage_floor_is_complete():
    assert is_complete(reads=False, coverage=MIN_COMPLETE_COVERAGE, depth=None)


def test_non_read_input_under_the_coverage_floor_is_not_complete():
    assert not is_complete(reads=False, coverage=MIN_COMPLETE_COVERAGE - 0.001, depth=None)


def test_reads_at_the_depth_floor_are_complete():
    assert is_complete(reads=True, coverage=1.0, depth=MIN_COMPLETE_READ_DEPTH)


def test_reads_under_the_depth_floor_are_not_complete():
    assert not is_complete(reads=True, coverage=1.0, depth=MIN_COMPLETE_READ_DEPTH - 0.1)


def test_reads_without_a_depth_are_not_complete():
    assert not is_complete(reads=True, coverage=1.0, depth=None)


def test_deep_reads_under_the_coverage_floor_are_not_complete():
    assert not is_complete(reads=True, coverage=0.5, depth=100.0)


def test_the_floors_are_the_stated_ones():
    assert (MIN_COMPLETE_COVERAGE, MIN_COMPLETE_READ_DEPTH) == (0.99, 15.0)


# The walks, on the rCRS tree


#: Haplogrep's weights file for the rsrs tree, which scored it when the candidates were
#: compared (TASKS.md A42); the tree is now scored with another (A44)
HAPLOGREP_RSRS_WEIGHTS = str(PHYLOTREE_DIR / "weights-rsrs.txt")


@cache
def _classifier(tree_type: str = "rcrs", weights: str | None = None) -> Classifier:
    config = TREE_TYPES[tree_type]
    weights = weights or str(config["weights"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = Phylotree.load(str(config["tree"]), weights)
    return Classifier(tree, reference=rcrs_sequence(), weights_path=weights)


def _whole(
    node: str, changes: dict[int, str], depth: int | None = None, tree_type: str = "rcrs"
) -> AlleleProfile:
    """Every position of ``node``'s sequence, with ``changes``: as a FASTA shows it, or as
    reads at ``depth``."""
    rcrs = rcrs_sequence()
    haplotype = all_haplotypes(tree_type)[node]
    bases = dict(haplotype.substitutions) | dict.fromkeys(haplotype.deletions, DELETED)
    source = "FASTA" if depth is None else "BAM"
    profile = AlleleProfile(sample_id="s", source_format=source)
    for pos in range(1, len(rcrs) + 1):
        base = changes.get(pos, bases.get(pos, rcrs[pos - 1]))
        if base != "N":
            profile.add_observation(
                AlleleObservation(
                    position=pos, ref_allele=rcrs[pos - 1], alleles={base: 1.0}, depth=depth
                )
            )
    return profile


def _calls(
    node: str, changes: dict[int, str], tree_type: str = "rcrs", weights: str | None = None
) -> dict[str, str | None]:
    """Each candidate's node for ``node``'s sequence with ``changes``, scored with the
    tree type's weights file or with ``weights``."""
    classifier = _classifier(tree_type, weights)
    profile = _whole(node, changes, tree_type=tree_type)
    scorer = classifier._scorer
    scores = scorer.score_all(profile, top_n=len(classifier.phylotree.nodes))
    rooting = root_tree(classifier.phylotree, scorer.expected_states)
    shown = depth_rules.Shown.of(classifier, profile, rooting, scorer)
    out = {}
    for name, rule in RULES.items():
        placement = depth_rules.place_with(rule, shown, scores, profile)
        out[name] = placement.node.haplogroup if placement.node is not None else None
    return out


def _evehap_call(
    node: str, changes: dict[int, str], tree_type: str = "rcrs", weights: str | None = None
) -> str | None:
    profile = _whole(node, changes, tree_type=tree_type)
    result = _classifier(tree_type, weights).classify(profile)
    return None if result.haplogroup == NO_CALL else result.haplogroup


#: B2e's branch from B2 is 6119T (weight 8.2, on 3 branches of the tree) and 14049T (weight
#: 10.0, on 1): tree-rcrs.xml and weights-rcrs.txt. With 6119 back at rCRS's base there is
#: one site for B2e, weighing 10.0, and one against, weighing 8.2.
LIGHT_SITE_AGAINST = ("B2e", {6119: "C"})
#: With 14049 back at rCRS's base: 8.2 for, 10.0 against
HEAVY_SITE_AGAINST = ("B2e", {14049: "C"})
#: A5a1b's branch from A5a1 is 16160G (on 1 branch); A5a1's from A5a is 14944T (on 3). With
#: 14944 back at rCRS's base the sample is off A5a1's branch, and one stable site lies
#: below it.
ONE_SITE_BELOW_CONTRADICTED = ("A5a1b", {14944: "C"})
#: B4i1's branch from B4i is 6497C (on 3 branches) and 9329A (on 6); B4i's from B4+16261 is
#: 6302G (on 2). With 6302 back at rCRS's base two stable sites lie below the branch the
#: sample is off.
TWO_SITES_BELOW_CONTRADICTED = ("B4i1", {6302: "A"})
#: H1n6's branch from H1n is 552A, 11551G and 14221C (tree-rcrs.xml; it has no child). With
#: 14221 back at rCRS's base two sites are for H1n6 and one against: fewer than the three
#: eveHap's rule asks beside a conflict, more than the one against.
TWO_FOR_ONE_AGAINST = ("H1n6", {14221: "T"})
#: The rCRS with 5459T, D4a1g's only poly (tree-rcrs.xml): one site for D4a1g's own branch
#: and none against, below D4a1, D4a, D4, D and M, each shown entirely in rCRS's state
#: (TASKS.md A30, A40). One private variant from the reference's own haplogroup, H2a2a1.
BESIDE_THE_REFERENCE = ("H2a2a1", {5459: "T"})
SCENARIOS = (
    LIGHT_SITE_AGAINST,
    HEAVY_SITE_AGAINST,
    ONE_SITE_BELOW_CONTRADICTED,
    TWO_SITES_BELOW_CONTRADICTED,
    TWO_FOR_ONE_AGAINST,
)


def test_the_scenarios_put_rcrs_bases_back():
    rcrs = rcrs_sequence()
    put_back = {pos: base for _, changes in SCENARIOS for pos, base in changes.items()}
    assert put_back == {pos: rcrs[pos - 1] for pos in put_back}


def test_5459t_is_not_rcrs_base():
    assert rcrs_sequence()[5458] != "T"


@pytest.mark.parametrize("scenario", SCENARIOS, ids=lambda s: s[0] + str(sorted(s[1])))
def test_the_control_walks_to_evehaps_own_node(scenario):
    assert _calls(*scenario)["current"] == _evehap_call(*scenario)


@pytest.mark.parametrize(
    "rule, node",
    [
        # one for is not more than one against; before A42 one against needed three for
        ("current", "B2"),
        ("before", "B2"),
        ("A", "B2e"),
        # 10.0 for outweighs 8.2 against
        ("B", "B2e"),
        ("C", "B2e"),
        ("D", "B2e"),
        # one for is not more than one against
        ("E", "B2"),
        ("H", "B2"),
        ("EH", "B2"),
        ("EHN", "B2"),
        ("EHC", "B2"),
        ("EHCS", "B2"),
        ("EHCA", "B2"),
        ("EHCW", "B2"),
        ("EHCAW", "B2"),
    ],
)
def test_a_light_site_against_a_heavy_one_for(rule, node):
    assert _calls(*LIGHT_SITE_AGAINST)[rule] == node


@pytest.mark.parametrize(
    "rule",
    [
        *("current", "before", "B", "C", "D", "E", "H", "EH", "EHN", "EHC"),
        *("EHCS", "EHCA", "EHCW", "EHCAW"),
    ],
)
def test_a_heavy_site_against_a_light_one_for_backs_every_rule_off(rule):
    assert _calls(*HEAVY_SITE_AGAINST)[rule] == "B2"


@pytest.mark.parametrize(
    "rule, node",
    [
        # eveHap is built with EHCAW: 16160G is a stable site
        ("current", "A5a1b"),
        ("before", "A5a"),
        ("A", "A5a1b"),
        # A30 not applied: A5a1b's own branch has one site for and none against
        ("B", "A5a1b"),
        ("H", "A5a1b"),
        ("EH", "A5a1b"),
        # A5a1b is far from the reference, so A30 is not applied to it
        ("EHN", "A5a1b"),
        # and the sequence is one site from A5a1b, many from the reference
        ("EHC", "A5a1b"),
        # one for (16160G) and one against (14944T) over A5a1 and A5a1b: not more for
        ("EHCS", "A5a"),
        ("EHCA", "A5a"),
        # 16160G is on 1 branch of the tree: a stable site for, below the contradicted one
        ("EHCW", "A5a1b"),
        # outnumbered, but a stable site for lies below
        ("EHCAW", "A5a1b"),
        # 16160G is on 1 branch and its weight is 10: stable at every threshold
        ("EHCW5", "A5a1b"),
        ("EHCW20", "A5a1b"),
        ("EHCWw", "A5a1b"),
        # 16160G is on 1 branch, the site against (14944T) on 3: the site for is the rarer
        ("EHCWR", "A5a1b"),
        ("EHCAR", "A5a1b"),
        # one stable site below the contradicted branch does not waive A30
        ("C", "A5a"),
        ("D", "A5a"),
        ("E", "A5a"),
    ],
)
def test_one_site_below_a_contradicted_ancestor(rule, node):
    assert _calls(*ONE_SITE_BELOW_CONTRADICTED)[rule] == node


@pytest.mark.parametrize(
    "rule, node",
    [
        ("current", "B4i1"),
        ("before", "B4+16261"),
        ("A", "B4i1"),
        ("B", "B4i1"),
        ("H", "B4i1"),
        ("EH", "B4i1"),
        ("EHN", "B4i1"),
        ("EHC", "B4i1"),
        # two for (6497C, 9329A) and one against (6302G) over B4i and B4i1
        ("EHCS", "B4i1"),
        ("EHCA", "B4i1"),
        ("EHCW", "B4i1"),
        ("EHCAW", "B4i1"),
        # two stable sites below the contradicted branch waive A30
        ("C", "B4i1"),
        ("D", "B4+16261"),
        ("E", "B4+16261"),
    ],
)
def test_two_sites_below_a_contradicted_ancestor(rule, node):
    assert _calls(*TWO_SITES_BELOW_CONTRADICTED)[rule] == node


@pytest.mark.parametrize(
    "rule, node",
    [
        # before A42, and with the standing test, one site against needs three for
        ("before", "H1n"),
        ("H", "H1n"),
        # a whole sequence is complete input: eveHap's rule is the count test (A42)
        ("current", "H1n6"),
        ("A", "H1n6"),
        # 10.0 + 10.0 for outweighs 7.8 against (weights-rcrs.txt)
        ("B", "H1n6"),
        ("C", "H1n6"),
        ("D", "H1n6"),
        # two for are more than one against
        ("E", "H1n6"),
        ("EH", "H1n6"),
        ("EHN", "H1n6"),
        ("EHC", "H1n6"),
        # H1n's own branch is supported, so the stretch is H1n6's branch: two for, one against
        ("EHCS", "H1n6"),
        ("EHCA", "H1n6"),
        ("EHCW", "H1n6"),
        ("EHCAW", "H1n6"),
    ],
)
def test_two_sites_for_and_one_against(rule, node):
    assert _calls(*TWO_FOR_ONE_AGAINST)[rule] == node


#: The pattern of HGDP01386 (TASKS.md A42), on the RSRS tree (tree-rsrs.xml): H's branch from
#: HV is 2706A and 7028C; H3's from H is 6776C (on 3 branches of the tree); H3am's from H3
#: is ``182T!!`` (182T is on 10). H's sequence with 182T shows both of H's sites, is off
#: H3's branch and has H3am's one site: over H3 and H3am one site for and one against.
#: Haplogrep 3 calls the real sample H on both trees. On the rCRS tree H3am is not the
#: best-scoring node and the call is H under every rule.
H_WITH_182T = ("H", {182: "T"})
#: H2a3a1's branch from H2a3a is 2749G (on 1 branch of tree-rcrs.xml); H2a3a's from H2a3 is
#: 1462A, which the tree changes on 16 branches: a conflict there is not one A30 counts
#: (STABLE_CONFLICT_BRANCHES). With 1462 back at rCRS's base: one for and one against over
#: H2a3a and H2a3a1, and A30 would not have stopped the walk.
BELOW_A_RECURRENT_SITE = ("H2a3a1", {1462: "G"})


def test_182t_is_not_rcrs_base():
    assert rcrs_sequence()[181] != "T"


def test_1462g_is_rcrs_base():
    assert rcrs_sequence()[1461] == "G"


@pytest.mark.parametrize(
    "rule, node",
    [
        ("before", "H"),
        ("E", "H"),
        # A30 not applied: H3am's own branch has one site for and none against
        ("EH", "H3am"),
        ("EHC", "H3am"),
        # one for and one against over H3 and H3am
        ("EHCS", "H"),
        ("EHCA", "H"),
        # 182T is on 10 branches: no stable site for lies below H3
        ("EHCW", "H"),
        # outnumbered, and no stable site for
        ("EHCAW", "H"),
        # 182T is on 10 branches: not fewer than 5, but fewer than 20
        ("EHCW5", "H"),
        ("EHCW20", "H3am"),
        # the RSRS weights file gives 182T its highest weight, 10: by weight it is stable
        ("EHCWw", "H3am"),
        # 182T is on 10 branches, the site against (6776C) on 3: the site for is the commoner
        ("EHCWR", "H"),
        # and H3am is outnumbered below H
        ("EHCAR", "H"),
    ],
)
def test_one_recurrent_site_below_a_contradicted_ancestor_on_the_rsrs_tree(rule, node):
    """With Haplogrep's weights file, which gives 182T a weight of 10 and so makes H3am
    the best-scoring node: the weights the candidates were compared on."""
    calls = _calls(*H_WITH_182T, tree_type="rsrs", weights=HAPLOGREP_RSRS_WEIGHTS)
    assert calls[rule] == node


@pytest.mark.parametrize("rule", sorted(RULES))
def test_h_with_182t_is_h_under_every_rule_with_the_branch_count_weights(rule):
    """182T is reached on 10 branches of the RSRS tree and now weighs 6.1 (TASKS.md A44):
    H scores best outright, and no rule has a contradicted ancestor to walk below."""
    assert _calls(*H_WITH_182T, tree_type="rsrs")[rule] == "H"


@pytest.mark.parametrize(
    "rule", ["current", "before", "E", "EH", "EHC", "EHCS", "EHCA", "EHCW", "EHCAW"]
)
def test_h_with_182t_is_h_on_the_rcrs_tree_under_every_rule(rule):
    assert _calls(*H_WITH_182T)[rule] == "H"


def test_the_control_walks_to_evehaps_own_node_on_the_rsrs_tree():
    """With Haplogrep's weights file, where the walk starts at H3am and the exception
    below a contradicted ancestor decides it."""
    calls = _calls(*H_WITH_182T, tree_type="rsrs", weights=HAPLOGREP_RSRS_WEIGHTS)
    own = _evehap_call(*H_WITH_182T, tree_type="rsrs", weights=HAPLOGREP_RSRS_WEIGHTS)
    assert calls["current"] == own


def test_the_control_is_h_for_h_with_182t_with_haplogreps_rsrs_weights():
    own = _evehap_call(*H_WITH_182T, tree_type="rsrs", weights=HAPLOGREP_RSRS_WEIGHTS)
    assert own == "H"


@pytest.mark.parametrize(
    "rule, node",
    [
        # the conflict is at a recurrent state: A30 never refused H2a3a1
        ("before", "H2a3a1"),
        ("E", "H2a3a1"),
        ("EHC", "H2a3a1"),
        # one for and one against below H2a3, the last ancestor whose branch is supported
        ("EHCS", "H2a3"),
        # A30 would not have stopped the walk, so nothing is summed
        ("EHCA", "H2a3a1"),
        ("EHCW", "H2a3a1"),
        ("EHCAW", "H2a3a1"),
    ],
)
def test_one_site_below_an_ancestor_off_at_a_recurrent_site(rule, node):
    assert _calls(*BELOW_A_RECURRENT_SITE)[rule] == node


#: L1b1a4a's branch from L1b1a4 is 13194A (on 16 branches of tree-rcrs.xml), L1b1a4's from
#: L1b1a1'4 is 8790A (on 11) and L1b1a1'4's from L1b1a is 16114A (on 6). With 16114 back at
#: rCRS's base: two sites for below L1b1a and one against, neither site for at a stable
#: state. The pattern of NA20289 and NA20341, which Haplogrep 3 calls L1b1a4a.
TWO_RECURRENT_SITES_BELOW_CONTRADICTED = ("L1b1a4a", {16114: "C"})


def test_16114c_is_rcrs_base():
    assert rcrs_sequence()[16113] == "C"


@pytest.mark.parametrize(
    "rule, node",
    [
        ("before", "L1b1a"),
        ("E", "L1b1a"),
        ("EHC", "L1b1a4a"),
        # L1b1a4's own branch is supported, so only L1b1a4a's is summed: one for
        ("EHCS", "L1b1a4a"),
        # two for and one against below L1b1a
        ("EHCA", "L1b1a4a"),
        # neither 13194A nor 8790A is at a stable state
        ("EHCW", "L1b1a"),
        # not outnumbered
        ("EHCAW", "L1b1a4a"),
        # 13194A is on 16 branches and 8790A on 11: fewer than 20, not fewer than 5
        ("EHCW5", "L1b1a"),
        ("EHCW20", "L1b1a4a"),
        # their weights are 5.6 and 6.2, neither above that of a state on 10 branches
        ("EHCWw", "L1b1a"),
        # the rarer site for (8790A, 11) is commoner than the site against (16114A, 6)
        ("EHCWR", "L1b1a"),
        # but two for outnumber one against
        ("EHCAR", "L1b1a4a"),
    ],
)
def test_two_recurrent_sites_below_a_contradicted_ancestor(rule, node):
    assert _calls(*TWO_RECURRENT_SITES_BELOW_CONTRADICTED)[rule] == node


#: H1c2's branch from H1c is 12858T (on 2 branches of tree-rcrs.xml) and H1c's from H1 is
#: 477C (on 1). With 477 back at rCRS's base: one stable site for, on more branches than
#: the site against. Where ``EHCAW`` and ``EHCAR`` part.
A_STABLE_SITE_COMMONER_THAN_THE_SITE_AGAINST = ("H1c2", {477: "T"})


def test_477t_is_rcrs_base():
    assert rcrs_sequence()[476] == "T"


@pytest.mark.parametrize(
    "rule, node",
    [
        ("before", "H1"),
        ("EHC", "H1c2"),
        # one for and one against below H1
        ("EHCA", "H1"),
        # 12858T is on fewer than 10 branches
        ("EHCW", "H1c2"),
        ("EHCAW", "H1c2"),
        # 2 branches against 1
        ("EHCWR", "H1"),
        ("EHCAR", "H1"),
    ],
)
def test_a_stable_site_for_commoner_than_the_site_against(rule, node):
    assert _calls(*A_STABLE_SITE_COMMONER_THAN_THE_SITE_AGAINST)[rule] == node


def test_the_control_walks_to_evehaps_own_node_where_the_two_rules_part():
    calls = _calls(*A_STABLE_SITE_COMMONER_THAN_THE_SITE_AGAINST)
    assert calls["current"] == _evehap_call(*A_STABLE_SITE_COMMONER_THAN_THE_SITE_AGAINST)


def test_without_a30_the_reference_with_one_private_variant_is_that_variants_node():
    assert _calls(*BESIDE_THE_REFERENCE)["EH"] == "D4a1g"


def test_a30_kept_beside_the_reference_leaves_the_call_as_it_is():
    calls = _calls(*BESIDE_THE_REFERENCE)
    assert calls["EHN"] == calls["current"]


def test_the_call_beside_the_reference_is_not_d4a1g_now():
    assert _calls(*BESIDE_THE_REFERENCE)["current"] != "D4a1g"


def test_the_control_tests_input_that_is_not_complete_as_before():
    # two for and one against: by count supported, by the standing test not
    assert not current_supported([FOR_A, FOR_B, AGAINST], complete=False)


def test_the_control_tests_complete_input_by_count():
    assert current_supported([FOR_A, FOR_B, AGAINST], complete=True)


#: The rCRS with 5563A, 14106C (L0a1b2's) and two variants no node has: four private
#: variants, so not beside the reference by the count of three; no call before TASKS.md
#: A42 (``tests/test_core/test_backoff_reference_cap.py``)
FOUR_PRIVATE = ("H2a2a1", {5563: "A", 14106: "C", 3000: "C", 6003: "C"})


def _shown(scenario, depth=None):
    """What the scenario's sequence shows (as reads at ``depth`` if given)."""
    classifier = _classifier()
    node, changes = scenario
    profile = _whole(node, changes, depth=depth)
    scorer = classifier._scorer
    rooting = root_tree(classifier.phylotree, scorer.expected_states)
    return depth_rules.Shown.of(classifier, profile, rooting, scorer)


def test_the_scenario_off_an_ancestor_is_not_beside_the_reference():
    assert not _shown(ONE_SITE_BELOW_CONTRADICTED).beside_reference


def test_the_reference_with_one_private_variant_is_beside_the_reference():
    assert _shown(BESIDE_THE_REFERENCE).beside_reference


def test_the_reference_with_four_private_variants_is_not_beside_it_by_the_count():
    assert not _shown(FOUR_PRIVATE).beside_reference


@pytest.mark.parametrize(
    "a30, reading",
    [
        ("now", "now"),
        ("off", "off"),
        ("waived", "waived"),
        # a whole sequence one site from A5a1b: far from the reference by either guard
        ("beside_reference", "off"),
        ("nearer_reference", "off"),
        ("nearer_reference_or_unstable", "waived_by_one"),
        # eveHap is built with EHCAW's reading
        ("current", depth_rules.BOTH),
    ],
)
def test_the_readings_of_a30_for_a_sequence_off_one_ancestor(a30, reading):
    assert _shown(ONE_SITE_BELOW_CONTRADICTED).reading_of_a30(a30, "A5a1b") == reading


@pytest.mark.parametrize(
    "a30, reading",
    [("beside_reference", "now"), ("nearer_reference", "now"), ("current", "now")],
)
def test_the_readings_of_a30_for_the_reference_with_one_private_variant(a30, reading):
    assert _shown(BESIDE_THE_REFERENCE).reading_of_a30(a30, "D4a1g") == reading


@pytest.mark.parametrize(
    "a30, reading",
    [("beside_reference", "off"), ("nearer_reference", "now"), ("current", "now")],
)
def test_the_readings_of_a30_for_the_reference_with_four_private_variants(a30, reading):
    assert _shown(FOUR_PRIVATE).reading_of_a30(a30, "L0a1b2") == reading


def test_the_control_applies_a30_to_input_that_is_not_complete():
    # reads at depth 5 are under the depth floor
    shown = _shown(ONE_SITE_BELOW_CONTRADICTED, depth=5)
    assert shown.reading_of_a30("current", "A5a1b") == "now"


def test_the_rule_of_a30_refuses_the_node_below_the_contradicted_ancestor():
    assert _shown(ONE_SITE_BELOW_CONTRADICTED).refused_by_a30("A5a1b", "now")


def test_a30_off_refuses_nothing():
    assert not _shown(ONE_SITE_BELOW_CONTRADICTED).refused_by_a30("A5a1b", "off")


def test_an_unknown_reading_of_a30_is_an_error():
    with pytest.raises(ValueError, match="unknown reading of A30"):
        _shown(ONE_SITE_BELOW_CONTRADICTED).refused_by_a30("A5a1b", "sometimes")


def test_the_count_guard_lets_the_reference_with_four_private_variants_through():
    assert _calls(*FOUR_PRIVATE)["EHN"] == "L0a1b2"


@pytest.mark.parametrize("rule", ["current", "before", "E", "EHC", "EHCS", "EHCA", "EHCW", "EHCAW"])
def test_the_reference_with_four_private_variants_is_no_call(rule):
    assert _calls(*FOUR_PRIVATE)[rule] is None


def test_the_control_gives_evehaps_own_call_for_four_private_variants():
    assert _calls(*FOUR_PRIVATE)["current"] == _evehap_call(*FOUR_PRIVATE)


def test_the_comparison_guard_leaves_the_call_beside_the_reference_as_it_is():
    calls = _calls(*BESIDE_THE_REFERENCE)
    assert calls["EHC"] == calls["current"]


@pytest.mark.parametrize(
    "rule", ["EHCS", "EHCA", "EHCW", "EHCAW", "EHCW5", "EHCW20", "EHCWw", "EHCWR", "EHCAR"]
)
def test_the_cumulative_candidates_leave_the_call_beside_the_reference_as_it_is(rule):
    assert _calls(*BESIDE_THE_REFERENCE)[rule] == _calls(*BESIDE_THE_REFERENCE)["before"]


@pytest.mark.parametrize("rule", ["current", "EHC", "EHCS", "EHCA", "EHCW", "EHCAW"])
def test_the_roots_own_sequence_is_the_root(rule):
    """The root has no branch to sum: no stretch lies above it."""
    assert _calls("mt-MRCA", {})[rule] == "mt-MRCA"
