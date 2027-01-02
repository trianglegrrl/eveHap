"""On complete input a branch is supported when more sites are for it than against
(TASKS.md A42, owner decision of 2026-12-30).

Expected calls are read from the tree file (``evehap/data/phylotree/tree-rcrs.xml``; the
RSRS tree has the same two branches):

- H1n6 is a leaf below H1n; its branch is 552A, 11551G and 14221C.
- B4d2 is a leaf below B4d1'2'3; its branch is 6722A, 8379G, 8855T, 9701C and 15512C.

A sequence of the node with some of those sites back at rCRS's base still shows the rest.
With more of the branch's sites shown than not, the node is the call on complete input;
on any other input the rule of TASKS.md A1 stands (one site against needs three for).

On complete input the contradicted-ancestor rule (TASKS.md A30) is applied only to a sample
that is no nearer the node the back-off starts from than the reference sequence: one that
differs from that node's expected states at as many sites as it has variants, or more
(``nearer_reference``). The owner chose to drop the rule on complete input ("e plus
dropping", 2026-12-30) and approved a guard for samples beside the reference as a count of
at most 3 private variants ("yes, build the guard"); the count let the rCRS with four
private variants through (``test_backoff_reference_cap``), so the guard is built as this
comparison, which she accepted in its place ("yes", coord ruling R-148; TASKS.md A42). Read from the same tree files:

- A5a1b is a leaf below A5a1, its branch 16160G; A5a1's branch from A5a is 14944T, which
  the tree changes on 3 branches.
- B4i1 is a leaf below B4i, its branch 6497C and 9329A; B4i's branch from B4+16261 is
  6302G.
- D4a1g's branch is 5459T alone, below D4a1, D4a, D4, D and M.
- H2a2a1e is a leaf below H2a2a1, the reference's own haplogroup; its branch is 8182T.
  H2a2a1c's is 6632C and 16051G.
- H2a2a, H2a2a1's parent, expects 263G alone.

Haplogrep 3.3.2 gives the same three calls for the sequences off an ancestor's branch, on
both bundled trees (run on 2026-12-30, rank 1; quality on ``rcrs`` / ``rsrs``): A5a1b with
14944C is A5a1b (0.9683 / 0.9626), B4i1 with 6302A is B4i1 (0.9759 / 0.9667) and H3b with
6776T is H3b (0.9447 / 0.9676). That is concordance with Haplogrep 3, beside the tree
read by hand (``validation/results/a42/README.md``).

The expected call of the rCRS with another node's variants and private ones beside them is
the call before A42 (TASKS.md A30, A36): on the reference's lineage, or none.

A node's sequence with its parent's one site back at rCRS's base is off that parent's
branch and shows every site of the node's own.

The owner's choice of 2026-12-31 (candidate ``EHCAW`` of the depth harness, "fourth
candidate", coord ruling R-247; TASKS.md A42): on complete input a node the
contradicted-ancestor rule would refuse is still refused where both of these hold. No
site for it below the contradicted ancestor is at a state the tree changes on fewer than
10 branches (STABLE_CONFLICT_BRANCHES); and over the branches below the node at which
the walk would stop were the rule applied, the sites for are no more than those against
(``evehap.core.backoff``). It is for HGDP01386, which on the RSRS tree shows H's sites,
lacks H3's 6776C (on 3 branches) and has 182T, H3am's one site (``182T!!``; 182T is on 10
branches): one recurrent site for and one stable site against below H. Haplogrep 3 calls
it H on both trees. A5a1b off A5a1 and H3b off H3 have the same count, one for and one
against, but their site for is stable (16160G on 1 branch; 2581G on 3 of tree-rcrs.xml
and 1 of tree-rsrs.xml): they stay A5a1b and H3b, as Haplogrep 3 calls them. Read from
tree-rcrs.xml:

- L1b1a4a's branch from L1b1a4 is 13194A (on 16 branches), L1b1a4's from L1b1a1'4 is
  8790A (on 11) and L1b1a1'4's from L1b1a is 16114A (on 6). L1b1a4a's sequence with 16114
  at rCRS's base has no stable site for below L1b1a1'4, but two sites for and one against
  below L1b1a: it stays L1b1a4a (the pattern of NA20289, which Haplogrep 3 calls
  L1b1a4a).
"""

from __future__ import annotations

import warnings
from functools import cache

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.backoff import nearer_reference
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.resources import PHYLOTREE_DIR
from tests.truth.haplotype import all_haplotypes
from tests.truth.tree import load_tree

TREES = ("rcrs", "rsrs")
#: Two of H1n6's three sites shown, one (14221) at rCRS's base
H1N6_TWO_OF_THREE = {14221: "T"}
#: One of the three shown, two at rCRS's base
H1N6_ONE_OF_THREE = {11551: "A", 14221: "T"}
#: Three of B4d2's five sites shown, two (9701, 15512) at rCRS's base
B4D2_THREE_OF_FIVE = {9701: "T", 15512: "T"}
#: 200 positions, 1.2% of the genome, that hold no site of H1n6's lineage on either tree
#: (``test_the_hidden_stretch_holds_no_site_of_the_lineage``): without them a sequence
#: shows 16,368 of 16,569 positions, 0.988
HIDDEN = frozenset(range(3200, 3400))
#: 100 of them: 16,468 of 16,569 shown, 0.994
FEWER_HIDDEN = frozenset(range(3200, 3300))
#: A5a1b's sequence off A5a1's branch: 14944 at rCRS's base
A5A1B_OFF_A5A1 = {14944: "C"}
#: B4i1's sequence off B4i's branch: 6302 at rCRS's base
B4I1_OFF_B4I = {6302: "A"}
#: H3b's sequence off H3's branch: 6776 at rCRS's base (H3b's own branch is 2581G)
H3B_OFF_H3 = {6776: "T"}
#: L1b1a4a's sequence off L1b1a1'4's branch: 16114 at rCRS's base
L1B1A4A_OFF_L1B1A14 = {16114: "C"}
#: H1c2's sequence off H1c's branch: 477 at rCRS's base (H1c2's own branch is 12858T)
H1C2_OFF_H1C = {477: "T"}
#: ``D4j+16311T!``'s sequence off D4j's branch: 11696 at rCRS's base
D4J_16311_OFF_D4J = {11696: "G"}
#: H4a1a's sequence off H4a's branch: 4024 and 14582 at rCRS's base
H4A1A_OFF_H4A = {4024: "A", 14582: "A"}
#: H3am's one site, on a sequence that does not have it
H_WITH_182T = {182: "T"}
#: The rCRS with D4a1g's only site
RCRS_5459T = {5459: "T"}
#: Positions at which no node of either tree has a variant
#: (``test_the_private_positions_are_in_no_node``), each given a base that is not rCRS's
PRIVATE = {7000: "A", 7003: "C", 7004: "C", 7005: "T", 7006: "G", 7008: "A", 7009: "G"}
#: The rCRS with another node's variants: D4a1g's one, L0a1a1's, L0a1b2's (TASKS.md A36)
OF_D4A1G = {5459: "T"}
OF_L0A1A1 = {2759: "C"}
OF_L0A1B2 = {5563: "A", 14106: "C"}
#: The two variants no node has of ``test_backoff_reference_cap``
UNKNOWN_TWO = {3000: "C", 6003: "C"}
NO_CALL = "NA"
RCRS_NODE = "H2a2a1"


#: Haplogrep's weights file for the rsrs tree, which scored it when the exception below a
#: contradicted ancestor was made (TASKS.md A42); the tree's own is now another (A44), with
#: which the patterns of HGDP01386 and HG04182 no longer reach the exception
HAPLOGREP_RSRS_WEIGHTS = str(PHYLOTREE_DIR / "weights-rsrs.txt")
#: H2a5b1's sequence off H2a5b's branch: 8843 at rCRS's base
H2A5B1_OFF_H2A5B = {8843: "T"}


@cache
def _classifier(tree_type: str, weights: str | None = None) -> Classifier:
    """The tree scored with its own weights file, or with ``weights``."""
    config = TREE_TYPES[tree_type]
    weights = weights or str(config["weights"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = Phylotree.load(str(config["tree"]), weights)
    return Classifier(tree, reference=rcrs_sequence(), weights_path=weights)


def _sequence(
    tree_type: str,
    node: str,
    changes: dict[int, str],
    depth: int | None = None,
    hidden: frozenset[int] = frozenset(),
) -> AlleleProfile:
    """``node``'s sequence with ``changes``, without the positions ``hidden``: as a FASTA
    shows it, or as reads at ``depth`` at every position."""
    rcrs = rcrs_sequence()
    haplotype = all_haplotypes(tree_type)[node]
    bases = dict(haplotype.substitutions) | dict.fromkeys(haplotype.deletions, DELETED)
    source = "FASTA" if depth is None else "BAM"
    profile = AlleleProfile(sample_id="s", source_format=source)
    for pos in range(1, len(rcrs) + 1):
        base = changes.get(pos, bases.get(pos, rcrs[pos - 1]))
        if base == "N" or pos in hidden:
            continue
        profile.add_observation(
            AlleleObservation(
                position=pos, ref_allele=rcrs[pos - 1], alleles={base: 1.0}, depth=depth
            )
        )
    return profile


def _call(
    tree_type: str, node: str, changes: dict[int, str], weights: str | None = None, **how
) -> str:
    profile = _sequence(tree_type, node, changes, **how)
    return _classifier(tree_type, weights).classify(profile).haplogroup


def test_the_changes_put_rcrs_bases_back():
    rcrs = rcrs_sequence()
    put_back = H1N6_ONE_OF_THREE | B4D2_THREE_OF_FIVE
    assert put_back == {pos: rcrs[pos - 1] for pos in put_back}


@pytest.mark.parametrize("tree_type", TREES)
def test_the_hidden_stretch_holds_no_site_of_the_lineage(tree_type):
    haplotype = all_haplotypes(tree_type)["H1n6"]
    sites = {pos for pos, _ in haplotype.substitutions} | set(haplotype.deletions)
    assert not sites & HIDDEN


@pytest.mark.parametrize("tree_type", TREES)
def test_two_sites_for_a_branch_and_one_against_is_the_node(tree_type):
    assert _call(tree_type, "H1n6", H1N6_TWO_OF_THREE) == "H1n6"


@pytest.mark.parametrize("tree_type", TREES)
def test_three_sites_for_a_branch_and_two_against_is_the_node(tree_type):
    assert _call(tree_type, "B4d2", B4D2_THREE_OF_FIVE) == "B4d2"


@pytest.mark.parametrize("tree_type", TREES)
def test_one_site_for_a_branch_and_two_against_is_still_the_parent(tree_type):
    assert _call(tree_type, "H1n6", H1N6_ONE_OF_THREE) == "H1n"


@pytest.mark.parametrize("tree_type", TREES)
def test_deep_reads_of_the_whole_genome_are_complete_input(tree_type):
    assert _call(tree_type, "H1n6", H1N6_TWO_OF_THREE, depth=30) == "H1n6"


def test_reads_at_the_depth_floor_are_complete_input():
    assert _call("rcrs", "H1n6", H1N6_TWO_OF_THREE, depth=15) == "H1n6"


@pytest.mark.parametrize("tree_type", TREES)
def test_reads_under_the_depth_floor_keep_the_standing_rule(tree_type):
    assert _call(tree_type, "H1n6", H1N6_TWO_OF_THREE, depth=14) == "H1n"


@pytest.mark.parametrize("tree_type", TREES)
def test_a_sequence_under_the_coverage_floor_keeps_the_standing_rule(tree_type):
    assert _call(tree_type, "H1n6", H1N6_TWO_OF_THREE, hidden=HIDDEN) == "H1n"


def test_a_sequence_above_the_coverage_floor_is_complete_input():
    assert _call("rcrs", "H1n6", H1N6_TWO_OF_THREE, hidden=FEWER_HIDDEN) == "H1n6"


@pytest.mark.parametrize("tree_type", TREES)
def test_the_whole_sequence_of_the_node_is_the_node_as_before(tree_type):
    assert _call(tree_type, "H1n6", {}) == "H1n6"


# The contradicted-ancestor rule (TASKS.md A30) on complete input


def _on_reference_lineage(tree_type: str, call: str) -> bool:
    return call in load_tree(tree_type).phylogenetic_ancestors_or_self(RCRS_NODE)


def test_the_private_variants_are_not_rcrs_bases():
    rcrs = rcrs_sequence()
    assert all(base != rcrs[pos - 1] for pos, base in (PRIVATE | RCRS_5459T).items())


@pytest.mark.parametrize("tree_type", TREES)
def test_the_private_positions_are_in_no_node(tree_type):
    known = {
        pos
        for haplotype in all_haplotypes(tree_type).values()
        for pos in [*(p for p, _ in haplotype.substitutions), *haplotype.deletions]
    }
    assert not known & set(PRIVATE)


@pytest.mark.parametrize("tree_type", TREES)
@pytest.mark.parametrize("node", ["A5a1b", "H3b", "B4i1"])
def test_the_hidden_stretch_holds_no_site_of_the_nodes_off_an_ancestor(tree_type, node):
    haplotype = all_haplotypes(tree_type)[node]
    sites = {pos for pos, _ in haplotype.substitutions} | set(haplotype.deletions)
    assert not sites & HIDDEN


@pytest.mark.parametrize("tree_type", TREES)
def test_a_complete_sequence_off_an_ancestors_branch_is_the_node_it_shows(tree_type):
    assert _call(tree_type, "A5a1b", A5A1B_OFF_A5A1) == "A5a1b"


@pytest.mark.parametrize("tree_type", TREES)
def test_two_sites_below_a_contradicted_ancestor_are_the_node(tree_type):
    assert _call(tree_type, "B4i1", B4I1_OFF_B4I) == "B4i1"


@pytest.mark.parametrize("tree_type", TREES)
def test_complete_reads_off_an_ancestors_branch_are_the_node_they_show(tree_type):
    assert _call(tree_type, "A5a1b", A5A1B_OFF_A5A1, depth=30) == "A5a1b"


@pytest.mark.parametrize("tree_type", TREES)
def test_h3b_without_h3s_site_is_h3b_on_complete_input(tree_type):
    """2581G, H3b's one site, is shown and nothing is against H3b's branch; H3's 6776C is
    not shown. Haplogrep 3 calls the sequence H3b on both trees (module docstring). Until
    TASKS.md A42 it was pinned as H (``test_backoff_contradicted_ancestor``, now on input
    that is not complete). 2581G is on 3 branches of tree-rcrs.xml and 1 of
    tree-rsrs.xml: a stable site for."""
    assert _call(tree_type, "H3b", H3B_OFF_H3) == "H3b"


def test_182t_is_not_rcrs_base():
    assert rcrs_sequence()[181] != "T"


@pytest.mark.parametrize("tree_type", TREES)
@pytest.mark.parametrize("depth", [None, 30], ids=["FASTA", "reads"])
def test_h_with_h3ams_site_and_without_h3s_is_h(tree_type, depth):
    """The pattern of HGDP01386: H's sequence (2706A and 7028C shown) with 182T, H3am's
    one site (``182T!!`` on the RSRS tree, ``182T`` on the rCRS tree), and without 6776C,
    H3's one site. Haplogrep 3 calls the real sample H on both trees."""
    assert _call(tree_type, "H", H_WITH_182T, depth=depth) == "H"


@pytest.mark.parametrize("depth", [None, 30], ids=["FASTA", "reads"])
def test_h_with_h3ams_site_is_h_with_haplogreps_rsrs_weights(depth):
    """The same pattern scored with Haplogrep's file, in which 182T weighs 10 and H3am
    scores best: the exception below a contradicted ancestor takes the call back to H.
    With the tree's own weights (182T 6.1, TASKS.md A44) H scores best outright."""
    call = _call("rsrs", "H", H_WITH_182T, weights=HAPLOGREP_RSRS_WEIGHTS, depth=depth)
    assert call == "H"


@pytest.mark.parametrize("tree_type", TREES)
def test_h3_with_h3ams_site_is_h3am(tree_type):
    assert _call(tree_type, "H3", H_WITH_182T) == "H3am"


def test_16114c_is_rcrs_base():
    assert rcrs_sequence()[16113] == "C"


@pytest.mark.parametrize("depth", [None, 30], ids=["FASTA", "reads"])
def test_two_recurrent_sites_below_a_contradicted_ancestor_are_the_node(depth):
    assert _call("rcrs", "L1b1a4a", L1B1A4A_OFF_L1B1A14, depth=depth) == "L1b1a4a"


def test_477t_is_rcrs_base():
    assert rcrs_sequence()[476] == "T"


@pytest.mark.parametrize("depth", [None, 30], ids=["FASTA", "reads"])
def test_a_stable_site_for_commoner_than_the_site_against_is_the_node(depth):
    """H1c2's one site, 12858T, is on 2 branches of tree-rcrs.xml and H1c's one site,
    477C, on 1. 12858T is a stable site for (fewer than 10 branches), so H1c2 stands.
    Candidate ``EHCAR`` compared the two counts and gave H1; it was measured and not
    taken (TASKS.md A42, coord ruling R-247). Haplogrep 3 calls the sequence H1c2
    (``validation/results/a42/cumulative/census_where_rules_part.tsv``)."""
    assert _call("rcrs", "H1c2", H1C2_OFF_H1C, depth=depth) == "H1c2"


def test_4024a_and_14582a_are_rcrs_bases():
    rcrs = rcrs_sequence()
    assert (rcrs[4023], rcrs[14581]) == ("A", "A")


@pytest.mark.parametrize("depth", [None, 30], ids=["FASTA", "reads"])
def test_a_stable_site_on_a_branch_between_keeps_the_node(depth):
    """Read from tree-rcrs.xml: H4a's branch from H4 is 4024G (on 2 branches) and 14582G
    (on 1); H4a1's from H4a is 14365T (on 1); H4a1a's from H4a1 is 8269A (on 10, so not
    a stable site). H4a1a's sequence with H4a's two sites at rCRS's base is off H4a's
    branch with two sites for below it and two against, so it is outnumbered. The stable
    site for is not on H4a1a's own branch but on H4a1's, between the node and the
    contradicted ancestor: it counts, and the call is H4a1a. Were only the node's own
    branch asked, the call would be H4a1."""
    assert _call("rcrs", "H4a1a", H4A1A_OFF_H4A, depth=depth) == "H4a1a"


def test_11696g_is_rcrs_base():
    assert rcrs_sequence()[11695] == "G"


@pytest.mark.parametrize("depth", [None, 30], ids=["FASTA", "reads"])
def test_d4j_with_16311c_and_without_d4js_site_is_d4(depth):
    """The pattern of HG04182 on the RSRS tree: ``D4j+16311T!`` is D4j with 16311C, a
    state on 138 branches of tree-rsrs.xml; D4j's one site, 11696A, is on 6. Without
    11696A the one site for is not stable and does not outnumber the one against."""
    assert _call("rsrs", "D4j+16311T!", D4J_16311_OFF_D4J, depth=depth) == "D4"


@pytest.mark.parametrize("depth", [None, 30], ids=["FASTA", "reads"])
def test_d4j_with_16311c_is_d4_with_haplogreps_rsrs_weights(depth):
    """The same pattern scored with Haplogrep's file, in which 16311C weighs 8.8 and
    ``D4j+16311T!`` scores best: the exception takes the call back to D4. With the
    tree's own weights (16311C 1.6, TASKS.md A44) D4 scores best outright. Haplogrep 3
    calls the real HG04182 D4 on its rcrs tree."""
    call = _call(
        "rsrs", "D4j+16311T!", D4J_16311_OFF_D4J, weights=HAPLOGREP_RSRS_WEIGHTS, depth=depth
    )
    assert call == "D4"


def test_8843t_is_rcrs_base():
    assert rcrs_sequence()[8842] == "T"


@pytest.mark.parametrize("depth", [None, 30], ids=["FASTA", "reads"])
def test_one_recurrent_site_below_a_contradicted_ancestor_is_not_the_node(depth):
    """The exception on the tree's own weights. Read from tree-rsrs.xml: H2a5b's branch
    from H2a5 is 8843C (on 9 branches, a stable site); H2a5b1's from H2a5b is 249d (on
    15, so not a stable site for). H2a5b1's sequence with 8843 at rCRS's base is off
    H2a5b's branch: below H2a5 one site for and one against, and the site for is not
    stable, so the call is H2a5. H2a5b1 scores best; without the exception it would be
    the call. Haplogrep 3 calls the sequence H2a5
    (``validation/results/a42/cumulative/census_where_rules_part.tsv``)."""
    assert _call("rsrs", "H2a5b1", H2A5B1_OFF_H2A5B, depth=depth) == "H2a5"


@pytest.mark.parametrize("tree_type", TREES)
def test_reads_under_the_depth_floor_keep_the_contradicted_ancestor_rule(tree_type):
    assert _call(tree_type, "A5a1b", A5A1B_OFF_A5A1, depth=14) == "A5a"


@pytest.mark.parametrize("tree_type", TREES)
def test_a_sequence_under_the_coverage_floor_keeps_the_contradicted_ancestor_rule(tree_type):
    assert _call(tree_type, "A5a1b", A5A1B_OFF_A5A1, hidden=HIDDEN) == "A5a"


@pytest.mark.parametrize("tree_type", TREES)
@pytest.mark.parametrize("depth", [None, 30], ids=["FASTA", "reads"])
def test_the_contradicted_ancestor_rule_stands_beside_the_reference(tree_type, depth):
    """5459T is D4a1g's only site, so its own branch has one site for and none against;
    D4a1, D4a, D4, D and M above it are shown entirely in rCRS's state (TASKS.md A30). The
    rCRS with one private variant is not D4a1g, complete as it is."""
    assert _call(tree_type, RCRS_NODE, RCRS_5459T, depth=depth) != "D4a1g"


def _private(count: int) -> dict[int, str]:
    return dict(list(PRIVATE.items())[:count])


@pytest.mark.parametrize("tree_type", TREES)
@pytest.mark.parametrize("more", [2, 3, 4, 6])
def test_the_reference_with_5459t_and_private_variants_is_not_d4a1g(tree_type, more):
    """5459T and up to six variants no node has: the sample differs from D4a1g at every
    site of D4a1g's path but one, far more than its own variants, so A30 still refuses
    D4a1g. With three more it has four private variants."""
    call = _call(tree_type, RCRS_NODE, OF_D4A1G | _private(more))
    assert _on_reference_lineage(tree_type, call), call


@pytest.mark.parametrize("tree_type", TREES)
@pytest.mark.parametrize("more", [3, 5])
def test_the_reference_with_2759c_and_private_variants_is_no_call(tree_type, more):
    """Four and six private variants: too many for the reference's haplogroup (A36), and
    not L0a1a1."""
    assert _call(tree_type, RCRS_NODE, OF_L0A1A1 | _private(more)) == NO_CALL


@pytest.mark.parametrize("tree_type", TREES)
def test_two_of_the_tree_and_two_unknown_are_no_call_on_each_tree(tree_type):
    """The sample of ``test_backoff_reference_cap``, which a count of private variants let
    through as L0a1b2."""
    assert _call(tree_type, RCRS_NODE, OF_L0A1B2 | UNKNOWN_TWO) == NO_CALL


@pytest.mark.parametrize("tree_type", TREES)
@pytest.mark.parametrize("more", [2, 4])
def test_the_reference_with_5563a_14106c_and_private_variants_is_no_call(tree_type, more):
    assert _call(tree_type, RCRS_NODE, OF_L0A1B2 | _private(more)) == NO_CALL


@pytest.mark.parametrize("tree_type", TREES)
@pytest.mark.parametrize("changes", [OF_L0A1A1, OF_L0A1B2], ids=["2759C", "5563A+14106C"])
def test_the_reference_with_another_nodes_variants_is_still_its_own_haplogroup(tree_type, changes):
    """Without A30 these are L0a1a1 and L0a1b2 (TASKS.md A36, A42)."""
    assert _call(tree_type, RCRS_NODE, changes) == RCRS_NODE


# Samples on the reference's own lineage


@pytest.mark.parametrize("tree_type", TREES)
@pytest.mark.parametrize(
    "node, changes",
    [("H2a2a1e", {8182: "T"}), ("H2a2a1c", {6632: "C", 16051: "G"})],
    ids=["H2a2a1e", "H2a2a1c"],
)
def test_the_reference_with_a_subclades_sites_is_the_subclade(tree_type, node, changes):
    assert _call(tree_type, RCRS_NODE, changes) == node


@pytest.mark.parametrize("tree_type", TREES)
def test_the_subclade_with_private_variants_is_still_the_subclade(tree_type):
    assert _call(tree_type, RCRS_NODE, {8182: "T"} | _private(5)) == "H2a2a1e"


@pytest.mark.parametrize("tree_type", TREES)
def test_the_parent_of_the_reference_haplogroup_is_itself(tree_type):
    assert _call(tree_type, RCRS_NODE, {263: "G"}) == "H2a2a"


@pytest.mark.parametrize("tree_type", TREES)
def test_the_reference_sequence_is_its_own_haplogroup(tree_type):
    assert _call(tree_type, RCRS_NODE, {}) == RCRS_NODE


# ``nearer_reference``, on differences given by hand: the node's states are {(1, "A")}


NODE = {(1, "A")}


def _differences(variants: int, from_node: int):
    return lambda states: from_node if states else variants


def test_fewer_variants_than_differences_from_the_node_is_nearer_the_reference():
    assert nearer_reference(_differences(variants=4, from_node=86), NODE)


def test_more_variants_than_differences_from_the_node_is_nearer_the_node():
    assert not nearer_reference(_differences(variants=11, from_node=2), NODE)


def test_as_far_from_the_node_as_from_the_reference_counts_as_nearer_the_reference():
    assert nearer_reference(_differences(variants=5, from_node=5), NODE)


def test_one_variant_more_than_differences_is_nearer_the_node():
    assert not nearer_reference(_differences(variants=6, from_node=5), NODE)


def test_the_reference_is_asked_as_the_states_that_expect_nothing():
    asked: list[set] = []

    def differences(states: set) -> int:
        asked.append(set(states))
        return 0

    nearer_reference(differences, NODE)
    assert sorted(asked, key=len) == [set(), NODE]


def test_without_a_count_every_sample_is_taken_as_nearer_the_reference():
    assert nearer_reference(None, NODE)
