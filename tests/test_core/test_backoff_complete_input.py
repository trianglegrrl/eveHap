"""On complete input a branch is supported when more sites are for it than against
(TASKS.md A42, owner decision of 2026-12-30).

Expected calls are read from the tree file (``evehap/data/phylotree/tree-rcrs.xml``; the
RSRS tree has the same two branches):

- H1n6 is a leaf below H1n; its branch is 552A, 11551G and 14221C.
- B4d2 is a leaf below B4d1'2'3; its branch is 6722A, 8379G, 8855T, 9701C and 15512C.

A sequence of the node with some of those sites back at rCRS's base still shows the rest.
With more of the branch's sites shown than not, the node is the call on complete input;
on any other input the rule of TASKS.md A1 stands (one site against needs three for).
"""

from __future__ import annotations

import warnings
from functools import cache

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import all_haplotypes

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


@cache
def _classifier(tree_type: str) -> Classifier:
    config = TREE_TYPES[tree_type]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = Phylotree.load(str(config["tree"]), str(config["weights"]))
    return Classifier(tree, reference=rcrs_sequence(), weights_path=str(config["weights"]))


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


def _call(tree_type: str, node: str, changes: dict[int, str], **how) -> str:
    return _classifier(tree_type).classify(_sequence(tree_type, node, changes, **how)).haplogroup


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


@pytest.mark.parametrize("tree_type", TREES)
def test_the_contradicted_ancestor_rule_still_stands_on_complete_input(tree_type):
    """5459T is D4a1g's only site, so its own branch has one site for and none against;
    D4a1, D4a, D4, D and M above it are shown entirely in rCRS's state (TASKS.md A30). The
    rCRS with one private variant is not D4a1g, complete as it is."""
    assert _call(tree_type, "H2a2a1", {5459: "T"}) != "D4a1g"
