"""A node is not reported below an ancestor whose branch the sample contradicts (TASKS.md
A30, owner decision of 2026-12-07).

The back-off once tested only the reported node's own branch. rCRS with 5459T was called
D4a1g although the sample shows rCRS's base at every state of D4a1, D4a, D4, D and M; rCRS
with 73G was H3+73 although 6776T is observed against H3. An ancestor's branch with no
strong support and a conflict at a state the tree changes on fewer than
STABLE_CONFLICT_BRANCHES branches now refuses every node below it, and the back-off goes
on above it. A conflict at a recurrent state (3010A, 16311C) does not: a sample can lose
it by a private back mutation.
"""

from __future__ import annotations

import warnings
from functools import cache

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.backoff import STABLE_CONFLICT_BRANCHES, branch_outcomes, keeps_change
from evehap.core.classifier import Classifier
from evehap.core.complete_input import profile_is_complete
from evehap.core.phylotree import Phylotree
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import all_haplotypes
from tests.truth.tree import load_tree

RCRS_NODE = "H2a2a1"
#: 200 positions, 1.2% of the genome: a sequence without them is under the floor of
#: complete input (``evehap.core.complete_input``, TASKS.md A42)
NOT_SHOWN = frozenset(range(3200, 3400))


@cache
def _classifier(tree_type: str) -> Classifier:
    config = TREE_TYPES[tree_type]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = Phylotree.load(str(config["tree"]), str(config["weights"]))
    return Classifier(tree, reference=rcrs_sequence(), weights_path=str(config["weights"]))


def _whole(
    tree_type: str, node: str, changes: dict[int, str], source_format: str = "FASTA"
) -> AlleleProfile:
    """Every position of ``node``'s sequence (its substitutions and deletions), with
    ``changes``; on 30 reads for a BAM."""
    rcrs = rcrs_sequence()
    haplotype = all_haplotypes(tree_type)[node]
    bases = dict(haplotype.substitutions) | dict.fromkeys(haplotype.deletions, DELETED)
    profile = AlleleProfile(sample_id="s", source_format=source_format)
    for pos in range(1, len(rcrs) + 1):
        base = changes.get(pos, bases.get(pos, rcrs[pos - 1]))
        if base == "N":
            continue
        profile.add_observation(
            AlleleObservation(
                position=pos,
                ref_allele=rcrs[pos - 1],
                alleles={base: 1.0},
                depth=30 if source_format == "BAM" else None,
            )
        )
    return profile


def _on_lineage(tree_type: str, call: str, truth: str) -> bool:
    return call in load_tree(tree_type).phylogenetic_ancestors_or_self(truth)


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("source_format", ["FASTA", "BAM"])
def test_rcrs_with_5459t_is_not_d4a1g(tree_type, source_format):
    """5459T is D4a1g's only state; D4a1g sits below D4a, D4, D and M, each observed
    entirely in rCRS's state. The call stays on rCRS's own lineage."""
    profile = _whole(tree_type, RCRS_NODE, {5459: "T"}, source_format)
    result = _classifier(tree_type).classify(profile)
    assert result.haplogroup != "D4a1g"
    assert _on_lineage(tree_type, result.haplogroup, RCRS_NODE), result.haplogroup


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_rcrs_with_73g_is_not_below_h3(tree_type):
    """6776T is observed against H3, whose branch is 6776C alone (changed on 3 branches)."""
    result = _classifier(tree_type).classify(_whole(tree_type, RCRS_NODE, {73: "G"}))
    assert not _on_lineage(tree_type, "H3", result.haplogroup), result.haplogroup


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_node_below_a_contradicted_ancestor_backs_off_above_it(tree_type):
    """H3b with rCRS's 6776T: H3b's own 2581G is observed, but H3's 6776C is observed
    against with nothing for it. The call is H3's parent, H.

    On input that is not complete: 200 positions that hold no site of H3b's lineage are
    not shown (0.988 of the genome). Since TASKS.md A42 the rule is not applied to
    complete input this far from the reference; the whole sequence is in
    ``test_backoff_complete_input``."""
    profile = _whole(tree_type, "H3b", {6776: "T"} | dict.fromkeys(NOT_SHOWN, "N"))
    result = _classifier(tree_type).classify(profile)
    assert result.haplogroup == "H"
    assert result.backed_off_from == "H3b"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_positions_not_shown_hold_no_site_of_h3b(tree_type):
    haplotype = all_haplotypes(tree_type)["H3b"]
    sites = {pos for pos, _ in haplotype.substitutions} | set(haplotype.deletions)
    assert not sites & NOT_SHOWN


def test_a_sequence_without_the_positions_not_shown_is_not_complete():
    profile = _whole("rcrs", "H3b", {6776: "T"} | dict.fromkeys(NOT_SHOWN, "N"))
    assert not profile_is_complete(profile)


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_conflict_at_a_recurrent_state_does_not_refuse_the_nodes_below(tree_type):
    """H1's branch is 3010A alone, which the tree changes on STABLE_CONFLICT_BRANCHES or
    more branches: H1ax with 3010G stays H1ax."""
    assert STABLE_CONFLICT_BRANCHES == 10
    result = _classifier(tree_type).classify(_whole(tree_type, "H1ax", {3010: "G"}))
    assert result.haplogroup == "H1ax"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_rcrs_sequence_is_still_h2a2a1(tree_type):
    """The root's branch is its difference from rCRS, which an rCRS sample contradicts at
    every state; it is no ancestor's branch, so it refuses nothing."""
    result = _classifier(tree_type).classify(_whole(tree_type, RCRS_NODE, {}))
    assert result.haplogroup == RCRS_NODE


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_conflict_a_later_branch_undoes_refuses_nothing(tree_type):
    """B4's variants alone (as an HSD line without a range lists them): 16189C, which
    L2'3'4'6 changes back to T on the rCRS tree and B4'5 to C again, is observed against
    L2'3'4'6 with nothing of that branch observed for it. B4 keeps C there, so a B4 sample
    shows C: that conflict says nothing against B4."""
    rcrs = rcrs_sequence()
    haplotype = all_haplotypes(tree_type)["B4"]
    profile = AlleleProfile(sample_id="s", source_format="HSD")
    for pos, base in [*haplotype.substitutions, *((p, DELETED) for p in haplotype.deletions)]:
        profile.add_observation(
            AlleleObservation(position=pos, ref_allele=rcrs[pos - 1], alleles={base: 1.0})
        )
    assert _classifier(tree_type).classify(profile).haplogroup == "B4"


def test_a_lost_insertion_is_a_change_of_its_own():
    """A branch that drops an insertion changes the insertion, not the base at its anchor:
    a node that has the insertion back has undone that change, and the change does not
    count with substitutions at the anchor in the tree's recurrence."""
    parent = {(73, "G"), (2232, ".1A")}
    own = {(73, "G")}
    ((_, _, change),) = branch_outcomes(own, parent, lambda pos, key: None, None)
    assert change != (2232, rcrs_sequence()[2231])
    assert keeps_change({(73, "G")}, change)
    assert not keeps_change({(73, "G"), (2232, ".1A")}, change)
    assert not keeps_change({(73, "G"), (2232, "T")}, (2232, rcrs_sequence()[2231]))
