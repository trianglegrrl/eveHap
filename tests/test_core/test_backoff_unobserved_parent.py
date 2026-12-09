"""In read input, one state below an unobserved branch does not place a sample (TASKS.md
A25, owner decision of 2026-12-07).

At low depth most branches are not observed at all. A node whose own branch is one
state, seen on one read with a sequencing error or a deaminated base, was reported with
nothing between it and the sample's true lineage to contradict it (C1c7* called C1c4*,
H10a1a1 called J2a1a2). In BAM or CRAM input a node whose parent's branch was wholly
unobserved needs MIN_SUPPORT_BELOW_UNOBSERVED strong states of its own. Other input
formats are not changed: on complete data the rule costs nothing, and sparse FASTA, HSD
and VCF input keeps its calls.
"""

from __future__ import annotations

import warnings
from functools import cache

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.backoff import MIN_SUPPORT_BELOW_UNOBSERVED
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from tests.test_core.test_backoff_contradicted_ancestor import _whole
from tests.truth.haplotype import all_haplotypes
from tests.truth.tree import load_tree

#: The sample's own bases are shown here: more than the minimum of informative sites, and
#: none of the states of G1a1b's last four branches
SHOWN = range(2000, 3000)
#: G1a1b's own branch, and its parent G1a1's
OWN = {12178: "T"}
PARENT = {15860: "G", 16325: "C"}
DEPTH = 30


@cache
def _classifier(tree_type: str) -> Classifier:
    config = TREE_TYPES[tree_type]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = Phylotree.load(str(config["tree"]), str(config["weights"]))
    return Classifier(tree, reference=rcrs_sequence(), weights_path=str(config["weights"]))


def _profile(tree_type: str, extra: dict[int, str], source_format: str = "BAM") -> AlleleProfile:
    """G1a1b's bases at SHOWN, and ``extra``, each on DEPTH reads."""
    rcrs = rcrs_sequence()
    own = dict(all_haplotypes(tree_type)["G1a1b"].substitutions)
    bases = {pos: own.get(pos, rcrs[pos - 1]) for pos in SHOWN} | extra
    profile = AlleleProfile(sample_id="s", source_format=source_format)
    for pos, base in sorted(bases.items()):
        profile.add_observation(
            AlleleObservation(
                position=pos,
                ref_allele=rcrs[pos - 1],
                alleles={base: 1.0},
                depth=DEPTH if source_format == "BAM" else None,
            )
        )
    return profile


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_one_state_below_an_unobserved_parent_branch_does_not_place_a_bam_sample(tree_type):
    """12178T on 30 reads is strong, but it is G1a1b's only state and nothing of G1a1's
    branch was observed: the call is not G1a1b, and backs off along its lineage."""
    result = _classifier(tree_type).classify(_profile(tree_type, OWN))
    assert result.haplogroup != "G1a1b"
    assert result.backed_off_from == "G1a1b"
    assert result.haplogroup == "NA" or (
        result.haplogroup in load_tree(tree_type).phylogenetic_ancestors_or_self("G1a1b")
    )


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_one_state_below_an_observed_parent_branch_places_a_bam_sample(tree_type):
    profile = _profile(tree_type, OWN | PARENT)
    assert _classifier(tree_type).classify(profile).haplogroup == "G1a1b"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_two_states_below_an_unobserved_parent_branch_place_a_bam_sample(tree_type):
    """G1a1's own branch is two states; G1a's (150T, 7867T) is not observed."""
    assert MIN_SUPPORT_BELOW_UNOBSERVED == 2
    assert _classifier(tree_type).classify(_profile(tree_type, PARENT)).haplogroup == "G1a1"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("source_format", ["FASTA", "VCF", "HSD"])
def test_other_formats_keep_one_state_below_an_unobserved_parent_branch(tree_type, source_format):
    profile = _profile(tree_type, OWN, source_format)
    assert _classifier(tree_type).classify(profile).haplogroup == "G1a1b"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_parent_with_an_empty_branch_is_looked_through(tree_type):
    """U5a2b1's branch changes nothing; above it, U5a2b's is 9548A alone. A BAM of
    U5a2b1a showing every position but 9548: U5a2b1a's one state, 12441C, below them is
    not enough, and the call is U5a2; with 9548 shown it is U5a2b1a."""
    classifier = _classifier(tree_type)
    hidden = classifier.classify(_whole(tree_type, "U5a2b1a", {9548: "N"}, "BAM"))
    assert (hidden.haplogroup, hidden.backed_off_from) == ("U5a2", "U5a2b1a")
    shown = classifier.classify(_whole(tree_type, "U5a2b1a", {}, "BAM"))
    assert shown.haplogroup == "U5a2b1a"
