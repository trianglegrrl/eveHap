"""The Kulczynski score is one formula whatever the input format, with each mutation's own
weight (TASKS.md A17).

Fewer than 1,000 observations once selected 0.33/0.67 weighting, so a VCF (variants only)
and a FASTA of the same sample scored differently. A back mutation's weight (``152C!``)
overwrote its forward mutation's (``152C``): 151 forward weights of the rCRS tree's file.
"""

from __future__ import annotations

import warnings
from functools import cache
from pathlib import Path

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from evehap.core.weights import load_mutation_weights


@cache
def _scorer(tree_type: str) -> KulczynskiScorer:
    config = TREE_TYPES[tree_type]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = Phylotree.load(str(config["tree"]), str(config["weights"]))
    return KulczynskiScorer(tree, reference=rcrs_sequence(), weights_path=str(config["weights"]))


def _rcrs_with(changes: dict[int, str], source_format: str) -> AlleleProfile:
    """rCRS with ``changes``: as a variant-only VCF (the changes alone, the rest assumed
    rCRS) or as a FASTA showing every position."""
    rcrs = rcrs_sequence()
    vcf = source_format == "VCF"
    profile = AlleleProfile(sample_id="s", source_format=source_format, assumes_full_coverage=vcf)
    positions = sorted(changes) if vcf else range(1, len(rcrs) + 1)
    for pos in positions:
        base = changes.get(pos, rcrs[pos - 1])
        if base != "N":
            profile.add_observation(
                AlleleObservation(position=pos, ref_allele=rcrs[pos - 1], alleles={base: 1.0})
            )
    return profile


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("node", ["D4a1g", "H2a2a1", "U5b1"])
def test_a_vcf_and_a_fasta_of_the_same_sample_score_alike(tree_type, node):
    scorer = _scorer(tree_type)
    tree_node = scorer.phylotree.nodes[node]
    vcf = scorer.score(_rcrs_with({5459: "T"}, "VCF"), tree_node)
    fasta = scorer.score(_rcrs_with({5459: "T"}, "FASTA"), tree_node)
    assert vcf == pytest.approx(fasta, abs=1e-12)


def test_a_back_mutation_does_not_overwrite_its_forward_weight(tmp_path):
    path = tmp_path / "weights.txt"
    path.write_text("152C\t1.0\t1\n152C!\t4.1\t1\n195C!\t5.4\t1\n195C\t1.9\t1\n")
    weights = load_mutation_weights(str(path))
    assert weights == {"152C": 1.0, "152C!": 4.1, "195C": 1.9, "195C!": 5.4}


def test_a_back_mutation_weighs_its_forward_mutation_only_when_that_has_no_line(tmp_path):
    """The RSRS tree's file lists 120 back mutations (152C!, 146C!) with no line for the
    forward mutation, which the scorer looks up: they keep that weight, not the 5.0
    default."""
    path = tmp_path / "weights.txt"
    path.write_text("152C!\t1.0\t1\n195C!\t5.4\t1\n195C\t1.9\t1\n")
    weights = load_mutation_weights(str(path))
    assert weights == {"152C": 1.0, "152C!": 1.0, "195C": 1.9, "195C!": 5.4}


def test_a_mutation_listed_twice_has_its_last_line_s_weight(tmp_path):
    path = tmp_path / "weights.txt"
    path.write_text("152C\t1.0\t9\n152C\t2.0\t9\n")
    assert load_mutation_weights(str(path)) == {"152C": 2.0}


def test_152c_weighs_1_on_the_rsrs_tree():
    weights = load_mutation_weights(str(TREE_TYPES["rsrs"]["weights"]))
    assert weights["152C"] == 1.0


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_every_forward_weight_of_a_bundled_file_is_its_own(tree_type):
    """Each mutation's weight is its own line's weight, ``X`` and ``X!`` apart; ``X``
    without a line of its own has ``X!``'s."""
    path = Path(TREE_TYPES[tree_type]["weights"])
    expected = {}
    for line in path.read_text().splitlines():
        parts = line.strip().split("\t")
        if len(parts) >= 2 and not parts[0].startswith("#"):
            expected[parts[0].strip()] = float(parts[1])
    for mutation, weight in list(expected.items()):
        if mutation.endswith("!"):
            expected.setdefault(mutation[:-1], weight)
    assert load_mutation_weights(str(path)) == expected
