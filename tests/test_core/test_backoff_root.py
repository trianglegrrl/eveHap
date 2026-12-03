"""Reaching the root gives the same answer on both bundled trees (TASKS.md A1).

The root (mt-MRCA on the rCRS tree, mtMRCA on the RSRS tree) is the node whose states are
the RSRS's. Its branch, for the back-off, is its difference from rCRS: the RSRS state at 49
positions. That set is the same on both trees, so the same evidence gives the same outcome:
a sample observed in the RSRS state there, and shown on neither of the root's child
branches, is reported as the root; one observed against those states is not. The root is
every sample's ancestor, so the call is never wrong, only uninformative.
"""

from __future__ import annotations

import warnings
from functools import lru_cache

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.backoff import _rsrs_states, phylogenetic_parents
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence

ROOTS = {"rcrs": "mt-MRCA", "rsrs": "mtMRCA"}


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


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_sample_showing_only_the_root_states_is_the_root_on_both_trees(tree_type):
    result = _classifier(tree_type).classify(_observed(_rsrs_states()))
    assert result.haplogroup == ROOTS[tree_type]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_same_positions_in_the_rcrs_state_are_not_the_root(tree_type):
    rcrs = rcrs_sequence()
    result = _classifier(tree_type).classify(
        _observed({(p, rcrs[p - 1]) for p, _ in _rsrs_states()})
    )
    assert result.haplogroup != ROOTS[tree_type]
