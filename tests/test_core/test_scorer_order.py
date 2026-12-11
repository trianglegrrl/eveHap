"""The scorer's sums do not depend on the order anything was built or listed in (TASKS.md M5).

A float sum taken in another order can differ in its last digit, and a cache half built
when another thread reads it gives that thread a wrong answer.
"""

from __future__ import annotations

import warnings
from functools import cache
from typing import Any

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import InformativeState, KulczynskiScorer
from tests.truth.haplotype import haplotype


@cache
def _tree(tree_type: str) -> Phylotree:
    config = TREE_TYPES[tree_type]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return Phylotree.load(str(config["tree"]), str(config["weights"]))


def _weights(tree_type: str) -> str:
    return str(TREE_TYPES[tree_type]["weights"])


class _ReadMidway(KulczynskiScorer):
    """A scorer that reads its sorted informative states the moment the informative states
    are published, as a second thread could right after that statement. It is the
    deterministic guard; the threaded test in test_invariance.py is a smoke test."""

    seen_midway: tuple[InformativeState, ...]

    def __setattr__(self, name: str, value: Any) -> None:
        super().__setattr__(name, value)
        if name == "_informative" and value is not None:
            super().__setattr__("seen_midway", self._ordered_informative())


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_informative_states_are_whole_when_published(tree_type: str) -> None:
    """Once ``_informative`` is set, a reader gets every sorted state, not ``()``: a thread
    that saw the set before the sorted tuple scored the root's reference evidence as 0."""
    scorer = _ReadMidway(_tree(tree_type), rcrs_sequence(), _weights(tree_type))
    final = scorer._ordered_informative()
    assert final
    assert scorer.seen_midway == final


#: A node whose sample weight came out a digit apart with its sites listed in another order
ORDER_SENSITIVE = ("rcrs", "F1b")


def _profile(positions: list[int], alleles: dict[int, str]) -> AlleleProfile:
    """A variant-only profile (as from a VCF) with the sites added in ``positions`` order."""
    rcrs = rcrs_sequence()
    profile = AlleleProfile(sample_id="s", source_format="VCF", assumes_full_coverage=True)
    for pos in positions:
        profile.add_observation(
            AlleleObservation(position=pos, ref_allele=rcrs[pos - 1], alleles={alleles[pos]: 1.0})
        )
    return profile


def test_the_sample_weight_does_not_depend_on_the_order_of_the_sites() -> None:
    tree_type, node = ORDER_SENSITIVE
    alleles = dict(haplotype(tree_type, node).substitutions)
    scorer = KulczynskiScorer(_tree(tree_type), rcrs_sequence(), _weights(tree_type))
    forward = scorer.precompute_sample_info(_profile(sorted(alleles), alleles))
    backward = scorer.precompute_sample_info(_profile(sorted(alleles, reverse=True), alleles))
    assert backward[0] == forward[0]
    assert backward[1].hex() == forward[1].hex()
