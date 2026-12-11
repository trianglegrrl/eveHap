"""A read sample refused as too far from the root, whose differences from it look like
ancient-DNA damage, is told to rerun with --damage-filter (TASKS.md A32).

The difference count is not changed: the row is still NA, ROOT_TOO_DISTANT; it also
carries DAMAGE_SUSPECTED when, without --damage-filter, at least DAMAGE_SHARE of the
differences are C>T or G>A against the root's base.
"""

from __future__ import annotations

import random
from functools import partial
from pathlib import Path

import pytest

from evehap.core.backoff import ROOT_TOO_DISTANT
from evehap.core.profile import DAMAGE_FILTERED, AlleleProfile
from evehap.core.root_damage import (
    DAMAGE_SHARE,
    DAMAGE_SUSPECTED,
    damage_suspected,
    root_changes,
)
from evehap.output.result import QC_WARNINGS
from tests.test_core.test_backoff_root import (
    ROOTS,
    _child_sites_in_root_state,
    _classifier,
    _full,
)
from tests.truth.haplotype import all_haplotypes

DAMAGE = {"C": "T", "G": "A"}
OTHER = {"A": "G", "T": "C"}


def _rsrs_changed(tree_type: str, damage: int, other: int, source: str = "BAM") -> AlleleProfile:
    """The full RSRS with ``damage`` C>T/G>A and ``other`` A>G/T>C changes, at random
    positions off the branches just below the root, read from ``source``."""
    rsrs = all_haplotypes(tree_type)[ROOTS[tree_type]].sequence()
    child_sites = {p for p, _ in _child_sites_in_root_state(tree_type)}
    rng = random.Random(3)
    free = [p for p in range(1, len(rsrs) + 1) if p not in child_sites]
    picked = rng.sample([p for p in free if rsrs[p - 1] in DAMAGE], damage)
    picked += rng.sample([p for p in free if rsrs[p - 1] in OTHER], other)
    swap = {**DAMAGE, **OTHER}
    bases = [swap[b] if i + 1 in set(picked) else b for i, b in enumerate(rsrs)]
    return _full("".join(bases)).copy_with(source_format=source)


def _warnings(tree_type: str, profile: AlleleProfile) -> tuple[str, list[str]]:
    result = _classifier(tree_type).classify(profile)
    return result.haplogroup, result.warnings


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_root_far_by_damage_changes_is_told_to_use_the_damage_filter(tree_type):
    assert _warnings(tree_type, _rsrs_changed(tree_type, 50, 0)) == (
        "NA",
        [ROOT_TOO_DISTANT, DAMAGE_SUSPECTED],
    )


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_sample_far_by_other_changes_is_not(tree_type):
    assert _warnings(tree_type, _rsrs_changed(tree_type, 25, 25)) == ("NA", [ROOT_TOO_DISTANT])


@pytest.mark.parametrize(
    "profile",
    [
        _rsrs_changed("rsrs", 50, 0, source="FASTA"),
        _rsrs_changed("rsrs", 50, 0).copy_with(metadata={DAMAGE_FILTERED: True}),
    ],
    ids=["not-reads", "damage-filter-ran"],
)
def test_no_hint_for_a_sequence_or_a_filtered_run(profile):
    assert _warnings("rsrs", profile) == ("NA", [ROOT_TOO_DISTANT])


def test_the_share_is_counted_over_every_difference_from_the_root():
    """DAMAGE_SHARE of 50 differences are damage changes: suspected; one fewer: not."""
    classifier = _classifier("rsrs")
    states = sorted(classifier._scorer.expected_states(classifier.phylotree.nodes["mtMRCA"]))
    damage = round(DAMAGE_SHARE * 50)
    for count, suspected in ((damage, True), (damage - 1, False)):
        profile = _rsrs_changed("rsrs", count, 50 - count)
        carries = partial(classifier._scorer.carries, profile)
        assert len(root_changes(profile, carries, states)) == 50
        assert damage_suspected(profile, carries, states) is suspected


def test_the_warning_is_explained():
    assert "--damage-filter" in QC_WARNINGS[DAMAGE_SUSPECTED]
    outputs = (Path(__file__).parents[2] / "docs" / "outputs.md").read_text()
    assert DAMAGE_SUSPECTED in outputs
