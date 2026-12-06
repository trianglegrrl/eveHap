"""Reading a sample in the tree's notation never changes the sample's sequence (TASKS.md A21).

For every cluster of both bundled trees, each combination the tree writes there is spelled
as an aligner writes it (indels left-aligned, ``tests.truth.bam_writer.left_aligned_columns``)
and as the tree writes it, then given a near miss: nothing, a substitution or an
insertion just outside the cluster, a substitution at each position inside it. The
sequence the rewritten profile spells around the cluster must be the sequence the
sample's own profile spells. A rewrite that drops an insertion after the cluster's last
position, or writes a combination over a sequence it does not give, fails here.
"""

from __future__ import annotations

from collections.abc import Iterator
from functools import cache

import pysam
import pytest

from evehap.cli import TREE_TYPES
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.tree_spellings import (
    Cluster,
    Combination,
    read_in_tree_notation,
    read_placeholder_base,
)
from tests.truth.bam_writer import Column, left_aligned_columns

REF = rcrs_sequence()
# Positions shown either side of a cluster, beyond the near misses
MARGIN = 12
UNKNOWN = "?"


@cache
def _clusters(tree_type: str) -> tuple[Cluster, ...]:
    config = TREE_TYPES[tree_type]
    tree = Phylotree.load(str(config["tree"]), str(config["weights"]))
    with pysam.FastaFile(str(config["reference"])) as fasta:
        reference = fasta.fetch(fasta.references[0])
    classifier = Classifier(tree, reference=reference, weights_path=str(config["weights"]))
    classifier.read_in_tree_notation(AlleleProfile("s", "HSD"))
    assert classifier._clusters is not None
    return classifier._clusters


def _window(cluster: Cluster) -> range:
    return range(max(cluster.first - MARGIN, 1), min(cluster.last + MARGIN, len(REF)) + 1)


def _columns(cluster: Cluster, alleles: dict[int, str], insertions: dict[int, str]) -> list:
    columns: list[Column] = []
    for pos in _window(cluster):
        allele = alleles.get(pos, REF[pos - 1])
        columns.append((pos, None if allele == DELETED else allele))
        columns.extend((None, base) for base in insertions.get(pos, ""))
    return columns


def _profile(columns: list[Column]) -> AlleleProfile:
    """A full-coverage profile showing the alignment ``columns``."""
    profile = AlleleProfile("s", "HSD", assumes_full_coverage=True)
    profile.observes_insertions = True
    anchor, inserted = 0, ""
    for pos, base in [*columns, (None, None)]:
        if pos is None and base is not None:
            inserted += base
            continue
        if inserted:
            profile.add_insertion(anchor, inserted)
        if pos is None:
            break
        anchor, inserted = pos, ""
        allele = DELETED if base is None else base
        if allele != REF[pos - 1]:
            profile.add_observation(AlleleObservation(pos, REF[pos - 1], {allele: 1.0}))
    return profile


def spelled(profile: AlleleProfile, positions: range) -> str:
    """The sequence the profile shows over ``positions`` with the bases inserted after
    each; ``?`` where it shows nothing."""
    parts = []
    for pos in positions:
        obs = profile.observations.get(pos)
        if pos in profile.unobserved_positions:
            allele = UNKNOWN
        elif obs is not None:
            allele = obs.major_allele if len(obs.alleles) == 1 else UNKNOWN
        else:
            allele = REF[pos - 1] if profile.assumes_full_coverage else UNKNOWN
        inserted = profile.inserted_bases(pos)
        parts.append(
            ("" if allele == DELETED else allele) + (UNKNOWN if inserted is None else inserted)
        )
    return "".join(parts)


def _other_base(pos: int) -> str:
    return next(b for b in "GATC" if b != REF[pos - 1])


def _near_misses(
    cluster: Cluster, combination: Combination
) -> Iterator[tuple[dict[int, str], dict[int, str]]]:
    """(alleles, insertions): the combination, then with one near miss each."""
    alleles, insertions = dict(combination.alleles), dict(combination.insertions)
    yield alleles, insertions
    for pos in (cluster.first - 1, cluster.last + 1):
        if 1 <= pos <= len(REF):
            yield {**alleles, pos: _other_base(pos)}, insertions
    for anchor in (cluster.first - 1, cluster.last):
        if anchor >= 1 and anchor not in insertions:
            yield alleles, {**insertions, anchor: _other_base(anchor + 1)}
    for pos in range(cluster.first, cluster.last + 1):
        if pos not in alleles:
            yield {**alleles, pos: _other_base(pos)}, insertions


def _samples(tree_type: str) -> Iterator[tuple[Cluster, AlleleProfile]]:
    for cluster in _clusters(tree_type):
        for combination in cluster.spellings.values():
            for alleles, insertions in _near_misses(cluster, combination):
                columns = _columns(cluster, alleles, insertions)
                yield cluster, _profile(columns)
                yield cluster, _profile(list(left_aligned_columns(columns)))


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_rewrite_keeps_the_sample_sequence(tree_type: str) -> None:
    """Compared with the sample as read at rCRS's placeholder 3107, where a base is
    unobserved (``read_placeholder_base``, tests/test_core/test_placeholder_3107.py)."""
    clusters = _clusters(tree_type)
    rewritten = 0
    changed = []
    for cluster, sample in _samples(tree_type):
        read = read_in_tree_notation(sample, clusters, REF)
        if read is sample:
            continue
        rewritten += 1
        assert set(read.observations) <= read.covered_positions
        window = _window(cluster)
        shown = read_placeholder_base(sample, REF)
        if spelled(read, window) != spelled(shown, window):
            changed.append((cluster.first, cluster.last, spelled(shown, window)))
    assert rewritten > 100
    assert changed == []
