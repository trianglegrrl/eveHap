"""The simulation's samples are fixed by the seed: the same nodes, perturbations and files."""

from __future__ import annotations

import re

import pysam
import pytest

from tests.truth.haplotype import all_haplotypes
from tests.truth.simulation.grid import ALL_CELLS, bam_cell, groups
from tests.truth.simulation.inputs import write_input
from tests.truth.simulation.samples import (
    NODES_PER_TREE,
    observed_positions,
    sample_haplotype,
    sample_nodes,
)
from tests.truth.tree import TREE_TYPES


def _reads(path) -> list[tuple]:
    with pysam.AlignmentFile(str(path)) as bam:
        return [(r.reference_start, r.is_reverse, r.query_sequence) for r in bam]


def test_the_full_grid_is_70400_samples():
    assert len(ALL_CELLS) * len(TREE_TYPES) * NODES_PER_TREE == 70_400


@pytest.mark.parametrize("tree_type", TREE_TYPES)
def test_sampled_nodes_are_400_distinct_resolved_nodes(tree_type):
    nodes = sample_nodes(tree_type)
    haps = all_haplotypes(tree_type)
    assert len(set(nodes)) == NODES_PER_TREE
    assert all(haps[n].is_resolved for n in nodes)


def test_the_node_sample_is_the_one_the_measurements_used():
    """The first nodes drawn with seed 20261206 (table-head4 and the committed results)."""
    assert sample_nodes("rcrs")[:5] == ("A13", "A15a", "A15a*", "A2+(64)+@153*2", "A2a")


@pytest.mark.parametrize("cell", ["b1_other", "b1_hot", "b1_ct", "b2_mix", "b3_mix", "b3_hot"])
def test_a_perturbed_sample_differs_from_its_node_as_tagged(cell):
    node = sample_nodes("rcrs")[0]
    hap, tags = sample_haplotype("rcrs", cell, node)
    truth = all_haplotypes("rcrs")[node]
    changed = set(hap.substitutions) ^ set(truth.substitutions)
    tagged = {int(re.search(r":(\d+)", tag).group(1)) for tag in tags}
    assert 1 <= len(tags) <= 3
    assert changed
    assert {p for p, _ in changed} <= tagged


def test_perturbations_repeat_for_the_same_seed():
    node = sample_nodes("rsrs")[7]
    assert sample_haplotype("rsrs", "b3_mix", node) == sample_haplotype("rsrs", "b3_mix", node)


def test_random_breadth_observes_about_its_share():
    observed = observed_positions("rcrs", "c_n10", sample_nodes("rcrs")[0])
    assert 1400 < len(observed) < 1900


def test_a_bam_cell_writes_the_same_reads_each_time(tmp_path):
    node = sample_nodes("rcrs")[3]
    one, _ = write_input(tmp_path, "one", "rcrs", "d_e2_1x_50", node)
    two, _ = write_input(tmp_path, "two", "rcrs", "d_e2_1x_50", node)
    assert _reads(one) == _reads(two)


def test_a_damage_filter_cell_reads_the_bam_of_its_damage_level(tmp_path):
    node = sample_nodes("rcrs")[3]
    plain, _ = write_input(tmp_path, "plain", "rcrs", "d_dmg30_1x_50", node)
    filtered, _ = write_input(tmp_path, "filtered", "rcrs", "d_dmg30df_1x_50", node)
    assert bam_cell("d_dmg30df_1x_50").damage_filter
    assert _reads(plain) == _reads(filtered)


def test_a_bam_depth_cell_counts_in_its_depth_kind_and_bam_rows():
    assert groups("d_dmg30df_0.1x_50") == ("ALL", "d 0.1x", "d dmg30df", "BAM all")
