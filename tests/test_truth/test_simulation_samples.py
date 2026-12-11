"""The simulation's samples are fixed by the seed: the same nodes, perturbations and files."""

from __future__ import annotations

import re

import pysam
import pytest

from tests.truth.haplotype import all_haplotypes
from tests.truth.simulation.grid import ALL_CELLS, D_CELLS, DEEP_CELLS, bam_cell, groups
from tests.truth.simulation.inputs import write_input
from tests.truth.simulation.samples import (
    NODES_PER_TREE,
    observed_positions,
    sample_haplotype,
    sample_nodes,
    sister,
)
from tests.truth.tree import TREE_TYPES, load_tree


def _reads(path) -> list[tuple]:
    with pysam.AlignmentFile(str(path)) as bam:
        return [(r.reference_start, r.is_reverse, r.query_sequence) for r in bam]


def test_the_full_grid_is_80000_samples():
    """The 88 cells of the first committed run (70,400 samples), then the deep damage
    axis's 12 (TASKS.md I14)."""
    assert len(ALL_CELLS) * len(TREE_TYPES) * NODES_PER_TREE == 80_000
    assert len(ALL_CELLS) - len(DEEP_CELLS) == 88
    assert ALL_CELLS[-len(DEEP_CELLS) :] == DEEP_CELLS


@pytest.mark.parametrize("tree_type", TREE_TYPES)
def test_sampled_nodes_are_400_distinct_resolved_nodes(tree_type):
    nodes = sample_nodes(tree_type)
    haps = all_haplotypes(tree_type)
    assert len(set(nodes)) == NODES_PER_TREE
    assert all(haps[n].is_resolved for n in nodes)


def test_the_node_sample_is_the_one_the_measurements_used():
    """The first nodes drawn with seed 20261206 (table-head4 and the committed results)."""
    assert sample_nodes("rcrs")[:5] == ("A13", "A15a", "A15a*", "A2+(64)+@153*2", "A2a")


def _tagged_position(tag: str) -> int:
    found = re.search(r":(\d+)", tag)
    assert found is not None, tag
    return int(found.group(1))


@pytest.mark.parametrize("cell", ["b1_other", "b1_hot", "b1_ct", "b2_mix", "b3_mix", "b3_hot"])
def test_a_perturbed_sample_differs_from_its_node_as_tagged(cell):
    node = sample_nodes("rcrs")[0]
    hap, tags = sample_haplotype("rcrs", cell, node)
    truth = all_haplotypes("rcrs")[node]
    changed = set(hap.substitutions) ^ set(truth.substitutions)
    tagged = {_tagged_position(tag) for tag in tags}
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


def test_the_deep_cells_are_50_base_reads_at_10x_and_20x():
    assert {(bam_cell(c).depth, bam_cell(c).read_length) for c in DEEP_CELLS} == {
        (10.0, 50),
        (20.0, 50),
    }
    assert not set(DEEP_CELLS) & set(D_CELLS)
    assert {c for c in DEEP_CELLS if bam_cell(c).damage_filter} == {
        "d_dmg30df_10x_50",
        "d_dmg30df_20x_50",
        "d_dmgtaildf_10x_50",
        "d_dmgtaildf_20x_50",
        "d_mix15df_20x_50",
    }


def test_the_tail_profile_decays_to_a_one_percent_floor_inside_the_read():
    """0.30 x 0.78^d from each end, and never under 1% (the non-UDG libraries of the I14
    diagnosis)."""
    rates = bam_cell("d_dmgtail_10x_50").damage_rates
    assert rates[0] == pytest.approx(0.30)
    assert rates[5] == pytest.approx(0.30 * 0.78**5)
    assert min(rates) == pytest.approx(0.01)
    assert len(rates) >= 50
    assert bam_cell("d_dmgtaildf_10x_50").damage_rates == rates
    assert bam_cell("d_dmg30_20x_50").damage_rates == bam_cell("d_dmg30_1x_50").damage_rates


def test_a_deep_cell_counts_in_its_own_row_not_the_depth_or_kind_rows():
    """So the 0.1x-5x rows and their kinds stay as docs/accuracy.md gives them."""
    assert groups("d_dmgtaildf_20x_50") == ("ALL", "deep dmgtaildf", "BAM all")
    assert groups("d_clean_10x_50") == ("ALL", "deep clean", "BAM all")
    assert groups("d_mix15_20x_50") == ("ALL", "deep mix15", "BAM all")


@pytest.mark.parametrize("tree_type", TREE_TYPES)
def test_the_guard_cells_minor_haplotype_is_a_sister_nodes(tree_type):
    """For every sampled node, a node sharing the parent of the node or of its nearest
    ancestor that has one, with a different haplotype; for the root, which has no sister,
    one of its children."""
    tree, haps = load_tree(tree_type), all_haplotypes(tree_type)
    for node in sample_nodes(tree_type):
        other = sister(tree_type, node)
        assert other != node and haps[other].is_resolved
        assert haps[other].substitutions != haps[node].substitutions
        parent = tree.nodes[other].parent
        assert parent in tree.ancestors_or_self(node) or parent == node


def test_the_guard_cell_reads_15_percent_from_the_sister(tmp_path):
    node = sample_nodes("rcrs")[3]
    path, hap = write_input(tmp_path, "g", "rcrs", "d_mix15_20x_50", node)
    assert hap == all_haplotypes("rcrs")[node]
    minor = all_haplotypes("rcrs")[sister("rcrs", node)]
    sites = sorted(set(minor.substitutions) - set(hap.substitutions))
    shown = total = 0
    with pysam.AlignmentFile(str(path)) as bam:
        for position, base in sites:
            columns = bam.count_coverage("chrM", position - 1, position, quality_threshold=0)
            counts = dict(zip("ACGT", (int(c[0]) for c in columns), strict=True))
            shown, total = shown + counts[base], total + sum(counts.values())
    assert sites and total
    assert 0.05 < shown / total < 0.3, (shown, total)
    filtered, _ = write_input(tmp_path, "f", "rcrs", "d_mix15df_20x_50", node)
    assert _reads(path) == _reads(filtered)
