"""Microarray input on the bundled trees.

The microarray adapter does not know the reference base; the classifier must compare a
genotype with rCRS, not with the adapter's placeholder, or an rCRS sample shows no
reference evidence and is NA (reviewer finding on b9115c5).
"""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import pytest

from tests.truth.cli import classify
from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence
from tests.truth.tree import load_tree

# Positions on the simulated chip: a spread of the tree's substitution sites, as a
# 23andMe-style mtDNA panel of a few hundred probes would have, plus the sites defining
# the sample's own path (a haplogroup panel is designed around them)
CHIP_SITES = 600


@lru_cache(maxsize=None)
def _chip_positions(tree_type: str) -> tuple[int, ...]:
    sites = sorted(
        {pos for hap in all_haplotypes(tree_type).values() for pos, _ in hap.substitutions}
    )
    step = max(1, len(sites) // CHIP_SITES)
    return tuple(sites[::step][:CHIP_SITES])


def _write_array(path: Path, hap: Haplotype, positions: tuple[int, ...]) -> Path:
    """23andMe-format genotypes of ``hap`` at ``positions`` (deleted positions left out)."""
    rcrs = rcrs_sequence()
    substituted = dict(hap.substitutions)
    deleted = set(hap.deletions)
    lines = ["# rsid\tchromosome\tposition\tgenotype"]
    for pos in positions:
        if pos not in deleted:
            lines.append(f"rs{pos}\tMT\t{pos}\t{substituted.get(pos, rcrs[pos - 1])}")
    path.write_text("\n".join(lines) + "\n")
    return path


def _path_sites(tree_type: str, node: str) -> tuple[int, ...]:
    """Substitution sites of the node and of every ancestor (its parent's included)."""
    haps = all_haplotypes(tree_type)
    names = load_tree(tree_type).phylogenetic_ancestors_or_self(node)
    return tuple(pos for name in names for pos, _ in haps[name].substitutions)


def _chip(tmp_path: Path, tree_type: str, node: str) -> Path:
    positions = tuple(sorted({*_chip_positions(tree_type), *_path_sites(tree_type, node)}))
    return _write_array(tmp_path / "s.txt", all_haplotypes(tree_type)[node], positions)


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_rcrs_genotypes_on_a_chip_are_h2a2a1(tmp_path, tree_type):
    """Its own branch is 263A (H2a2a has 263G): read against rCRS, not a placeholder."""
    row = classify([_chip(tmp_path, tree_type, "H2a2a1")], tree_type).rows[0]
    assert row.haplogroup == "H2a2a1", row


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_rcrs_genotypes_without_the_branch_site_back_off(tmp_path, tree_type):
    """The spread alone does not probe 263: the call is an ancestor, not NA."""
    hap = all_haplotypes(tree_type)["H2a2a1"]
    positions = tuple(p for p in _chip_positions(tree_type) if p != 263)
    row = classify([_write_array(tmp_path / "s.txt", hap, positions)], tree_type).rows[0]
    assert row.haplogroup in load_tree(tree_type).phylogenetic_ancestors_or_self("H2a2a1")
    assert row.haplogroup != "NA", row


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("node", ["J1c2", "U5a1", "L3e1", "H1"])
def test_chip_call_is_the_node_or_an_ancestor(tmp_path, tree_type, node):
    """Never NA or another branch. H1 is called H: 3010A recurs (H105a), and the nodes
    tied with H1 on the chip's sites have their common ancestor at H."""
    row = classify([_chip(tmp_path, tree_type, node)], tree_type).rows[0]
    assert row.haplogroup in load_tree(tree_type).phylogenetic_ancestors_or_self(node), row
    assert row.haplogroup != "NA", row
