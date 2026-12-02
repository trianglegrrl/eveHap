"""Seeded choice of truth nodes for the regression tests."""

from __future__ import annotations

import random
from collections import Counter
from functools import lru_cache

from tests.truth.haplotype import Haplotype, all_haplotypes
from tests.truth.polys import PolyKind
from tests.truth.tree import load_tree

#: Named backbone nodes asserted on both trees.
BACKBONE = ("L0", "L3", "M", "N", "R", "H", "H1", "U5b1", "B4", "J1c2", "K1a")
SEED = 20261202
RANDOM_PER_TREE = 30
#: Input formats in the regression sample.
FORMATS = ("vcf", "fasta", "bam")

_SUBSTITUTIONS = frozenset({PolyKind.SUBSTITUTION, PolyKind.BACK_SUBSTITUTION})


def _signature(hap: Haplotype) -> tuple:
    return (hap.substitutions, hap.deletions, hap.insertions)


@lru_cache(maxsize=None)
def _signature_counts(tree_type: str) -> Counter:
    return Counter(_signature(h) for h in all_haplotypes(tree_type).values())


def is_simple_node(tree_type: str, name: str) -> bool:
    """Substitutions only on the whole path, no back mutation on the node's own branch,
    every poly replayable, and a haplotype that no other node of the tree shares."""
    tree = load_tree(tree_type)
    node = tree.nodes[name]
    hap = all_haplotypes(tree_type)[name]
    return (
        bool(node.polys)
        and all(p.kind == PolyKind.SUBSTITUTION for p in node.polys)
        and all(p.kind in _SUBSTITUTIONS for p in tree.path_polys(name))
        and hap.is_resolved
        and _signature_counts(tree_type)[_signature(hap)] == 1
    )


@lru_cache(maxsize=None)
def random_simple_nodes(tree_type: str, count: int = RANDOM_PER_TREE) -> tuple[str, ...]:
    tree = load_tree(tree_type)
    candidates = sorted(n for n in tree.nodes if n not in BACKBONE and is_simple_node(tree_type, n))
    return tuple(sorted(random.Random(f"{SEED}-{tree_type}").sample(candidates, count)))


#: (tree, format, node) cases in the regression sample that are wrong today because of a known
#: defect. The regression test skips them; ``test_known_defects_regression.py`` asserts the
#: correct call under ``xfail(strict=True)`` so the fix has to remove both entries.
KNOWN_WRONG = {
    ("rsrs", "vcf", "L3"): "A16",
    ("rsrs", "fasta", "L3"): "A16",
    ("rsrs", "bam", "L3"): "A16",
    ("rcrs", "fasta", "B4"): "A13",
    ("rsrs", "fasta", "B4"): "A13",
}


def regression_nodes(tree_type: str) -> tuple[str, ...]:
    return BACKBONE + random_simple_nodes(tree_type)
