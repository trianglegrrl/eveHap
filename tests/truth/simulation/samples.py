"""Which nodes are simulated, and what each cell does to a node's haplotype.

Everything is drawn from ``random.Random`` seeded by a string of the seed, tree, cell and node,
so a sample is the same whatever else runs and in whatever order.
"""

from __future__ import annotations

import dataclasses
import random
import re
from collections.abc import Callable
from functools import cache

from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence
from tests.truth.tree import load_tree

SEED = 20261206
NODES_PER_TREE = 400
#: Major clades the node sample is stratified by (an "other" stratum holds the rest)
CLADES = ("H", "R", "N", "M", "L6", "L5", "L4", "L3", "L2", "L1", "L0")
#: Recurrent sites used by the ``hot`` perturbations, and the derived base each one takes
HOTSPOT_DERIVED = {
    16519: "C",
    152: "C",
    195: "C",
    146: "C",
    16189: "C",
    16311: "C",
    16093: "C",
    150: "T",
    16129: "A",
    204: "C",
}
HOTSPOTS = tuple(HOTSPOT_DERIVED)
#: Regions of the ``c`` cells, as rCRS positions
REGIONS = {
    "c_hvs1": frozenset(range(16024, 16366)),
    "c_hvs12": frozenset(range(16024, 16570)) | frozenset(range(1, 577)),
    "c_coding": frozenset(range(577, 16024)),
}
#: Share of positions observed in the random-breadth cells
BREADTH = {"c_n50": 0.5, "c_n10": 0.10, "c_n2": 0.02}
RCRS_N_POSITION = 3107


def rng_for(tree_type: str, cell: str, node: str, seed: int = SEED) -> random.Random:
    return random.Random(f"{seed}|{tree_type}|{cell}|{node}")


@cache
def lineage(tree_type: str, name: str) -> frozenset[str]:
    return load_tree(tree_type).phylogenetic_ancestors_or_self(name)


def clade_of(tree_type: str, name: str) -> str:
    """The most specific of ``CLADES`` the node descends from, else ``other``."""
    found = lineage(tree_type, name)
    return next((clade for clade in CLADES if clade in found), "other")


@cache
def sample_nodes(tree_type: str, count: int = NODES_PER_TREE, seed: int = SEED) -> tuple[str, ...]:
    """``count`` resolved nodes: an equal share per clade, each share split evenly over the
    clade's depth terciles, the rest drawn from all remaining nodes."""
    rng = random.Random(f"{seed}-{tree_type}")
    tree = load_tree(tree_type)
    candidates = sorted(
        name
        for name, hap in all_haplotypes(tree_type).items()
        if hap.is_resolved and name in tree.nodes
    )
    strata: dict[str, list[str]] = {}
    for name in candidates:
        strata.setdefault(clade_of(tree_type, name), []).append(name)
    per_clade = count // len(strata)
    chosen: list[str] = []
    for clade in sorted(strata):
        names = sorted(strata[clade], key=lambda n: (len(lineage(tree_type, n)), n))
        k = min(len(names), per_clade)
        terciles = [names[i * len(names) // 3 : (i + 1) * len(names) // 3] for i in range(3)]
        for i, tercile in enumerate(terciles):
            take = k // 3 + (1 if i < k % 3 else 0)
            chosen += rng.sample(tercile, min(take, len(tercile)))
    rest = sorted(set(candidates) - set(chosen))
    chosen += rng.sample(rest, count - len(chosen))
    return tuple(sorted(chosen))


@cache
def branch_substitutions(tree_type: str) -> tuple[tuple[str, int, str], ...]:
    """(node, position, base reached) for every substitution between a node and its parent."""
    ref = rcrs_sequence()
    haps = all_haplotypes(tree_type)
    out = []
    for name, node in load_tree(tree_type).nodes.items():
        if node.parent is None or name not in haps or node.parent not in haps:
            continue
        before, after = dict(haps[node.parent].substitutions), dict(haps[name].substitutions)
        for pos in set(before) | set(after):
            x, y = before.get(pos, ref[pos - 1]), after.get(pos, ref[pos - 1])
            if x != y and y in "ACGT":
                out.append((name, pos, y))
    return tuple(sorted(out))


@cache
def informative_positions(tree_type: str) -> tuple[int, ...]:
    return tuple(sorted({pos for _, pos, _ in branch_substitutions(tree_type)}))


@cache
def _children(tree_type: str) -> dict[str, tuple[str, ...]]:
    out: dict[str, list[str]] = {}
    for name, node in sorted(load_tree(tree_type).nodes.items()):
        if node.parent is not None:
            out.setdefault(node.parent, []).append(name)
    return {parent: tuple(names) for parent, names in out.items()}


def sister(tree_type: str, node: str, seed: int = SEED) -> str:
    """The guard cells' minor haplotype (``grid.MINOR_FRACTIONS``): a resolved node sharing
    the parent of ``node``, or of its nearest ancestor that has one, whose substitutions
    differ from ``node``'s; for the root (RSRS's mtMRCA), which has no sister, one of its
    children. Drawn with the seed."""
    tree, haps = load_tree(tree_type), all_haplotypes(tree_type)
    own = haps[node].substitutions
    rng = random.Random(f"{seed}|{tree_type}|sister|{node}")

    def usable(names: tuple[str, ...], other_than: str) -> list[str]:
        return [
            name
            for name in names
            if name != other_than
            and name in haps
            and haps[name].is_resolved
            and haps[name].substitutions != own
        ]

    current = node
    while (parent := tree.nodes[current].parent) is not None:
        found = usable(_children(tree_type).get(parent, ()), current)
        if found:
            return rng.choice(found)
        current = parent
    found = usable(_children(tree_type).get(node, ()), node)
    if not found:
        raise ValueError(f"{node} has no sister or child node on the {tree_type} tree")
    return rng.choice(found)


def base_at(hap: Haplotype, pos: int) -> str:
    return dict(hap.substitutions).get(pos, rcrs_sequence()[pos - 1])


def with_base(hap: Haplotype, pos: int, base: str) -> Haplotype:
    subs = dict(hap.substitutions)
    if base == rcrs_sequence()[pos - 1]:
        subs.pop(pos, None)
    else:
        subs[pos] = base
    return dataclasses.replace(hap, substitutions=tuple(sorted(subs.items())))


Perturbation = Callable[[str, str, Haplotype, random.Random], tuple[Haplotype, str]]


def other_lineage_state(
    tree_type: str, node: str, hap: Haplotype, rng: random.Random
) -> tuple[Haplotype, str]:
    """A substitution from a branch outside the node's lineage."""
    deleted = set(hap.deletions)
    while True:
        owner, pos, base = rng.choice(branch_substitutions(tree_type))
        if owner in lineage(tree_type, node) or pos in deleted or base_at(hap, pos) == base:
            continue
        return with_base(hap, pos, base), f"other:{pos}{base}@{owner}"


def hotspot(
    tree_type: str, node: str, hap: Haplotype, rng: random.Random, exclude: tuple[int, ...] = ()
) -> tuple[Haplotype, str]:
    """A hotspot flipped: to rCRS if the node is derived there, else to the derived base."""
    pos = rng.choice([p for p in HOTSPOTS if p not in exclude and p not in hap.deletions])
    current, ref = base_at(hap, pos), rcrs_sequence()[pos - 1]
    base = ref if current != ref else HOTSPOT_DERIVED[pos]
    if base == current:
        base = HOTSPOT_DERIVED[pos]
    return with_base(hap, pos, base), f"hot:{pos}{base}"


def transition(
    tree_type: str, node: str, hap: Haplotype, rng: random.Random
) -> tuple[Haplotype, str]:
    """A C>T or G>A at a random position."""
    deleted = set(hap.deletions)
    while True:
        pos = rng.randrange(1, 16570)
        if pos == RCRS_N_POSITION or pos in deleted:
            continue
        current = base_at(hap, pos)
        if current == "C":
            return with_base(hap, pos, "T"), f"ct:{pos}T"
        if current == "G":
            return with_base(hap, pos, "A"), f"ct:{pos}A"


def _position(tag: str) -> int:
    found = re.match(r"\w+:(\d+)", tag)
    assert found is not None
    return int(found.group(1))


def sample_haplotype(tree_type: str, cell: str, node: str) -> tuple[Haplotype, tuple[str, ...]]:
    """The haplotype a cell's input is written from, and the perturbations made (``b``
    cells; every other cell writes the node's own haplotype)."""
    hap = all_haplotypes(tree_type)[node]
    rng = rng_for(tree_type, cell, node)
    tags: list[str] = []
    if cell == "b1_other":
        hap, tag = other_lineage_state(tree_type, node, hap, rng)
        tags.append(tag)
    elif cell == "b1_hot":
        hap, tag = hotspot(tree_type, node, hap, rng)
        tags.append(tag)
    elif cell in ("b1_ct", "b1_ct_bam30"):
        hap, tag = transition(tree_type, node, hap, rng)
        tags.append(tag)
    elif cell in ("b2_mix", "b3_mix"):
        used: list[int] = []
        for _ in range(2 if cell == "b2_mix" else 3):
            kind = rng.choice(("other", "hot", "ct"))
            if kind == "hot":
                hap, tag = hotspot(tree_type, node, hap, rng, tuple(used))
            elif kind == "other":
                hap, tag = other_lineage_state(tree_type, node, hap, rng)
            else:
                hap, tag = transition(tree_type, node, hap, rng)
            used.append(_position(tag))
            tags.append(tag)
    elif cell == "b3_hot":
        used = []
        for _ in range(3):
            hap, tag = hotspot(tree_type, node, hap, rng, tuple(used))
            used.append(_position(tag))
            tags.append(tag)
    return hap, tuple(tags)


def observed_positions(tree_type: str, cell: str, node: str) -> frozenset[int]:
    """The positions a ``c`` cell's input observes."""
    if cell in REGIONS:
        return REGIONS[cell]
    rng = rng_for(tree_type, cell, node)
    if cell == "c_array":
        wanted = rng.randint(2500, 4000)
        informative = list(informative_positions(tree_type))
        positions = set(rng.sample(informative, min(len(informative), int(wanted * 0.7))))
        while len(positions) < wanted:
            positions.add(rng.randrange(1, 16570))
        positions.discard(RCRS_N_POSITION)
        return frozenset(positions)
    share = BREADTH[cell]
    return frozenset(p for p in range(1, 16570) if rng.random() < share)
