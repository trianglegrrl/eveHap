"""A tree's ancestry as the back-off reads it: rooted at the most recent common ancestor.

"Ancestor" is meant phylogenetically: the rCRS tree file is written rooted at rCRS, so on
its path from the top down to mt-MRCA each node's parent is the node below it
(``phylogenetic_parents``). Moved out of ``evehap.core.backoff``, which re-exports every
name here (TASKS.md I4, A42).
"""

from collections.abc import Mapping, Sequence
from types import MappingProxyType

from evehap.core.branch_evidence import _BASES, ExpectedStates, StateKey
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.roots import rcrs_sequence, rsrs_root_sequence


def _rsrs_states() -> frozenset[StateKey]:
    """The RSRS root's substitutions against rCRS."""
    rcrs, rsrs = rcrs_sequence(), rsrs_root_sequence()
    return frozenset(
        (i + 1, base)
        for i, (ref, base) in enumerate(zip(rcrs, rsrs, strict=True))
        if ref != base and ref in _BASES and base in _BASES
    )


def rsrs_nodes(tree: Phylotree, expected: ExpectedStates) -> list[PhyloNode]:
    """The nodes whose substitutions are exactly the RSRS root's. A tree without one (a
    custom or exported subtree) is rooted at its own top node (TASKS.md E8)."""
    rsrs = _rsrs_states()
    return [
        node
        for node in tree.nodes.values()
        if {(p, k) for p, k in expected(node) if k in _BASES} == rsrs
    ]


def _phylogenetic_root(tree: Phylotree, expected: ExpectedStates) -> PhyloNode:
    """The node whose substitutions are exactly the RSRS root's (the deepest if several),
    or the tree's own top node if none is."""
    matches = rsrs_nodes(tree, expected)
    top = tree.get_root()
    if not matches:
        if top is None:
            raise ValueError("the tree has no root")
        return top
    return max(matches, key=lambda n: len(n.get_path_from_root()))


def phylogenetic_parents(tree: Phylotree, expected: ExpectedStates) -> Mapping[str, str | None]:
    """Each node's parent when the tree is rooted at the most recent common ancestor.

    The rCRS tree is written rooted at rCRS (H2a2a1): its path from the top down to
    mt-MRCA runs against the direction of descent, so on that path each node's parent is
    the node below it. A tree already rooted at the RSRS is returned as written.
    """
    parents: dict[str, str | None] = {
        name: node.parent.haplogroup if node.parent is not None else None
        for name, node in tree.nodes.items()
    }
    root = _phylogenetic_root(tree, expected)
    spine = [node.haplogroup for node in root.get_path_from_root()]
    # Consecutive pairs: spine[1:] is one shorter by design
    for upper, lower in zip(spine, spine[1:], strict=False):
        parents[upper] = lower
    parents[root.haplogroup] = None
    return MappingProxyType(parents)


def _lineage(name: str, parents: Mapping[str, str | None]) -> list[str]:
    """``name`` and its ancestors, root first."""
    chain: list[str] = []
    current: str | None = name
    while current is not None:
        chain.append(current)
        current = parents[current]
    return chain[::-1]


def common_ancestor(names: Sequence[str], parents: Mapping[str, str | None]) -> str:
    """The deepest node that is an ancestor of (or is) every node named.

    Raises:
        ValueError: If no names are given, or they share no ancestor
    """
    if not names:
        raise ValueError("no nodes to find a common ancestor of")
    shared = _lineage(names[0], parents)
    for name in names[1:]:
        lineage = set(_lineage(name, parents))
        shared = [n for n in shared if n in lineage]
    if not shared:
        raise ValueError("the nodes share no ancestor")
    return shared[-1]


def _below(name: str, parents: Mapping[str, str | None]) -> list[str]:
    """Every node below ``name``."""
    children: dict[str, list[str]] = {}
    for child, parent in parents.items():
        if parent is not None:
            children.setdefault(parent, []).append(child)
    found: list[str] = []
    stack = list(children.get(name, ()))
    while stack:
        node = stack.pop()
        found.append(node)
        stack.extend(children.get(node, ()))
    return found
