"""Independent loader for the bundled PhyloTree XML files (does not import eveHap's parser)."""

from __future__ import annotations

import xml.etree.ElementTree as ET
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from types import MappingProxyType
from typing import Iterator, Mapping

from tests.truth.polys import Poly, PolyKind, UnrecognisedPolyError, parse_poly

DATA_DIR = Path(__file__).resolve().parents[2] / "evehap" / "data"
TREE_TYPES = ("rcrs", "rsrs")
#: Name of the most recent common ancestor in the bundled trees
MRCA_NAMES = ("mt-MRCA", "mtMRCA")


#: Typographic apostrophes in RSRS names (``M4’’67``); eveHap reports them as ASCII ``'``.
_APOSTROPHES = ("\u2018", "\u2019", "\u2032", "\u02bc")


def canonical_name(raw: str) -> str:
    """The name as eveHap reports it: no surrounding spaces, ASCII apostrophes."""
    name = raw.strip()
    for mark in _APOSTROPHES:
        name = name.replace(mark, "'")
    return name


def tree_path(tree_type: str) -> Path:
    return DATA_DIR / "phylotree" / f"tree-{tree_type}.xml"


@dataclass(frozen=True)
class TreeNode:
    name: str
    parent: str | None
    polys: tuple[Poly, ...]
    depth: int


@dataclass(frozen=True)
class TruthTree:
    tree_type: str
    root: str
    nodes: Mapping[str, TreeNode]

    def path(self, name: str) -> tuple[TreeNode, ...]:
        """Nodes from the root down to ``name``, inclusive."""
        chain = []
        current: str | None = name
        while current is not None:
            node = self.nodes[current]
            chain.append(node)
            current = node.parent
        return tuple(reversed(chain))

    def path_polys(self, name: str) -> tuple[Poly, ...]:
        return tuple(poly for node in self.path(name) for poly in node.polys)

    def ancestors_or_self(self, name: str) -> frozenset:
        return frozenset(node.name for node in self.path(name))

    def phylogenetic_ancestors_or_self(self, name: str) -> frozenset:
        """Ancestors of ``name`` with the tree rooted at its most recent common ancestor.

        The rCRS tree is written rooted at rCRS (H2a2a1), so the written path from the top
        down to mt-MRCA runs against descent: L3 is written under N, but N descends from L3.
        """
        path = [node.name for node in self.path(name)]
        spine = [node.name for node in self.path(self.mrca)]
        shared = 0
        while shared < min(len(path), len(spine)) and path[shared] == spine[shared]:
            shared += 1
        return frozenset(path[shared - 1 :] + spine[shared - 1 :])

    @property
    def mrca(self) -> str:
        """The most recent common ancestor's node name."""
        names = [n for n in MRCA_NAMES if n in self.nodes]
        if len(names) != 1:
            raise ValueError(f"expected one of {MRCA_NAMES} in {self.tree_type}, found {names}")
        return names[0]

    def kind_counts(self) -> Counter:
        return Counter(poly.kind for node in self.nodes.values() for poly in node.polys)


def _walk(element: ET.Element, parent: str | None, depth: int) -> Iterator[tuple]:
    """Yield (name, parent, raw poly strings, depth) for every haplogroup element."""
    details = element.find("details")
    raws = tuple(
        p.text.strip()
        for p in (details.findall("poly") if details is not None else ())
        if p.text and p.text.strip()
    )
    name = canonical_name(element.get("name"))
    yield name, parent, raws, depth
    for child in element.findall("haplogroup"):
        yield from _walk(child, name, depth + 1)


def _parse_all(raws: tuple[str, ...], node: str, bad: list) -> tuple[Poly, ...]:
    parsed = []
    for raw in raws:
        try:
            parsed.append(parse_poly(raw))
        except UnrecognisedPolyError:
            bad.append(f"{node}: {raw}")
    return tuple(parsed)


@lru_cache(maxsize=None)
def load_tree(tree_type: str) -> TruthTree:
    """Load a bundled tree; raise if any poly is not one of the named kinds."""
    root_elements = ET.parse(tree_path(tree_type)).getroot().findall("haplogroup")
    if len(root_elements) != 1:
        raise ValueError(f"expected one root haplogroup, found {len(root_elements)}")
    nodes = {}
    bad: list = []
    for name, parent, raws, depth in _walk(root_elements[0], None, 0):
        if name in nodes:
            raise ValueError(f"duplicate haplogroup name {name!r} in {tree_type}")
        nodes[name] = TreeNode(name, parent, _parse_all(raws, name, bad), depth)
    if bad:
        raise UnrecognisedPolyError(f"{len(bad)} unrecognised polys: {bad[:10]}")
    known = set(PolyKind)
    assert all(p.kind in known for n in nodes.values() for p in n.polys)
    root = canonical_name(root_elements[0].get("name"))
    return TruthTree(tree_type, root, MappingProxyType(nodes))
