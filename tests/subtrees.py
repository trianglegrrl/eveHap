"""Subtrees of the bundled trees written as custom tree files, as a user exports one.

A subtree file holds one haplogroup of a bundled tree and everything below it, under
``<phylotree>``, without the path above it: its root is the bundled tree's root, but
the branches leading to its top node are not in the file.
"""

from __future__ import annotations

import xml.etree.ElementTree as ET
from functools import cache
from pathlib import Path

from evehap.core.roots import DATA_DIR

#: Root of each bundled tree, by its --tree-type
SOURCE_ROOTS = {"rcrs": "rCRS", "rsrs": "RSRS"}


@cache
def _bundled(tree_type: str) -> ET.Element:
    return ET.parse(DATA_DIR / "phylotree" / f"tree-{tree_type}.xml").getroot()


def write_subtree(tree_type: str, haplogroup: str, path: Path) -> Path:
    """Write ``haplogroup``'s subtree of the bundled ``tree_type`` tree to ``path``.

    Raises:
        KeyError: If the bundled tree has no such haplogroup
    """
    found = (e for e in _bundled(tree_type).iter("haplogroup") if e.get("name") == haplogroup)
    element = next(found, None)
    if element is None:
        raise KeyError(f"tree-{tree_type}.xml has no {haplogroup}")
    top = ET.Element("phylotree")
    top.append(element)
    ET.ElementTree(top).write(path, encoding="UTF-8", xml_declaration=True)
    return path
