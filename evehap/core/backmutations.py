"""Back mutations that have nothing to revert, found once when a tree is loaded.

A back mutation (``X!``) undoes an earlier event on the path. When no earlier event on
the node's path touched that position (or insertion anchor), there is nothing to undo:
the RSRS tree writes ``16233C!`` six times and ``1438A!`` once this way. Replay reads
such a mark as setting its letter (``evehap.core.expected``); the list is kept on the
tree as metadata and shown by ``evehap info``, not raised as a warning on every load.
"""

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from evehap.core.phylotree import PhyloNode, Phylotree


def unresolved_back_mutations(tree: "Phylotree") -> tuple[tuple[str, str], ...]:
    """(haplogroup, notation) for each back mutation with no earlier event at its position.

    Args:
        tree: Loaded tree

    Returns:
        One entry per such poly, in depth-first order
    """
    found: list[tuple[str, str]] = []
    top = tree.root.children if tree.root else []
    stack: list[tuple[PhyloNode, frozenset[int]]] = [(node, frozenset()) for node in top]
    while stack:
        node, touched = stack.pop()
        for mutation in node.defining_mutations:
            if not mutation.is_scored:
                continue
            if mutation.is_backmutation and mutation.position not in touched:
                found.append((node.haplogroup, mutation.notation))
            touched = touched | {mutation.position}
        stack.extend((child, touched) for child in reversed(node.children))
    return tuple(found)
