"""Reading a mitoLeaf JSON tree file: what is wrong with one that is not a tree, in plain
words (TASKS.md B12).

A mitoLeaf node is an object with ``name`` and optional ``HG`` (text) and ``children``
(a list of nodes). Every node is a haplogroup, named once; ``root`` is reserved for the
root eveHap adds above the tree. A file that is a list, a scalar, a node of the wrong
type or nested too deeply gave Python's own message (``'list' object has no attribute
'get'``) or hit the recursion limit; ``load_tree_json`` checks the whole tree first,
without recursion.
"""

import json
from typing import Any, List, Optional, Set, Tuple

from evehap.core.unprintable import has_unprintable

#: Deepest node accepted, counting the top node as 1. The deepest path of the
#: PhyloTree-based trees is under 60 nodes; this leaves room and stays well below
#: Python's recursion limit, which the parser's recursion must not reach.
MAX_TREE_DEPTH = 300

#: Most nodes accepted: the mitoLeaf tree has 6,409 (2026-12); this leaves fifteen times
#: that. Counted as the JSON objects in the file (each node is one) before it is parsed:
#: a dense tree of 1.39M flat nodes in 64 MiB took 1.2 GB to parse and check (review-cc)
MAX_TREE_NODES = 100_000

#: What each JSON type is called in a message
JSON_TYPE_NAMES = {
    dict: "an object",
    list: "a list",
    str: "text",
    bool: "true or false",
    int: "a number",
    float: "a number",
    type(None): "null",
}

#: Fields of a node that hold text
TEXT_FIELDS = ("name", "HG")

#: Why a node's name holding a character ``has_unprintable`` names is refused, in JSON
#: and XML trees alike (review-cc)
UNPRINTABLE_NAME = "a name must not hold a control or format character"

#: The name of the root ``Phylotree.load_mitoleaf`` adds above the tree's top node: a
#: node of that name would take its place among the tree's nodes (review-w)
RESERVED_NAME = "root"


def load_tree_json(path: str) -> dict:
    """The top node of the mitoLeaf JSON tree in ``path``, checked.

    Raises:
        ValueError: If the file is not JSON, or not a mitoLeaf tree (says what is wrong)
    """
    with open(path, "rb") as handle:
        return tree_from_bytes(handle.read())


def tree_from_bytes(content: bytes) -> dict:
    """The top node of the mitoLeaf JSON tree ``content``, checked: what ``--tree``
    reads and ``evehap download`` accepts, refused in the same words (review-aa).

    Raises:
        ValueError: If it is not JSON, or not a mitoLeaf tree (says what is wrong)
    """
    if content.count(b"{") > MAX_TREE_NODES:  # each node is an object
        raise ValueError(f"the tree holds more than {MAX_TREE_NODES:,} nodes (JSON objects)")
    try:
        data = json.loads(content.decode("utf-8-sig"))  # a UTF-8 BOM is read past
    except RecursionError as e:
        raise ValueError("the JSON is nested too deeply to read") from e
    except json.JSONDecodeError as e:
        raise ValueError(f"not valid JSON: {e}") from e
    except UnicodeDecodeError as e:
        raise ValueError("not valid JSON: the file is not UTF-8 text") from e
    fault = tree_fault(data)
    if fault is not None:
        raise ValueError(fault)
    tree: dict = data  # tree_fault refuses anything but an object
    return tree


def tree_fault(data: Any) -> Optional[str]:
    """What is wrong with parsed JSON as a mitoLeaf tree (its shape, then its names);
    None if it is one."""
    if not isinstance(data, dict):
        return f"the top level is {_kind(data)}, not an object (a mitoLeaf node)"
    return _tree_fault(data) or _names_fault(data)


def _kind(value: Any) -> str:
    return JSON_TYPE_NAMES.get(type(value), type(value).__name__)


def _tree_fault(top: dict) -> Optional[str]:
    """What is wrong with the tree under ``top``, depth first; None if nothing."""
    pending: List[Tuple[Any, str, int]] = [(top, "", 1)]
    while pending:
        node, where, depth = pending.pop()
        label = _label(where)
        if not isinstance(node, dict):
            return f"{label} is {_kind(node)}, not an object"
        if depth > MAX_TREE_DEPTH:
            return f"the tree is nested deeper than {MAX_TREE_DEPTH} nodes"
        fault = _node_fault(node, label)
        if fault is not None:
            return fault
        children = node.get("children", [])
        prefix = f"{where}." if where else ""
        pending.extend(
            (child, f"{prefix}children[{index}]", depth + 1)
            for index, child in reversed(list(enumerate(children)))
        )
    return None


def _label(where: str) -> str:
    """How a message names the node at ``where`` (its path of children indices)."""
    return f"node {where}" if where else "the top node"


def _names_fault(top: dict) -> Optional[str]:
    """What is wrong with the names of a tree whose shape is right (``_tree_fault``), in
    file order: a name given twice or the reserved name, else no node named, else the
    first node without a name (blank counts); None if nothing. A repeated name would
    replace the earlier node's place in the tree; nodes without one all became the
    haplogroup ``unknown`` (review-w)."""
    seen: Set[str] = set()
    unnamed: Optional[str] = None
    pending: List[Tuple[dict, str]] = [(top, "")]
    while pending:
        node, where = pending.pop()
        name = node.get("name")
        if name is None or not name.strip():
            unnamed = where if unnamed is None else unnamed
        elif (fault := _name_fault(name)) is not None:
            return f"{_label(where)} is named {name!r}: {fault}"
        elif name == RESERVED_NAME:
            return f"{_label(where)} is named {name!r}, which eveHap keeps for the tree's root"
        elif name in seen:
            return f"the name {name!r} is given to more than one node"
        else:
            seen.add(name)
        prefix = f"{where}." if where else ""
        children = node.get("children", [])
        pending.extend(
            (child, f"{prefix}children[{i}]") for i, child in reversed(list(enumerate(children)))
        )
    if not seen:
        return "the tree holds no haplogroups: no node has a 'name'"
    if unnamed is not None:
        return f"{_label(unnamed)} has no 'name': every node is a haplogroup and needs one"
    return None


def _name_fault(name: str) -> Optional[str]:
    """What is wrong with a node's name as text: whitespace around it (``' L0'`` was a
    node apart from ``'L0'``, and ``' root '`` passed the reserved check: review-aa) or
    a control or format character (``has_unprintable``), which would reach the terminal
    or hide or reorder the name's text; None if nothing."""
    if name != name.strip():
        return "a name must not start or end with whitespace"
    if has_unprintable(name):
        return UNPRINTABLE_NAME
    return None


def _node_fault(node: dict, label: str) -> Optional[str]:
    """What is wrong with one node's own fields; None if nothing."""
    for field in TEXT_FIELDS:
        if field in node and not isinstance(node[field], str):
            return f"{field!r} of {label} is {_kind(node[field])}, not text"
    children = node.get("children", [])
    if not isinstance(children, list):
        return f"'children' of {label} is {_kind(children)}, not a list"
    return None
