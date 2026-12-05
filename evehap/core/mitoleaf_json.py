"""Reading a mitoLeaf JSON tree file: what is wrong with one that is not a tree, in plain
words (TASKS.md B12).

A mitoLeaf node is an object with optional ``name`` and ``HG`` (text) and ``children``
(a list of nodes). A file that is a list, a scalar, a node of the wrong type or nested
too deeply gave Python's own message (``'list' object has no attribute 'get'``) or hit
the recursion limit; ``load_tree_json`` checks the whole tree first, without recursion.
"""

import json
from typing import Any, List, Optional, Tuple

#: Deepest node accepted, counting the top node as 1. The deepest path of the
#: PhyloTree-based trees is under 60 nodes; this leaves room and stays well below
#: Python's recursion limit, which the parser's recursion must not reach.
MAX_TREE_DEPTH = 300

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


def load_tree_json(path: str) -> dict:
    """The top node of the mitoLeaf JSON tree in ``path``, checked.

    Raises:
        ValueError: If the file is not JSON, or not a mitoLeaf tree (says what is wrong)
    """
    try:
        with open(path, encoding="utf-8") as handle:
            data = json.load(handle)
    except RecursionError as e:
        raise ValueError("the JSON is nested too deeply to read") from e
    except json.JSONDecodeError as e:
        raise ValueError(f"not valid JSON: {e}") from e
    if not isinstance(data, dict):
        raise ValueError(f"the top level is {_kind(data)}, not an object (a mitoLeaf node)")
    fault = _tree_fault(data)
    if fault is not None:
        raise ValueError(fault)
    return data


def _kind(value: Any) -> str:
    return JSON_TYPE_NAMES.get(type(value), type(value).__name__)


def _tree_fault(top: dict) -> Optional[str]:
    """What is wrong with the tree under ``top``, depth first; None if nothing."""
    pending: List[Tuple[Any, str, int]] = [(top, "", 1)]
    while pending:
        node, where, depth = pending.pop()
        label = f"node {where}" if where else "the top node"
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


def _node_fault(node: dict, label: str) -> Optional[str]:
    """What is wrong with one node's own fields; None if nothing."""
    for field in TEXT_FIELDS:
        if field in node and not isinstance(node[field], str):
            return f"{field!r} of {label} is {_kind(node[field])}, not text"
    children = node.get("children", [])
    if not isinstance(children, list):
        return f"'children' of {label} is {_kind(children)}, not a list"
    return None
