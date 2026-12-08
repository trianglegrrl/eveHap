"""Score haplogroup calls against expected haplogroups on the tree that made them.

Each call is one of: exact, an ancestor of the expected node (a less specific call), a
descendant of it (more specific), a node on another lineage, or no call. Ancestry is read
from the tree's mt-MRCA node: the rcrs tree file is rooted at rCRS (H2a2a1), so the branches
from there to mt-MRCA are reversed in the file. An expected name
the tree does not hold, and a blank one, cannot be placed and are counted apart, outside
``n``. Rates carry a 95% Wilson score interval.
"""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Iterable
from enum import Enum
from typing import Any

from evehap.core.phylotree import PhyloNode, Phylotree

#: The two-sided 95% normal quantile
Z_95 = 1.959963984540054
#: Calls that are not a haplogroup
NO_CALL_NAMES = frozenset({"", "NA"})


class Outcome(Enum):
    """Where a call lies relative to the expected haplogroup."""

    EXACT = "exact"
    ANCESTOR = "ancestor"
    DESCENDANT = "descendant"
    OTHER = "other"
    NO_CALL = "no_call"
    EXPECTED_NOT_IN_TREE = "expected_not_in_tree"
    EXPECTED_BLANK = "expected_blank"


#: The outcomes counted in ``n``
SCORED = (Outcome.EXACT, Outcome.ANCESTOR, Outcome.DESCENDANT, Outcome.OTHER, Outcome.NO_CALL)


#: Names of the most recent common ancestor's node in the bundled trees (rcrs, rsrs)
MRCA_NAMES = ("mt-MRCA", "mtMRCA")


def scoring_root(tree: Phylotree) -> str | None:
    """The node ancestry is read from: the tree's mt-MRCA node, else None (the file's root)."""
    return next((name for name in MRCA_NAMES if tree.get_haplogroup(name) is not None), None)


def _true_path(tree: Phylotree, node: PhyloNode, root: str | None) -> list[PhyloNode]:
    """Nodes from ``root`` (the file's root when None) down to ``node``, inclusive, reading the
    tree as unrooted where the file is rooted elsewhere."""
    path = node.get_path_from_root()
    if root is None:
        return path
    top = tree.get_haplogroup(root)
    if top is None:
        raise ValueError(f"no node {root!r} to root the tree at")
    if top in path:
        return path[path.index(top) :]
    above = top.get_path_from_root()
    shared = 0  # the length of the path the two share from the file's root
    while shared < min(len(above), len(path)) and above[shared] is path[shared]:
        shared += 1
    # up from the root node to the deepest shared node, then down to ``node``
    return [*reversed(above[shared - 1 :]), *path[shared:]]


def score_call(
    tree: Phylotree, expected: str, called: str | None, root: str | None = None
) -> Outcome:
    """Place ``called`` against ``expected`` on ``tree``, with ancestry read from ``root`` (the
    file's root when None; see ``scoring_root``).

    A call the tree does not hold is on another lineage. ``None``, ``""`` and ``"NA"`` are
    no call.
    """
    if not expected.strip():
        return Outcome.EXPECTED_BLANK
    expected_node = tree.get_haplogroup(expected)
    if expected_node is None:
        return Outcome.EXPECTED_NOT_IN_TREE
    if called is None or called.strip() in NO_CALL_NAMES:
        return Outcome.NO_CALL
    called_node = tree.get_haplogroup(called)
    if called_node is None:
        return Outcome.OTHER
    if called_node is expected_node:
        return Outcome.EXACT
    if called_node in _true_path(tree, expected_node, root):
        return Outcome.ANCESTOR
    if expected_node in _true_path(tree, called_node, root):
        return Outcome.DESCENDANT
    return Outcome.OTHER


def wilson_interval(successes: int, n: int, z: float = Z_95) -> tuple[float, float]:
    """The Wilson score interval for ``successes`` of ``n``; NaNs when ``n`` is 0."""
    if n == 0:
        return (math.nan, math.nan)
    p = successes / n
    denominator = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denominator
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denominator
    return (max(0.0, centre - half), min(1.0, centre + half))


def summarise(outcomes: Iterable[Outcome]) -> dict[str, Any]:
    """Counts of each scored outcome, as a rate over ``n`` and as a share of every expected
    sample (``expected_total``, the not-in-tree ones included), each with a Wilson interval
    (None when the denominator is 0, so that the summary is plain JSON)."""
    counts = Counter(outcomes)
    n = sum(counts[o] for o in SCORED)
    total = sum(counts.values())

    def part(count: int, of: int) -> tuple[float | None, list[float] | None]:
        return (count / of, list(wilson_interval(count, of))) if of else (None, None)

    summary: dict[str, Any] = {
        "n": n,
        "expected_total": total,
        "expected_not_in_tree": counts[Outcome.EXPECTED_NOT_IN_TREE],
        "expected_blank": counts[Outcome.EXPECTED_BLANK],
        "outcomes": {},
    }
    for o in SCORED:
        rate, interval = part(counts[o], n)
        share, share_interval = part(counts[o], total)
        summary["outcomes"][o.value] = {
            "count": counts[o],
            "rate": rate,
            "wilson_95": interval,
            "share_of_expected": share,
            "share_of_expected_wilson_95": share_interval,
        }
    return summary
