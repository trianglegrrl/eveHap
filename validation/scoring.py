"""Score haplogroup calls against expected haplogroups on the tree that made them.

Each call is one of: exact, an ancestor of the expected node (a less specific call), a
descendant of it (more specific), a node on another lineage, or no call. An expected name
the tree does not hold cannot be placed and is counted apart, outside ``n``. Rates carry a
95% Wilson score interval.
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


#: The outcomes counted in ``n``
SCORED = (Outcome.EXACT, Outcome.ANCESTOR, Outcome.DESCENDANT, Outcome.OTHER, Outcome.NO_CALL)


def _is_ancestor(ancestor: PhyloNode, node: PhyloNode) -> bool:
    """True when ``ancestor`` is a strict ancestor of ``node``."""
    current = node.parent
    while current is not None:
        if current is ancestor:
            return True
        current = current.parent
    return False


def score_call(tree: Phylotree, expected: str, called: str | None) -> Outcome:
    """Place ``called`` against ``expected`` on ``tree``.

    A call the tree does not hold is on another lineage. ``None``, ``""`` and ``"NA"`` are
    no call.
    """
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
    if _is_ancestor(called_node, expected_node):
        return Outcome.ANCESTOR
    if _is_ancestor(expected_node, called_node):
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
    """Counts, rates and Wilson intervals of each scored outcome over ``n`` (None when
    ``n`` is 0, so that the summary is plain JSON)."""
    counts = Counter(outcomes)
    n = sum(counts[o] for o in SCORED)
    return {
        "n": n,
        "expected_not_in_tree": counts[Outcome.EXPECTED_NOT_IN_TREE],
        "outcomes": {
            o.value: {
                "count": counts[o],
                "rate": counts[o] / n if n else None,
                "wilson_95": list(wilson_interval(counts[o], n)) if n else None,
            }
            for o in SCORED
        },
    }
