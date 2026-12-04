"""Regression floors for degraded-input truth tests (TASKS.md A1, K1).

"The truth, an ancestor of it, or NA" is also what a classifier that always answers NA
gives. Each degraded test therefore also checks how many calls are exact, how many are
made at all, and how far above the truth its ancestor calls sit on average, against
floors set from what the classifier measured, with a small margin. The floors are
regression guards, not targets.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import NamedTuple

from tests.truth.tree import load_tree


class Placements(NamedTuple):
    """How a set of calls sits against the truth."""

    exact: int
    ancestor: int
    no_call: int
    #: Mean phylogenetic levels between the truth and the ancestor calls; 0.0 if none
    mean_levels_above: float

    @property
    def called(self) -> int:
        return self.exact + self.ancestor


def placements(tree_type: str, truths: Mapping[str, str], calls: Mapping[str, str]) -> Placements:
    """Count exact, ancestor and NA calls (keyed by sample id, like ``truths``); a call on
    another branch counts in none of them (tests assert there are none)."""
    tree = load_tree(tree_type)
    exact = no_call = 0
    levels = []
    for sample, truth in truths.items():
        call = calls[sample]
        lineage = tree.phylogenetic_ancestors_or_self(truth)
        if call == truth:
            exact += 1
        elif call == "NA":
            no_call += 1
        elif call in lineage:
            levels.append(len(lineage) - len(tree.phylogenetic_ancestors_or_self(call)))
    mean = sum(levels) / len(levels) if levels else 0.0
    return Placements(exact, len(levels), no_call, mean)
