"""A call against the truth in the detail the depth report needs: the simulation's own
outcome (``tests.truth.outcome.score_call``), with an ancestor's distance in steps and a
wrong call split into a descendant of the truth and another lineage.

- ``exact``, ``ancestor``, ``NA``: as ``score_call``.
- ``descendant``: ``score_call``'s ``wrong`` for a node below the truth that the sample
  does not show (a call deeper than the sample supports).
- ``wrong lineage``: every other ``wrong``: a node that is neither, or a name the tree
  does not hold.
- ``error``: the sample was not classified.
"""

from __future__ import annotations

from tests.truth.haplotype import Haplotype
from tests.truth.outcome import Outcome, _lineage, _spellings, score_call
from tests.truth.tree import load_tree

EXACT, ANCESTOR, DESCENDANT, NO_CALL, WRONG_LINEAGE, ERROR = (
    "exact",
    "ancestor",
    "descendant",
    "NA",
    "wrong lineage",
    "error",
)
CLASSES = (EXACT, ANCESTOR, DESCENDANT, NO_CALL, WRONG_LINEAGE, ERROR)
#: The classes ``tests.truth.outcome`` counts as wrong
WRONG = (DESCENDANT, WRONG_LINEAGE)
#: eveHap's call when a sample could not be classified (``tests.truth.simulation.run``)
ERROR_CALL = "ERROR"


def steps_above(tree_type: str, truth: str, call: str) -> int:
    """Phylogenetic levels from ``truth`` up to its ancestor ``call``: the fewest over the
    nodes the tree spells as either."""
    found = [
        len(_lineage(tree_type, t)) - len(_lineage(tree_type, alias))
        for t in _spellings(tree_type, truth)
        for alias in _spellings(tree_type, call)
        if alias in _lineage(tree_type, t)
    ]
    return min(found)


def detail(tree_type: str, truth: str, call: str, sample: Haplotype) -> tuple[str, int]:
    """(class of ``call`` against ``truth``, steps above it for an ancestor, else 0).
    ``sample`` is the haplotype the input was written from."""
    if call == ERROR_CALL:
        return ERROR, 0
    outcome = score_call(tree_type, truth, call, sample)
    if outcome is Outcome.ANCESTOR:
        return ANCESTOR, steps_above(tree_type, truth, call)
    if outcome is not Outcome.WRONG:
        return outcome.value, 0
    below = call in load_tree(tree_type).nodes and any(
        t in _lineage(tree_type, call) for t in _spellings(tree_type, truth)
    )
    return (DESCENDANT if below else WRONG_LINEAGE), 0
