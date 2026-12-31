"""The compiled engine of the node scorer: ``evehap._core.Scorer`` (TASKS.md R12,
``docs/design/rust-core.md``, "The scorer piece").

The boundary. In, once a process: a tree's tables (``KulczynskiScorer._tables``: for each
node its name, its path length and its scored states' places, weights and event-first
flags) and the back-off's tie tolerance. In, once a sample: its answer and its weight for
every informative state, its whole weight, and the evidence that scores a node expecting
nothing. Out: every node's score and evaluated count, and the scoring nodes ranked, as
four byte strings; no object is made for a node (TASKS.md R21), and the (name, score)
pairs are made in Python as they are read (``evehap.core.ranking``).
Nothing is called for a node.

The compiled object is not pickled: ``KulczynskiScorer`` drops it from its state, and each
process builds its own on first use.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import NamedTuple

from evehap.core.backoff import TIE_TOLERANCE

#: Said when the compiled module cannot be imported. Python's own message for a missing
#: file is "cannot import name '_core' from partially initialized module 'evehap' (most
#: likely due to a circular import)", which sends the reader the wrong way
NOT_BUILT = (
    "eveHap's compiled module evehap._core is missing or does not match this install; "
    "reinstall eveHap (pip install --force-reinstall evehap, or pip install -e . in a "
    "source checkout)"
)

# No engine stands in for it: EVEHAP_SCORER=python chooses the reference scorer of a whole
# install, and an install without its compiled module is not one
try:
    from evehap import _core
except ImportError as error:
    raise ImportError(NOT_BUILT) from error

#: A node as ``KulczynskiScorer._tables`` gives it (``evehap.core.scorer.NodeTable``)
Table = tuple[str, int, tuple[tuple[int, float, bool], ...]]


class NativeScores(NamedTuple):
    """One sample's scores: what ``evehap._core.Scorer.score`` returns, and the ranking
    made from it."""

    #: The nodes that score above zero as (name, score), in ``score_all``'s order
    ranked: Sequence[tuple[str, float]]
    #: Every node's score, in the tables' order: one native f64 a node
    scores: bytes
    #: Every node's evaluated count, in the tables' order: one native u64 a node
    evaluated: bytes
    #: The ranked nodes' indices in the tables, in ranked order: one native u64 each
    order: bytes
    #: The ranked nodes' tie groups, in ranked order: one native u64 each
    groups: bytes

    def node_scores(self) -> list[tuple[float, int]]:
        """Every node's (score, evaluated count), in the tables' order."""
        scores = memoryview(self.scores).cast("d")
        evaluated = memoryview(self.evaluated).cast("Q")
        return list(zip(scores, evaluated, strict=True))

    def placed(self) -> list[tuple[int, int]]:
        """Each ranked node's (index in the tables, tie group), best first."""
        order = memoryview(self.order).cast("Q")
        groups = memoryview(self.groups).cast("Q")
        return list(zip(order, groups, strict=True))


def build(tables: Sequence[Table], informative: int) -> _core.Scorer:
    """The compiled scorer of ``tables``, whose places index ``informative`` states.

    Raises:
        ValueError: If a state is placed outside the informative states
    """
    return _core.Scorer(tables, informative, TIE_TOLERANCE)


def rank(scored: Sequence[tuple[float, int, int, str]]) -> list[tuple[int, int]]:
    """The compiled engine's ranking of nodes scored as given, each (score, evaluated
    states, path length, name): best first, (the node's index in ``scored``, its tie
    group). What ``Scorer.score`` ranks its own scores with.

    Raises:
        ValueError: If a score is not a finite number
    """
    return _core.rank(scored, TIE_TOLERANCE)
