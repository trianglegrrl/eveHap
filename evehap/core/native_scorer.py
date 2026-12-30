"""The compiled engine of the node scorer: ``evehap._core.Scorer`` (TASKS.md R12,
``docs/design/rust-core.md``, "The scorer piece").

The boundary. In, once a process: a tree's tables (``KulczynskiScorer._tables``: for each
node its name, its path length and its scored states' places, weights and event-first
flags) and the back-off's tie tolerance. In, once a sample: its answer and its weight for
every informative state, its whole weight, and the evidence that scores a node expecting
nothing. Out: every node's score and evaluated count, and the scoring nodes ranked.
Nothing is called for a node.

The compiled object is not pickled: ``KulczynskiScorer`` drops it from its state, and each
process builds its own on first use.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import NamedTuple

from evehap import _core
from evehap.core.backoff import TIE_TOLERANCE

#: A node as ``KulczynskiScorer._tables`` gives it (``evehap.core.scorer.NodeTable``)
Table = tuple[str, int, tuple[tuple[int, float, bool], ...]]


class NativeScores(NamedTuple):
    """What ``evehap._core.Scorer.score`` returns for one sample."""

    #: The nodes that score above zero as (name, score), in ``score_all``'s order
    ranked: list[tuple[str, float]]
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
