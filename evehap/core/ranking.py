"""The scoring nodes of one sample in ``score_all``'s order, each (name, score) pair made
when it is read (TASKS.md R21).

The compiled engine ranks every node that scores, some 6,400 of a bundled tree, and
handed back a list of all of them as pairs. ``classify`` reads the first tie group, the
highest score, the called node's score and the first few other names
(``evehap.core.backoff``, ``evehap.core.reported``), so the list cost more to make than
everything read from it. A ``Ranking`` holds what the engine hands back as bytes (every
node's score, and the ranked nodes' indices and tie groups) and is a sequence of the same
pairs in the same order: a reader that goes through all of it gets what the list gave.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from typing import Any, overload


class Ranking(Sequence[tuple[str, float]]):
    """The nodes that score above zero as (name, score), best first."""

    __slots__ = ("_groups", "_index", "_names", "_order", "_scores")

    def __init__(
        self,
        names: Sequence[str],
        scores: bytes,
        order: bytes,
        groups: bytes,
        index: Mapping[str, int] | None = None,
    ) -> None:
        """
        Args:
            names: Every node's name, in the tables' order
            scores: Every node's score, in the tables' order: one native f64 a node
            order: The ranked nodes' indices in the tables, best first: one native u64 each
            groups: The ranked nodes' tie groups, in ranked order: one native u64 each
            index: Each name's place in ``names`` if the caller has it, else made when a
                score is first asked for by name
        """
        self._names = names
        self._scores = memoryview(scores).cast("d")
        self._order = memoryview(order).cast("Q")
        self._groups = memoryview(groups).cast("Q")
        self._index = index

    def __len__(self) -> int:
        return len(self._order)

    @overload
    def __getitem__(self, place: int) -> tuple[str, float]: ...

    @overload
    def __getitem__(self, place: slice) -> Sequence[tuple[str, float]]: ...

    def __getitem__(self, place: int | slice) -> Any:
        """The pair at ``place``; for a slice, the ranking itself if the slice is all of
        it, as ``score_all`` cuts to ``top_n``, else a list of the slice's pairs."""
        if isinstance(place, slice):
            places = range(len(self))[place]
            if places == range(len(self)):
                return self
            return [self._pair(self._order[at]) for at in places]
        return self._pair(self._order[place])

    def __iter__(self) -> Iterator[tuple[str, float]]:
        names, scores = self._names, self._scores
        for node in self._order:
            yield names[node], scores[node]

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, (Ranking, list, tuple)):
            return NotImplemented
        return len(self) == len(other) and all(a == b for a, b in zip(self, other, strict=True))

    __hash__ = None  # type: ignore[assignment]

    def __repr__(self) -> str:
        return repr(list(self))

    def _pair(self, node: int) -> tuple[str, float]:
        return self._names[node], self._scores[node]

    def tied(self) -> tuple[str, ...]:
        """The names of the first tie group, in order: the nodes within the tolerance of
        the highest score (``backoff._tied_names`` of the pairs)."""
        names = []
        for node, group in zip(self._order, self._groups, strict=True):
            if group:
                break
            names.append(self._names[node])
        return tuple(names)

    def best(self) -> float:
        """The highest score (``backoff.best_score`` of the pairs): the highest of the
        first tie group, whose first node may not be it.

        Raises:
            ValueError: If no node scores
        """
        first = []
        for node, group in zip(self._order, self._groups, strict=True):
            if group:
                break
            first.append(self._scores[node])
        return max(first)

    def score_of(self, name: str) -> float | None:
        """The score of the node ``name``; None if it is not ranked: it scores nothing,
        or is no node."""
        if self._index is None:
            self._index = {found: at for at, found in enumerate(self._names)}
        node = self._index.get(name)
        if node is None:
            return None
        score = self._scores[node]
        return score if score > 0 else None
