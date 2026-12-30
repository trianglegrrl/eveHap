"""The two engines of the node scorer compared on what a run scores (TASKS.md R12).

``docs/design/rust-core.md``, "What equal means": on every sample, every node's score
equal by the bits of its f64, every evaluated count equal, the rank order and each node's
tie group equal. ``comparing`` holds a run to that: while it is open, every profile a
scorer of this process is asked to score is scored by both engines, node by node, and the
tally counts what was compared and names what differed. It changes no result.

Used by ``tests/test_scorer_engines.py``, ``tests/installed`` (so each wheel is compared
on its own platform) and ``scripts/compare_scorer_engines.py``. Nothing on the calling
path imports it.
"""

from __future__ import annotations

import contextlib
import struct
from collections.abc import Iterator

from evehap.core.profile import AlleleProfile
from evehap.core.scorer import KulczynskiScorer, rank_scored

#: A node's answer: its score's bits, its evaluated count, and its rank and tie group
#: (both None for a node that does not score)
Answer = tuple[int, int, int | None, int | None]


class Tally:
    """What a comparison covered and what it found."""

    def __init__(self) -> None:
        #: Profiles scored (a sample is scored again for its minor haplotype, and once
        #: more where a deletion has to be placed)
        self.profiles = 0
        #: Scorings compared: a profile on a tree with two scorers counts twice
        self.scorings = 0
        #: Node scores compared
        self.node_scores = 0
        #: Each difference, as ``sample: node: python (...) rust (...)``
        self.differing: list[str] = []


def _bits(score: float) -> int:
    (bits,) = struct.unpack("<Q", struct.pack("<d", score))
    return int(bits)


def _answers(
    names: list[str],
    scored: list[tuple[float, int]],
    placed: dict[str, tuple[int | None, int | None]],
) -> dict[str, Answer]:
    unranked: tuple[int | None, int | None] = (None, None)
    found: dict[str, Answer] = {}
    for name, (score, evaluated) in zip(names, scored, strict=True):
        rank, group = placed.get(name, unranked)
        found[name] = (_bits(score), evaluated, rank, group)
    return found


def rust_answers(scorer: KulczynskiScorer, profile: AlleleProfile) -> dict[str, Answer]:
    """Every node's answer for ``profile`` by the compiled engine, by node name."""
    names = [name for name, _, _ in scorer._tables()]
    native = scorer._native_scores(profile)
    placed: dict[str, tuple[int | None, int | None]] = {
        names[index]: (rank, group) for rank, (index, group) in enumerate(native.placed())
    }
    return _answers(names, native.node_scores(), placed)


def python_answers(scorer: KulczynskiScorer, profile: AlleleProfile) -> dict[str, Answer]:
    """Every node's answer for ``profile`` by the Python engine, by node name."""
    names = [name for name, _, _ in scorer._tables()]
    every = scorer._all_node_scores(profile)
    ranked = rank_scored([entry for entry in every if entry[0] > 0])
    placed: dict[str, tuple[int | None, int | None]] = {
        entry[3]: (rank, group) for rank, (group, entry) in enumerate(ranked)
    }
    return _answers(names, [(score, evaluated) for score, evaluated, _, _ in every], placed)


def compare(scorer: KulczynskiScorer, profile: AlleleProfile, tally: Tally) -> None:
    """Add the comparison of the two engines on ``profile`` to ``tally``."""
    by_python = python_answers(scorer, profile)
    by_rust = rust_answers(scorer, profile)
    tally.scorings += 1
    tally.node_scores += len(by_python)
    for name in sorted(by_python.keys() | by_rust.keys()):
        if by_python.get(name) != by_rust.get(name):
            tally.differing.append(
                f"{profile.sample_id}: {name}: python {by_python.get(name)} "
                f"rust {by_rust.get(name)}"
            )


@contextlib.contextmanager
def comparing() -> Iterator[Tally]:
    """While open, every ``score_all`` of this process also compares the two engines on
    its profile, and the tally given counts it. A scorer whose weights are derived from
    its tree is compared with its unweighted twin as well, since a classifier holds both
    and chooses by read depth (TASKS.md A35). Not for use from several threads."""
    tally = Tally()
    twins: dict[int, KulczynskiScorer] = {}
    score_all = KulczynskiScorer.score_all

    def compared(
        self: KulczynskiScorer, profile: AlleleProfile, top_n: int = 10
    ) -> list[tuple[str, float]]:
        tally.profiles += 1
        compare(self, profile, tally)
        if self.weights_derived:
            if id(self) not in twins:
                twins[id(self)] = self.unweighted()
            compare(twins[id(self)], profile, tally)
        return score_all(self, profile, top_n)

    KulczynskiScorer.score_all = compared  # type: ignore[method-assign]
    try:
        yield tally
    finally:
        KulczynskiScorer.score_all = score_all  # type: ignore[method-assign]
