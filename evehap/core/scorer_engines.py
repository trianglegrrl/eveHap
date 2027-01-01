"""The two engines of the node scorer compared on what a run scores (TASKS.md R12).

``docs/design/rust-core.md``, "What equal means": on every sample, every node's score
equal by the bits of its f64, every evaluated count equal, the rank order and each node's
tie group equal, and the list ``score_all`` returns equal, name by name and score by
score to the bit. ``comparing`` holds a run to that: while it is open, every profile a
scorer of this process is asked to score is scored by both engines, node by node, and the
tally counts what was compared and names what differed. It changes no result.

Each engine is compared on answers it works out from the profile itself. A run may hand
``score_all`` answers of its own (``Classifier`` does, since TASKS.md R15), so the list the
run is returned is compared too, with the list its own engine makes from the profile, cut
to the same ``top_n``: answers that are not the profile's are wrong alike in both engines
and would otherwise pass.

The list is compared as well as the nodes because the Rust engine hands it over apart
from them (``NativeScores.ranked``, built at the boundary in
``crates/evehap-python/src/lib.rs``), and it is what a call is made from.

Used by ``tests/test_scorer_engines.py``, ``tests/installed`` (so each wheel is compared
on its own platform) and ``scripts/compare_scorer_engines.py``. Nothing on the calling
path imports it.
"""

from __future__ import annotations

import contextlib
import struct
from collections import Counter
from collections.abc import Iterator, Sequence
from itertools import zip_longest
from typing import NamedTuple

from evehap.core.profile import AlleleProfile
from evehap.core.scorer import PYTHON, RUST, KulczynskiScorer, rank_scored
from evehap.core.state_answers import SampleAnswers

#: A node's answer: its score's bits, its evaluated count, and its rank and tie group
#: (both None for a node that does not score)
Answer = tuple[int, int, int | None, int | None]
#: What each part of an ``Answer`` is called in ``Tally.kinds``
ANSWER_KINDS = ("score", "evaluated", "rank", "tie group")
#: The kind of a node only one engine names
NODE = "node"
#: The kind of an entry of the list ``score_all`` returns
RANKED = "ranked"
#: The kind of an entry of the list a run's ``score_all`` was returned
RETURNED = "returned"


class Scored(NamedTuple):
    """What one engine gives for a profile."""

    #: The engine: ``RUST`` or ``PYTHON``
    engine: str
    #: Every node's answer, by node name
    answers: dict[str, Answer]
    #: The list ``score_all`` returns, whole: (name, the score's bits), best first
    ranked: list[tuple[str, int]]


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
        #: Entries of the list ``score_all`` returns compared
        self.ranked = 0
        #: Entries of the lists a run's ``score_all`` was returned compared (``comparing``)
        self.returned = 0
        #: Each difference, as ``sample: node: python (...) rust (...)`` for a node,
        #: ``sample: ranked[place]: python (...) rust (...)`` for an entry of the list, and
        #: ``sample: returned[place]: score_all (...) rust (...)`` for an entry of the list
        #: a run was returned, with the engine the run scored with
        self.differing: list[str] = []
        #: The differences by kind: ``ANSWER_KINDS`` and ``NODE`` for a node, which counts
        #: once for each part that differs, ``RANKED`` for an entry of the list, and
        #: ``RETURNED`` for an entry of the list a run was returned
        self.kinds: Counter[str] = Counter()
        #: The engines whose answers were compared
        self.engines: set[str] = set()
        #: The engines of the scorers the run itself scored with (``comparing``)
        self.calling: set[str] = set()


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


def rust_scored(scorer: KulczynskiScorer, profile: AlleleProfile) -> Scored:
    """What the compiled engine gives for ``profile``: one scoring."""
    names = [name for name, _, _ in scorer._tables()]
    native = scorer._native_scores(profile)
    placed: dict[str, tuple[int | None, int | None]] = {
        names[index]: (rank, group) for rank, (index, group) in enumerate(native.placed())
    }
    ranked = [(name, _bits(score)) for name, score in native.ranked]
    return Scored(RUST, _answers(names, native.node_scores(), placed), ranked)


def python_scored(scorer: KulczynskiScorer, profile: AlleleProfile) -> Scored:
    """What the Python engine gives for ``profile``: one scoring. The list is built as
    ``KulczynskiScorer.score_all`` builds it, before it is cut to ``top_n``."""
    names = [name for name, _, _ in scorer._tables()]
    every = scorer._all_node_scores(profile)
    in_order = rank_scored([entry for entry in every if entry[0] > 0])
    placed: dict[str, tuple[int | None, int | None]] = {
        entry[3]: (rank, group) for rank, (group, entry) in enumerate(in_order)
    }
    ranked = [(name, _bits(score)) for _, (score, _, _, name) in in_order]
    answers = _answers(names, [(score, evaluated) for score, evaluated, _, _ in every], placed)
    return Scored(PYTHON, answers, ranked)


def rust_answers(scorer: KulczynskiScorer, profile: AlleleProfile) -> dict[str, Answer]:
    """Every node's answer for ``profile`` by the compiled engine, by node name."""
    return rust_scored(scorer, profile).answers


def python_answers(scorer: KulczynskiScorer, profile: AlleleProfile) -> dict[str, Answer]:
    """Every node's answer for ``profile`` by the Python engine, by node name."""
    return python_scored(scorer, profile).answers


def _node_kinds(by_python: Answer | None, by_rust: Answer | None) -> list[str]:
    """The kinds in which two answers for one node differ; none if they are equal."""
    if by_python is None or by_rust is None:
        return [] if by_python == by_rust else [NODE]
    return [
        kind
        for kind, ours, theirs in zip(ANSWER_KINDS, by_python, by_rust, strict=True)
        if ours != theirs
    ]


def compare(scorer: KulczynskiScorer, profile: AlleleProfile, tally: Tally) -> dict[str, Scored]:
    """Add the comparison of the two engines on ``profile`` to ``tally``: every node's
    answer, and the list ``score_all`` returns, place by place. Gives what each engine
    made, by engine."""
    by_python = python_scored(scorer, profile)
    by_rust = rust_scored(scorer, profile)
    tally.engines.update((by_python.engine, by_rust.engine))
    tally.scorings += 1
    tally.node_scores += len(by_python.answers)
    tally.ranked += len(by_python.ranked)
    for name in sorted(by_python.answers.keys() | by_rust.answers.keys()):
        ours, theirs = by_python.answers.get(name), by_rust.answers.get(name)
        kinds = _node_kinds(ours, theirs)
        if kinds:
            tally.kinds.update(kinds)
            tally.differing.append(f"{profile.sample_id}: {name}: python {ours} rust {theirs}")
    for place, entries in enumerate(zip_longest(by_python.ranked, by_rust.ranked)):
        if entries[0] != entries[1]:
            tally.kinds[RANKED] += 1
            tally.differing.append(
                f"{profile.sample_id}: {RANKED}[{place}]: python {entries[0]} rust {entries[1]}"
            )
    return {by_python.engine: by_python, by_rust.engine: by_rust}


def compare_returned(
    profile: AlleleProfile,
    returned: Sequence[tuple[str, float]],
    own: Scored,
    top_n: int,
    tally: Tally,
) -> None:
    """Add to ``tally`` the comparison of the list a run's ``score_all`` was ``returned``
    for ``profile`` with ``own``, what the run's engine makes from the profile itself, cut
    to ``top_n`` as ``score_all`` cuts it: place by place, name and score bits."""
    expected = own.ranked[:top_n]
    tally.returned += len(expected)
    given = [(name, _bits(score)) for name, score in returned]
    for place, (theirs, ours) in enumerate(zip_longest(given, expected)):
        if theirs != ours:
            tally.kinds[RETURNED] += 1
            tally.differing.append(
                f"{profile.sample_id}: {RETURNED}[{place}]: score_all {theirs} "
                f"{own.engine} {ours}"
            )


def _twin_of(
    scorer: KulczynskiScorer, twins: dict[int, KulczynskiScorer | None]
) -> KulczynskiScorer | None:
    """``scorer``'s twin for reads below the depth floor, made once and kept in ``twins``."""
    if id(scorer) not in twins:
        twins[id(scorer)] = scorer.low_depth()
    return twins[id(scorer)]


@contextlib.contextmanager
def comparing() -> Iterator[Tally]:
    """While open, every ``score_all`` and every ``ranked`` (a classifier's reading of
    every node, TASKS.md R21) of this process also compares the two engines on its profile,
    and what it returns with the list its own engine makes from the profile itself
    (``compare_returned``), and the tally given counts both. A scorer that has a
    twin for reads below the depth floor (``KulczynskiScorer.low_depth``) is compared with
    it as well, since a classifier holds both and chooses by read depth (TASKS.md A35,
    A44). Not for use from several threads."""
    tally = Tally()
    twins: dict[int, KulczynskiScorer | None] = {}
    score_all = KulczynskiScorer.score_all
    ranked = KulczynskiScorer.ranked

    def engines_compared(self: KulczynskiScorer, profile: AlleleProfile) -> Scored:
        tally.profiles += 1
        tally.calling.add(self.engine)
        own = compare(self, profile, tally)[self.engine]
        twin = _twin_of(self, twins)
        if twin is not None:
            compare(twin, profile, tally)
        return own

    def compared(
        self: KulczynskiScorer,
        profile: AlleleProfile,
        top_n: int = 10,
        answers: SampleAnswers | None = None,
    ) -> list[tuple[str, float]]:
        own = engines_compared(self, profile)
        returned = score_all(self, profile, top_n, answers)
        compare_returned(profile, returned, own, top_n, tally)
        return returned

    def compared_ranked(
        self: KulczynskiScorer, profile: AlleleProfile, answers: SampleAnswers | None = None
    ) -> Sequence[tuple[str, float]]:
        own = engines_compared(self, profile)
        returned = ranked(self, profile, answers)
        compare_returned(profile, returned, own, len(own.ranked), tally)
        return returned

    KulczynskiScorer.score_all = compared  # type: ignore[method-assign]
    KulczynskiScorer.ranked = compared_ranked  # type: ignore[method-assign]
    try:
        yield tally
    finally:
        KulczynskiScorer.score_all = score_all  # type: ignore[method-assign]
        KulczynskiScorer.ranked = ranked  # type: ignore[method-assign]
