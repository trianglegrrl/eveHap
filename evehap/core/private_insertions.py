"""The sample's insertions the call does not expect, for ``extra_mutations`` (TASKS.md G16).

``AlleleProfile.get_variants`` gives substitutions and deleted positions; the bases a
sample inserts are in ``AlleleProfile.insertions``, at their 3'-most anchor in rCRS
(``AlleleProfile.add_insertion``), where the tree's insertions are compared too. So a
private insertion is written as an expected one is: ``315.1C``, ``60.1TT``.

The bases inserted at one anchor are one insertion (``evehap.core.indel_events``), of
which an expected insertion the sample carries covers its own slots: ``2156.1A`` covers
the first base of an inserted ``AA``. The bases no carried expected insertion covers are
private, each run of consecutive slots one token from its first slot (``2156.2A``, as the
tree writes ``455.2T``). An expected insertion the sample does not carry covers nothing:
it is in ``missing_mutations`` and what the sample inserts instead is listed whole, as a
substitution to another base than the expected one is.

Nothing is listed where the insertion is not known: input that cannot show insertions
(microarray), an anchor whose insertion is unknown (``unknown_insertions``,
``unknown_insertion_anchors``), or bases that are not all A, C, G or T.
"""

from collections.abc import Iterable

from evehap.core.polys import DELETED, INSERTION, Insertion, Mutation
from evehap.core.profile import AlleleProfile

#: Bases a listed insertion may hold: an N says bases are inserted but not which
KNOWN_BASES = frozenset("ACGT")


def private_insertions(profile: AlleleProfile, found: Iterable[Mutation]) -> list[Mutation]:
    """The bases ``profile`` inserts that no mutation of ``found`` (the call's expected
    mutations the sample carries) covers, as insertions sorted by anchor and slot."""
    if not profile.observes_insertions:
        return []
    covered = _covered_slots(found)
    unknown = profile.unknown_insertions | profile.unknown_insertion_anchors
    private: list[Mutation] = []
    for anchor, bases in sorted(profile.insertions.items()):
        if anchor in unknown or not set(bases) <= KNOWN_BASES:
            continue
        private.extend(_uncovered(anchor, bases, covered.get(anchor, frozenset())))
    return private


def with_insertions(variants: list[Mutation], insertions: Iterable[Mutation]) -> list[Mutation]:
    """``variants`` in their order, each insertion placed before the first variant past
    its anchor: by position when ``variants`` are, after a substitution at the anchor."""
    merged = list(variants)
    for insertion in insertions:
        index = next(
            (i for i, m in enumerate(merged) if m.position > insertion.position), len(merged)
        )
        merged = [*merged[:index], insertion, *merged[index:]]
    return merged


def _covered_slots(found: Iterable[Mutation]) -> dict[int, frozenset[int]]:
    """For each anchor, the slots (1 is the first inserted base) the insertions among
    ``found`` name."""
    covered: dict[int, frozenset[int]] = {}
    for mutation in found:
        state = mutation.state
        if isinstance(state, Insertion):
            slots = range(state.index, state.index + len(state.bases))
            covered[state.position] = covered.get(state.position, frozenset()) | set(slots)
    return covered


def _uncovered(anchor: int, bases: str, covered: frozenset[int]) -> list[Mutation]:
    """One insertion for each run of consecutive slots of ``bases`` not in ``covered``."""
    runs: list[tuple[int, str]] = []
    for slot, base in enumerate(bases, start=1):
        if slot in covered:
            continue
        if runs and runs[-1][0] + len(runs[-1][1]) == slot:
            runs[-1] = (runs[-1][0], runs[-1][1] + base)
        else:
            runs.append((slot, base))
    return [_insertion(anchor, index, run) for index, run in runs]


def _insertion(anchor: int, index: int, bases: str) -> Mutation:
    """Bases inserted after ``anchor`` from slot ``index``, as ``parse_poly`` builds a
    tree's insertion (no notation: built in code)."""
    return Mutation(
        position=anchor, ancestral=DELETED, derived=bases, kind=INSERTION, insertion_index=index
    )
