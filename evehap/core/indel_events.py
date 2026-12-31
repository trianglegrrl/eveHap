"""An insertion or deletion of several bases as one event (TASKS.md A34).

States are kept one for each base: a deletion is a deleted state at every position it
spans (``8281d`` ... ``8289d``), and a tree may write an insertion as a slot for each base
(``8289.1C`` ... ``8289.9A``). Counted one by one, the 9-bp deletion weighed nine times a
substitution, for the node that has it and against the node that lacks it. Here the
states of one event share its count:

- a run of consecutive deleted positions is one deletion, each position 1/k of it;
- the insertions at one anchor are one insertion, each state its bases' share of it.

A run is read in the set of states it is given (a node's, a sample's, or a branch's), so
two deletions side by side, or an insertion grown in two steps on a path, are one event
there. A run is not joined across the origin (16569 to 1): no bundled tree has one.
"""

from collections.abc import Callable, Iterable, Mapping, Sequence

from evehap.core.indels import deletion_runs
from evehap.core.polys import DELETED, Insertion, state_of

StateKey = tuple[int, str]
#: A state's share of its event, as (part, whole), and whether it is the event's first
#: state in sorted order
EventPart = tuple[int, int, bool]


def deletion_run_lengths(positions: Iterable[int]) -> dict[int, int]:
    """For each deleted position, the length of the run of consecutive deleted positions
    it is in."""
    lengths: dict[int, int] = {}
    for first, last in deletion_runs(positions):
        for position in range(first, last + 1):
            lengths[position] = last - first + 1
    return lengths


def inserted_length(pos: int, key: str) -> int:
    """Number of bases an insertion's state key inserts; 0 for any other key."""
    if key[:1] != ".":
        return 0
    state = state_of(pos, key)
    return len(state.bases) if isinstance(state, Insertion) else 0


def event_parts(states: Sequence[StateKey]) -> list[EventPart]:
    """Each state's share of its event, for ``states`` in sorted order: (1, 1, True) for a
    substitution; (1, k, first of the run) for a position of a k-base deletion; (bases,
    all bases inserted at the anchor, first at the anchor) for an insertion's state."""
    runs = deletion_run_lengths(pos for pos, key in states if key == DELETED)
    inserted: dict[int, int] = {}
    for pos, key in states:
        length = inserted_length(pos, key)
        if length:
            inserted[pos] = inserted.get(pos, 0) + length
    parts: list[EventPart] = []
    opened: set[int] = set()
    for pos, key in states:
        length = inserted_length(pos, key)
        if key == DELETED:
            parts.append((1, runs[pos], pos - 1 not in runs))
        elif length:
            parts.append((length, inserted[pos], pos not in opened))
            opened.add(pos)
        else:
            parts.append((1, 1, True))
    return parts


def missing_positions(
    expects: Mapping[int, str], carries: Callable[[int, str], bool | None]
) -> list[int]:
    """One position for each of a node's states (``expects``: its substitution or deletion
    by position) the sample is seen not to carry, a deletion of several bases counting
    once, when ``event_outcome`` is against it: the first of its positions seen not
    deleted."""
    missing = [pos for pos, key in expects.items() if key != DELETED and carries(pos, key) is False]
    for first, last in deletion_runs(pos for pos, key in expects.items() if key == DELETED):
        seen = {pos: carries(pos, DELETED) for pos in range(first, last + 1)}
        if event_outcome(seen.values()) is False:
            missing.append(next(pos for pos, carried in seen.items() if carried is False))
    return sorted(missing)


def run_starts(positions: Iterable[int]) -> frozenset[int]:
    """The first position of each run of consecutive deleted positions."""
    return frozenset(first for first, _ in deletion_runs(positions))


def event_count(states: Iterable[StateKey]) -> int:
    """Number of events in ``states``: a run of deleted positions is one, the insertions
    at an anchor are one, every other state is one."""
    return sum(first for _, _, first in event_parts(sorted(states)))


def shared(weight: float, part: int, whole: int) -> float:
    """``part`` of ``whole`` of an event's weight; the weight itself, to the last bit,
    for a whole event."""
    return weight if part == whole else weight * part / whole


def event_of(pos: int, key: str, runs: dict[int, int]) -> tuple[str, int] | None:
    """What names the event a branch's state belongs to, None for a substitution: a
    deletion's run by its first position (``runs`` is ``deletion_run_lengths`` of the
    branch's deleted positions), an insertion by its anchor."""
    if key == DELETED:
        first = pos
        while first - 1 in runs:
            first -= 1
        return (DELETED, first)
    return (".", pos) if inserted_length(pos, key) else None


#: States of one insertion or deletion that may be observed against a branch while the
#: event still counts for it, if any state is observed for it. An aligner places a
#: deletion beside a substitution one base off the tree's (B4'5 with a substitution at 8280
#: reads as 8280-8288d and 8289G: eight of the tree's nine deleted positions), and the
#: score gives such a sample 8/9 of the event. Two against is another event: a 10-base
#: deletion over five of the nine positions leaves four against. The count by base, before
#: TASKS.md A34, called the same node in both cases, and for one base of a 2-base deletion
#: (W5b's 64-65d). Such an event with fewer than three states for it is weak support, which
#: counts only beside other support (``branch_evidence._partly_contradicted``). Not derived
#: from real data.
TOLERATED_STATES_AGAINST = 1


def event_outcome(outcomes: Iterable[bool | None]) -> bool | None:
    """One event's outcome from its states': for the branch if a state is observed for it
    and at most TOLERATED_STATES_AGAINST against; against it if any other state is
    observed against; unobserved if none was observed."""
    seen = list(outcomes)
    against = seen.count(False)
    supporting = seen.count(True)
    if supporting and against <= TOLERATED_STATES_AGAINST:
        return True
    if against:
        return False
    return True if supporting else None
