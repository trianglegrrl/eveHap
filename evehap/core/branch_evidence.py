"""What a sample shows of one branch of the tree, for the back-off of
``evehap.core.backoff`` (TASKS.md A1; moved from there, I4).

A branch's states are the differences between a node's expected state and its parent's
(``branch_states``); ``branch_outcomes`` reads whether the sample is on the branch at
each (yes, no or unobserved, and whether weakly), and ``branch_evidence`` sums them as a
``BranchEvidence``.
"""

from collections.abc import Callable, Mapping
from dataclasses import dataclass
from types import MappingProxyType

from evehap.core import either
from evehap.core.indel_events import deletion_run_lengths, event_of, event_outcome
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.polys import DELETED, Insertion, state_of
from evehap.core.profile import DAMAGE_FILTERED, AlleleProfile
from evehap.core.roots import rcrs_sequence

StateKey = tuple[int, str]
#: Whether the sample carries a (position, state key): True, False, or None if unobserved
Carries = Callable[[int, str], bool | None]
ExpectedStates = Callable[[PhyloNode], set[StateKey]]
#: Whether what the sample shows at a position, read as a change from the given base, is too
#: weak an observation to count for or against a branch on its own
Weak = Callable[[int, str], bool]
#: Observed branch states in the node's state needed to report a node. One is the least
#: evidence that places a sample on a branch (TASKS.md A1: conservative, prefer an ancestor).
MIN_BRANCH_SUPPORT = 1
#: States observed against a branch that are tolerated, and the support that must outweigh
#: them. One contradiction (a sequencing error, private back mutation or recurrent site)
#: should not cost a level when the branch is otherwise well supported. Chosen on
#: simulated inputs (400 tree nodes per tree, 25 input sets): against the strict
#: rule it recovers 15-19 exact calls on perturbed full VCF and 10x BAM, 6-11 on hotspot-
#: flipped VCF and BAM, and no sample on any set, on either tree, becomes a wrong call.
#: Not derived from real data.
TOLERATED_CONFLICTS = 1
MIN_SUPPORT_WITH_CONFLICT = 3
#: Base changes that post-mortem deamination produces: C>T, and G>A on the other strand
DAMAGE_CHANGES = frozenset({("C", "T"), ("G", "A")})
#: Reads below which a damage-like change cannot be a branch's only support, in input the
#: damage filter ran on. At about 1x a single deaminated read decides the consensus base.
#: On simulated damaged BAMs read with --damage-filter (400 nodes per tree;
#: ~1x and ~0.1x, C>T/G>A at p=0.3 in each read's last 5 bases) this takes wrong calls from
#: 5 and 97 to 1 and 3 (rCRS tree; RSRS 12 and 106 to 0 and 1), at the cost of 50 and 37
#: exact calls becoming ancestors (RSRS 41 and 22). Applied to every BAM it would also cost
#: 51 and 42 exact calls on undamaged 1x and 0.1x BAMs, so it is limited to input the user
#: marks as ancient. Not counting damage-like changes at any depth costs 91 exact calls at
#: 10x; requiring two supporting states on every branch costs 167 exact calls on full VCFs
#: (measured on simulated sets), since many branches have one state. Not derived from real data.
MIN_READS_FOR_DAMAGE_LIKE_SUPPORT = 2
#: Bases from a read end within which a damage-like change on too few reads is weak. The
#: read-end filter has already masked the last DEFAULT_END_POSITIONS (3) bases, so the rule
#: discounted only changes further in, down to read interiors where deamination is rarest
#: (ERR1341839's 4104A, 42 bases from either end, was discounted). With --damage-filter
#: and the matching --library-type, on simulated flat-damage sets (dmg1x, dmg01x;
#: 400 nodes per tree) and decaying-rate sets (double-stranded ~1x and ~0.3x,
#: single-stranded ~1x; 300 per tree), totals over both trees: the rule anywhere, 12 wrong
#: and 1,545 exact; no rule, 243 and 1,890; within 5 bases, 20 and 1,850; within 10, 18 and
#: 1,775; within 20, 16 and 1,606. Those simulators damage only the last 5 bases; on
#: simulated sets whose damage decays over 20 bases (0.30 x 0.78^d, double-stranded ~1x
#: and ~0.3x, single-stranded ~1x; 250 per tree) 10 gave 28 wrong and 861 exact, 20 gave
#: 12 and 783. 20 by owner decision (TASKS.md A31). Counting only the read end where the
#: library's damage makes the base (C>T at the left end, G>A at the right, double-stranded)
#: gave more exact calls but more wrong ones on 7 of 16 set/tree pairs, so it is not used.
#: Not derived from real data.
MAX_DAMAGE_LIKE_END_DISTANCE = 20
#: Branches of the tree on which a state must change fewer times than this for a conflict
#: there to show the sample is off a branch (TASKS.md A30, owner decision). A node is not
#: reported below an ancestor whose branch has no strong support and such a conflict; the
#: back-off goes on above that ancestor. A state changed on many branches (3010A on 20,
#: 16311C on 182) is often lost again by a private back mutation, so a conflict there says
#: little; so does one a later branch on the node's path undoes. On the simulated sets
#: (400 nodes per tree, both trees; complete, perturbed, sparse and read input), with
#: MIN_SUPPORT_BELOW_UNOBSERVED in place, it took wrong calls from 201 to 156 (34 of the 45
#: in BAM at 0.1x) for 122 exact calls, none on complete data. Counting every conflict,
#: undone ones included, cost 34 exact calls per 800 on complete data (mostly descendants
#: of A2 backed off to A); counting only those at states on fewer than 10 branches, 6.
#: Not derived from real data.
STABLE_CONFLICT_BRANCHES = 10
_BASES = frozenset("ACGT")
#: Marks a change that drops an insertion (``~.1A``: the insertion ``.1A`` lost), so that
#: it is keyed apart from substitutions at the insertion's anchor
LOST_INSERTION = "~"


@dataclass(frozen=True)
class BranchEvidence:
    """Counts of a node's own branch states: observed as expected, observed against, not
    observed; and how many of those observed as expected were weak observations. A weak
    observation against the branch is counted as not observed. An insertion or deletion
    of several bases, added or reverted, is counted once (TASKS.md A34)."""

    support: int
    conflict: int
    unobserved: int
    #: Of ``support``, states whose observation is too weak to be the only support
    weak_support: int = 0

    @property
    def is_supported(self) -> bool:
        """At least one state observed as expected and none against; or, with up to
        TOLERATED_CONFLICTS against, at least MIN_SUPPORT_WITH_CONFLICT as expected that are
        not weak. Weak support (a damage-like change on one read) never supports a branch on
        its own, and does not count towards outweighing a conflict."""
        if self.support <= self.weak_support:
            return False
        if self.conflict == 0:
            return self.support >= MIN_BRANCH_SUPPORT
        strong = self.support - self.weak_support
        return self.conflict <= TOLERATED_CONFLICTS and strong >= MIN_SUPPORT_WITH_CONFLICT

    @property
    def is_supported_when_complete(self) -> bool:
        """The test for complete input (``evehap.core.complete_input``, TASKS.md A42): more
        states observed as expected, weak ones not counted, than against, and at least
        MIN_BRANCH_SUPPORT. With nothing against it is ``is_supported``; with a state
        against, it accepts every branch ``is_supported`` does and those with fewer than
        MIN_SUPPORT_WITH_CONFLICT for, or more than TOLERATED_CONFLICTS against, that
        still have more for."""
        strong = self.support - self.weak_support
        return strong >= MIN_BRANCH_SUPPORT and strong > self.conflict

    def supported(self, complete: bool) -> bool:
        """``is_supported_when_complete`` for complete input, else ``is_supported``."""
        return self.is_supported_when_complete if complete else self.is_supported


def _by_position(states: set[StateKey]) -> dict[int, str]:
    """Substitution and deletion states by position (insertions have their own slots)."""
    return {pos: key for pos, key in states if not _is_insertion(pos, key)}


def branch_states(
    own: set[StateKey], parent: set[StateKey]
) -> tuple[frozenset[StateKey], frozenset[StateKey]]:
    """(states a node adds to its parent's, parent states it drops without replacing at
    that position)."""
    added = frozenset(own - parent)
    own_positions = _by_position(own)
    dropped = frozenset(
        (pos, key)
        for pos, key in parent - own
        if _is_insertion(pos, key) or pos not in own_positions
    )
    return added, dropped


def _base_at(states: set[StateKey], pos: int) -> str:
    """The base ``states`` give at ``pos``: their substitution there, else rCRS's base."""
    # A node has at most one substitution or deletion at a position, so the first found
    # is the one; every state is not indexed to read one position (TASKS.md R10)
    for at, key in states:
        if at == pos and not _is_insertion(at, key):
            return key
    return rcrs_sequence()[pos - 1]


def branch_evidence(
    own: set[StateKey], parent: set[StateKey], carries: Carries, weak: Weak | None = None
) -> BranchEvidence:
    """How the sample's observations bear on the branch from ``parent`` to ``own``.

    ``weak`` is asked about each substitution observed: as a change from the parent's
    state when it supports the branch, from the node's state when it is against it (a
    dropped state takes the node back to rCRS's base at its position). A weak observation
    against the branch counts as unobserved, as a weak one for it counts only beside others.

    The states of one insertion or deletion count once (``event_outcomes``).
    """
    flags = [
        (outcome, is_weak) for outcome, is_weak, _ in event_outcomes(own, parent, carries, weak)
    ]
    return BranchEvidence(
        support=sum(1 for o, _ in flags if o is True),
        conflict=sum(1 for o, w in flags if o is False and not w),
        unobserved=sum(1 for o, w in flags if o is None or (o is False and w)),
        weak_support=sum(1 for o, w in flags if o is True and w),
    )


def branch_outcomes(
    own: set[StateKey], parent: set[StateKey], carries: Carries, weak: Weak | None
) -> list[tuple[bool | None, bool, StateKey]]:
    """Each state the branch from ``parent`` to ``own`` changes: (whether the sample is on
    the branch there, True, False or None if unobserved; whether that observation is weak;
    the change, as (position, the node's state there), or for a dropped insertion
    (position, LOST_INSERTION + its key))."""
    added, dropped = branch_states(own, parent)
    # (outcome, position, parent's state, node's state); a dropped state supports the node
    # when the sample does not carry it
    outcomes = []
    for p, k in sorted(added):
        before = _base_at(parent, p)
        outcomes.append((_added_outcome(carries, p, before, k), p, before, k))
    for p, k in sorted(dropped):
        carried = carries(p, k)
        lost = _is_insertion(p, k)
        after = LOST_INSERTION + k if lost else _base_at(own, p)
        outcomes.append((None if carried is None else not carried, p, k, after))

    return [(o[0], _is_weak(weak, *o), (o[1], o[3])) for o in outcomes]


def _added_outcome(carries: Carries, pos: int, before: str, key: str) -> bool | None:
    """Whether the sample carries the state ``key`` a branch adds at ``pos``, where the
    parent has ``before``. No answer where one of the two is an either state and the
    sample shows no state that decides between them: one that the node's fits, that the
    parent's does not, and that is not the rCRS's base. A state that fits both costs
    nothing at either node (Dür et al. 2022, section 3.2) and cannot tell them apart,
    whichever of them writes the symbol (TASKS.md A43); the rCRS's base gets no answer at
    a symbol that contains it, and written beside another token in an HSD line it counts
    for nothing (B23, R-286)."""
    outcome = carries(pos, key)
    if not outcome or not (either.is_either(key) or either.is_either(before)):
        return outcome
    apart = either.MEMBERS.get(key, {key}) - either.MEMBERS.get(before, {before})
    apart = apart - {rcrs_sequence()[pos - 1]}
    return True if any(carries(pos, state) for state in sorted(apart)) else None


def event_outcomes(
    own: set[StateKey], parent: set[StateKey], carries: Carries, weak: Weak | None
) -> list[tuple[bool | None, bool, StateKey]]:
    """``branch_outcomes`` with the states of one insertion or deletion as one outcome
    (``evehap.core.indel_events.event_outcome``), under the change of the event's first
    state: the deleted positions of a run the branch adds, or of one it reverts, and the
    insertions it adds, or drops, at an anchor (TASKS.md A34). An event for the branch is
    weak when a state of it is against the branch and fewer than MIN_SUPPORT_WITH_CONFLICT
    are for it (``_partly_contradicted``); one against the branch is never weak."""
    added, dropped = branch_states(own, parent)
    runs = {
        False: deletion_run_lengths(pos for pos, key in added if key == DELETED),
        True: deletion_run_lengths(pos for pos, key in dropped if key == DELETED),
    }
    single: list[tuple[bool | None, bool, StateKey]] = []
    events: dict[tuple[bool, str, int], tuple[StateKey, list[bool | None]]] = {}
    # branch_outcomes lists the added states, sorted, then the dropped ones, sorted
    order = [(False, state) for state in sorted(added)] + [(True, s) for s in sorted(dropped)]
    for (is_dropped, (pos, key)), (outcome, is_weak, change) in zip(
        order, branch_outcomes(own, parent, carries, weak), strict=True
    ):
        event = event_of(pos, key, runs[is_dropped])
        if event is None:
            single.append((outcome, is_weak, change))
        else:
            events.setdefault((is_dropped, *event), (change, []))[1].append(outcome)
    return single + [
        (event_outcome(seen), _partly_contradicted(seen), change)
        for change, seen in events.values()
    ]


def _partly_contradicted(seen: list[bool | None]) -> bool:
    """Whether an event that counts for a branch does so too weakly to be its only
    support: a state is observed against it, and fewer than MIN_SUPPORT_WITH_CONFLICT for
    it, the support one conflicting site needs on a branch. One inserted C of
    ``8289.1C 8289.2C``, or one deleted base of nine beside an undeleted one, is no more a
    branch's whole evidence than it was when each base was a site."""
    return (
        event_outcome(seen) is True
        and False in seen
        and seen.count(True) < MIN_SUPPORT_WITH_CONFLICT
    )


def _is_weak(weak: Weak | None, outcome: bool | None, pos: int, before: str, after: str) -> bool:
    """Whether a change's observation is weak: only a substitution's can be. A change to
    an either state that the sample carries is read as a change from the state before."""
    if weak is None or outcome is None:
        return False
    if outcome and before in _BASES and either.is_either(after):
        return weak(pos, before)
    if not {before, after} <= _BASES:
        return False
    return weak(pos, before if outcome else after)


def branch_recurrence(
    tree: Phylotree, parents: Mapping[str, str | None], expected: ExpectedStates
) -> Mapping[StateKey, int]:
    """How many branches of the tree change to each state: (position, the node's state
    there) for every state a branch adds or drops, as ``branch_outcomes`` names the change."""
    counts: dict[StateKey, int] = {}
    for name in parents:
        own, before = branch_of(tree, parents, expected, name)
        for _, _, change in branch_outcomes(own, before, lambda pos, key: None, None):
            counts[change] = counts.get(change, 0) + 1
    # A change to an either state is one to a state it adds: it recurs as often as its
    # symbol and those states are written together (TASKS.md A43)
    for (pos, key), count in list(counts.items()):
        if either.is_either(key):
            added = sum(counts.get((pos, state), 0) for state in either.added_states(pos, key))
            counts[pos, key] = count + added
    return MappingProxyType(counts)


def stable_conflicts(
    own: set[StateKey],
    parent: set[StateKey],
    observed: tuple[Carries, Weak | None],
    recurrence: Mapping[StateKey, int],
) -> frozenset[StateKey]:
    """The changes of the branch from ``parent`` to ``own`` observed against (not weakly)
    at states the tree changes on fewer than STABLE_CONFLICT_BRANCHES branches, when no
    state of the branch is observed as expected other than weakly; none otherwise. An
    insertion or deletion of several bases is one change, for or against, as
    ``branch_evidence`` counts it (``event_outcomes``)."""
    carries, weak = observed
    outcomes = event_outcomes(own, parent, carries, weak)
    if any(outcome is True and not is_weak for outcome, is_weak, _ in outcomes):
        return frozenset()
    return frozenset(
        change
        for outcome, is_weak, change in outcomes
        if outcome is False and not is_weak and recurrence.get(change, 0) < STABLE_CONFLICT_BRANCHES
    )


def stable_support(
    own: set[StateKey],
    parent: set[StateKey],
    observed: tuple[Carries, Weak | None],
    recurrence: Mapping[StateKey, int],
) -> int:
    """How many changes of the branch from ``parent`` to ``own`` are observed as expected
    (not weakly) at states the tree changes on fewer than STABLE_CONFLICT_BRANCHES
    branches: what ``stable_conflicts`` asks of a state against a branch, asked of the
    states for it (TASKS.md A42)."""
    carries, weak = observed
    return sum(
        1
        for outcome, is_weak, change in event_outcomes(own, parent, carries, weak)
        if outcome is True and not is_weak and recurrence.get(change, 0) < STABLE_CONFLICT_BRANCHES
    )


def keeps_change(states: set[StateKey], change: StateKey) -> bool:
    """Whether a node with ``states`` still has a branch's ``change`` (as
    ``branch_outcomes`` names it): no later branch on its path changed the position
    again."""
    pos, key = change
    if key.startswith(LOST_INSERTION):
        return (pos, key[len(LOST_INSERTION) :]) not in states
    if _is_insertion(pos, key):
        return change in states
    return _base_at(states, pos) == key


def damage_like_on_few_reads(profile: AlleleProfile) -> Weak:
    """The ``weak`` test for a profile: the base observed is a C>T or G>A change from the
    given state, seen on fewer than MIN_READS_FOR_DAMAGE_LIKE_SUPPORT reads, within
    MAX_DAMAGE_LIKE_END_DISTANCE bases of a read end, in input the read-level damage
    filter ran on (``--damage-filter``: the user says the DNA is ancient). A site whose
    distance from the read ends was not recorded counts as near one. Modern input, and
    input without read depth, has no weak observation."""
    ancient = bool(profile.metadata.get(DAMAGE_FILTERED, False))

    def weak(pos: int, state: str) -> bool:
        obs = profile.get_observation(pos) if ancient else None
        if obs is None or (state, obs.major_allele) not in DAMAGE_CHANGES:
            return False
        if obs.depth is None or obs.depth >= MIN_READS_FOR_DAMAGE_LIKE_SUPPORT:
            return False
        distance = obs.read_end_distance
        return distance is None or distance < MAX_DAMAGE_LIKE_END_DISTANCE

    return weak


def _is_insertion(pos: int, key: str) -> bool:
    """Whether a state key names an insertion (its slots are not the position's base).
    Only a key that starts with the insertion's dot is parsed: rooting a tree asks this of
    every state of every node (TASKS.md R7)."""
    return key[:1] == "." and isinstance(state_of(pos, key), Insertion)


def branch_of(
    tree: Phylotree, parents: Mapping[str, str | None], expected: ExpectedStates, name: str
) -> tuple[set[StateKey], set[StateKey]]:
    """(``name``'s expected states, its parent's). The root's branch is its difference
    from the reference (rCRS)."""
    parent = parents[name]
    before = expected(tree.nodes[parent]) if parent is not None else set()
    return expected(tree.nodes[name]), before
