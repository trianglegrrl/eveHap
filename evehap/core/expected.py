"""What a tree node expects a sample to carry, by replaying its root-to-node path.

Each position has a stack of the states set by substitutions and deletions on the path;
the latest event wins. A back mutation (``X!``) whose letter equals the current state
undoes the event that set it, so the position returns to the state before, which is the
tree's root state when nothing earlier on the path set it (Haplogrep's convention:
``182T`` then ``182T!``). A back mutation whose letter differs from the current state
sets that letter (the RSRS tree's convention: ``263A`` then ``263G!``). An insertion is
keyed by its anchor and index; its back mutation removes it. Unscored notations change
nothing. An either state (a mitoLeaf motif's ambiguous symbol, ``16093Y``) is an event
like a substitution: it replaces the state at its position, and a later event replaces it
(``evehap.core.either``, TASKS.md A43).

Samples are read against rCRS, so with a ``Polarity`` the node's state is reported as
its differences from the reference: positions where the replayed state (or, if nothing
on the path touched it, the root state) differs from rCRS. For the rCRS tree the root is
rCRS and this is simply the path's surviving mutations; for the RSRS tree it also brings
in the RSRS root states the path never changed. Without a ``Polarity`` the result is the
surviving mutations alone.

With a ``Polarity``, insertions and deletions are then moved to their 3'-most placement in
the reference (``evehap.core.indels``), where the adapters put the sample's. This is done on
the replayed state, not poly by poly, because the tree writes one event as several polys
(``8281d`` ... ``8289d``) and only the whole run can be placed.
"""

from collections.abc import Iterable
from dataclasses import dataclass, replace

from evehap.core.indels import (
    deletion_runs,
    right_align_deletion,
    right_align_insertion,
    wrap_position,
)
from evehap.core.polys import DELETED, Deletion, Insertion, Mutation
from evehap.errors import TreeError

PositionStacks = dict[int, list[Mutation]]
InsertionSlots = dict[tuple[int, int], Mutation]

_BASES = frozenset("ACGT")


@dataclass(frozen=True)
class Polarity:
    """The tree's root sequence and the reference samples are read against.

    Attributes:
        root: Root sequence of the tree (1-based position p is ``root[p - 1]``)
        reference: Reference sequence (rCRS), same length as ``root``
        root_differences: One mutation per position where both are bases and differ
    """

    root: str
    reference: str
    root_differences: tuple[Mutation, ...]


def make_polarity(root: str, reference: str) -> Polarity:
    """Build a ``Polarity`` from two sequences of equal length.

    Raises:
        ValueError: If the lengths differ
    """
    root, reference = root.upper(), reference.upper()
    if len(root) != len(reference):
        raise ValueError(
            f"root sequence ({len(root)} bp) and reference ({len(reference)} bp) differ in length"
        )
    differences = tuple(
        Mutation(position=i + 1, ancestral=ref, derived=base)
        for i, (base, ref) in enumerate(zip(root, reference, strict=True))
        if base != ref and base in _BASES and ref in _BASES
    )
    return Polarity(root, reference, differences)


def _apply_insertion(insertions: InsertionSlots, mutation: Mutation, state: Insertion) -> None:
    # An index of 0 (``302.0C``, written by no bundled tree) takes slot 1, as before I3;
    # its key stays ``.0C``
    slot = (state.position, state.index or 1)
    if not mutation.is_backmutation:
        insertions[slot] = mutation
    elif slot in insertions and insertions[slot].derived == mutation.derived:
        del insertions[slot]
    # A back insertion with nothing matching to undo leaves the path unchanged


def _apply_state(stacks: PositionStacks, mutation: Mutation) -> None:
    stack = stacks.setdefault(mutation.position, [])
    if mutation.is_backmutation and stack and stack[-1].derived == mutation.derived:
        stack.pop()
    else:
        stack.append(mutation)


def _replay(path_mutations: Iterable[Mutation]) -> tuple[PositionStacks, InsertionSlots]:
    stacks: PositionStacks = {}
    insertions: InsertionSlots = {}
    for mutation in path_mutations:
        state = mutation.state
        if state is None:
            continue
        if isinstance(state, Insertion):
            _apply_insertion(insertions, mutation, state)
        else:
            for single in _per_position(mutation):
                _apply_state(stacks, single)
    return stacks, insertions


def _per_position(mutation: Mutation) -> tuple[Mutation, ...]:
    """A range deletion (``8281-8289d``) as one deleted state per position."""
    state = mutation.state
    if not isinstance(state, Deletion) or state.end == state.position:
        return (mutation,)
    return tuple(
        replace(mutation, position=p, end=p, notation=Deletion(p, p).poly)
        for p in range(state.position, state.end + 1)
    )


def _against_reference(stacks: PositionStacks, polarity: Polarity) -> dict[int, Mutation]:
    states = {m.position: m for m in polarity.root_differences}
    for position, stack in stacks.items():
        if position > len(polarity.reference):
            raise TreeError(f"tree position {position} is beyond the reference sequence")
        ref = polarity.reference[position - 1]
        if stack:
            state = stack[-1]
        else:
            # Reverted to the root state
            root = polarity.root[position - 1]
            state = Mutation(position=position, ancestral=ref, derived=root, is_backmutation=True)
        if state.derived == ref:
            states.pop(position, None)
        else:
            states[position] = state
    return states


def replay_path(
    path_mutations: Iterable[Mutation], polarity: Polarity | None = None
) -> tuple[Mutation, ...]:
    """The mutations that make up a node's expected state at the end of its path.

    Args:
        path_mutations: Defining mutations from the root down to the node, in order
        polarity: Root and reference sequences; if given, the state is reported as
            differences from the reference (see the module docstring)

    Returns:
        One mutation per expected position (substitution or deletion) and per
        expected insertion slot, sorted by position
    """
    stacks, insertions = _replay(path_mutations)
    if polarity is None:
        states = {position: stack[-1] for position, stack in stacks.items() if stack}
        inserted = [insertions[slot] for slot in sorted(insertions)]
    else:
        states = _right_aligned_deletions(_against_reference(stacks, polarity), polarity.reference)
        inserted = _right_aligned_insertions(insertions, polarity.reference)
    return tuple(sorted(list(states.values()) + inserted, key=lambda m: m.position))


def replay_sequence(path_mutations: Iterable[Mutation], polarity: Polarity) -> tuple[Mutation, ...]:
    """``replay_path``'s states with each insertion moved along rCRS only up to the node's
    own states, never past one: states that spell the node's sequence.

    ``replay_path`` moves an insertion along rCRS whatever the node's substitutions, as a
    sample's is moved (``AlleleProfile.add_insertion``), so both sides share one key. Past
    one of the node's own states the key spells another sequence: L2b3a*2's 15944.1C with
    15945T (TTTTT C T C) is keyed 15946.1C with 15945T (TTTTT T C C). These states are for
    comparing sequences (``evehap.core.tree_spellings``), not keys (TASKS.md A21).
    """
    stacks, insertions = _replay(path_mutations)
    states = _right_aligned_deletions(_against_reference(stacks, polarity), polarity.reference)
    unchanged = _unchanged_reference(states, polarity.reference)
    inserted = _right_aligned_insertions(insertions, unchanged)
    return tuple(sorted(list(states.values()) + inserted, key=lambda m: m.position))


def replay_states(
    path_mutations: Iterable[Mutation], polarity: Polarity
) -> tuple[tuple[Mutation, ...], tuple[Mutation, ...]]:
    """(``replay_path``'s states, ``replay_sequence``'s) from one replay of the path
    (TASKS.md R10). The two differ only in where an insertion is placed, so a node with
    no insertion has one tuple for both."""
    stacks, insertions = _replay(path_mutations)
    states = _right_aligned_deletions(_against_reference(stacks, polarity), polarity.reference)
    placed = list(states.values())
    keyed = _right_aligned_insertions(insertions, polarity.reference)
    expected = tuple(sorted(placed + keyed, key=lambda m: m.position))
    if not insertions:
        return expected, expected
    spelled = _right_aligned_insertions(
        insertions, _unchanged_reference(states, polarity.reference)
    )
    return expected, tuple(sorted(placed + spelled, key=lambda m: m.position))


def _unchanged_reference(states: dict[int, Mutation], reference: str) -> str:
    """``reference`` with ``-`` at every position ``states`` changes, which no inserted
    base matches: an insertion moved along it stops before the node's own states."""
    bases = list(reference)
    for position in states:
        bases[position - 1] = DELETED
    return "".join(bases)


def _right_aligned_deletions(states: dict[int, Mutation], reference: str) -> dict[int, Mutation]:
    """``states`` with each run of deleted positions at its 3'-most placement.

    A run is left where it is if moving it would cross a position with another state.
    A run written on both sides of the origin (16569/1) is one run (``deletion_runs``).
    """
    length = len(reference)
    moved = {p: m for p, m in states.items() if m.derived != DELETED}
    for first, last in deletion_runs(
        (p for p, m in states.items() if m.derived == DELETED), length
    ):
        start, end = right_align_deletion(first, last, reference)
        if any(wrap_position(p, length) in states for p in range(last + 1, end + 1)):
            start = first
        for offset, written in enumerate(range(first, last + 1)):
            position = wrap_position(written, length)
            new = wrap_position(start + offset, length)
            moved[new] = states[position]
            if new != position:
                moved[new] = replace(
                    states[position],
                    position=new,
                    end=new,
                    ancestral=reference[new - 1],
                    notation=Deletion(new, new).poly,
                )
    return moved


def _right_aligned_insertions(insertions: InsertionSlots, reference: str) -> list[Mutation]:
    """One list of insertion states, each anchor's bases at their 3'-most placement.

    The bases inserted at an anchor are read in index order. An anchor whose indices
    are not 1, 2, ... (a slot set without the ones before it) is left as written.
    """
    by_anchor: dict[int, dict[int, Mutation]] = {}
    for (anchor, index), mutation in insertions.items():
        by_anchor.setdefault(anchor, {})[index] = mutation
    result: list[Mutation] = []
    for anchor in sorted(by_anchor):
        slots = [by_anchor[anchor][i] for i in sorted(by_anchor[anchor])]
        bases = "".join(m.derived for m in slots)
        contiguous = sorted(by_anchor[anchor]) == list(range(1, len(slots) + 1))
        new_anchor, new_bases = right_align_insertion(anchor, bases, reference)
        if not contiguous or new_anchor == anchor:
            result.extend(slots)
            continue
        result.append(
            replace(
                slots[0],
                position=new_anchor,
                derived=new_bases,
                insertion_index=1,
                notation=Insertion(new_anchor, 1, new_bases).poly,
            )
        )
    return result
