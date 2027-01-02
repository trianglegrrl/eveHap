"""Which states of a branch can confirm the root, for the back-off of
``evehap.core.backoff`` (TASKS.md A26; moved from there, I4).

A site of a branch just below the root, seen in the root's state, counts towards
confirming the root only if nearly all of the branch's descendants keep the branch's state
there (``kept_branch_states``): a site most of them carry back in the root's state says
nothing about the root.
"""

from collections.abc import Mapping
from types import MappingProxyType

from evehap.core import either
from evehap.core.ancestry import _below
from evehap.core.branch_evidence import (
    ExpectedStates,
    StateKey,
    _base_at,
    _is_insertion,
    branch_of,
    branch_states,
)
from evehap.core.phylotree import Phylotree
from evehap.core.polys import state_of

#: Share of a branch's descendants (tree nodes below it) that must carry a state of the
#: branch for that site, seen in the root's state, to count towards confirming the root.
#: The shares on the two bundled trees, for the branches just below the root, are 1.0 at
#: most sites, then 0.999 (16230), 0.994 (10915), 0.97 (9347), and below a gap 0.94
#: (12720), 0.93 (11914), 0.86-0.87 (146), 0.69 (263) and 0.03-0.04 (182); the
#: false roots found then rested on 182, 146 and 11914. With two sites required, 0.90, 0.95 and 0.99
#: all leave no node exposed (see MIN_ROOT_ANCESTRAL_SITES); one reversion short of it are
#: 504 / 54 / 48 nodes (rCRS tree; RSRS tree 384 / 44 / 39), so one sequencing error away
#: from a false root. 0.95, in the gap between 0.94 and 0.97, costs 4 of 40 RSRS kept at
#: 50% shown against 0.90 (32 against 36) for a tenth of the nodes one error away. The
#: shares come from the trees: tests/test_core/test_kept_sites.py pins every count behind
#: them and fails, saying to re-derive this value, when a tree update changes one.
MIN_KEPT_SHARE = 0.95


def _poly(pos: int, key: str) -> str:
    """A state written as a poly (``16519C``, ``523d``, ``315.1C``)."""
    return state_of(pos, key).poly


def _keeps(states: set[StateKey], state: StateKey, dropped: bool, base: str) -> bool:
    """Whether a node with ``states`` keeps a branch's state: carries an added state (for a
    substitution, has ``base`` at its position), or still lacks a dropped insertion."""
    pos, key = state
    if _is_insertion(pos, key):
        return (state in states) != dropped
    return _base_at(states, pos) == base


def _within(one: str, other: str) -> bool:
    """Whether one of two states at a position is an either state that contains the
    other: a change between them shows no sample to be on either side of it."""
    return other in either.MEMBERS.get(one, ()) or one in either.MEMBERS.get(other, ())


def branch_keeping(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    name: str,
    expected: ExpectedStates,
) -> Mapping[StateKey, tuple[int, int] | None]:
    """For each state of the branch from ``name``'s parent to ``name`` (as
    ``branch_states`` gives them): (nodes below ``name`` that keep it, nodes below
    ``name``), or None for a state that can never confirm anything: one at a hotspot poly
    (in the branch's or the parent's state), since those polys are left out of every
    sample (TASKS.md A20), and a change between an either state and a state it contains
    (A43)."""
    own, before = branch_of(tree, parents, expected, name)
    added, dropped = branch_states(own, before)
    hotspots = frozenset(tree.hotspot_polys)
    below = [expected(tree.nodes[n]) for n in _below(name, parents)]
    counts: dict[StateKey, tuple[int, int] | None] = {}
    for state in sorted(added | dropped):
        pos, key = state
        base = _base_at(own, pos)
        was = _base_at(before, pos)
        if {_poly(pos, key), _poly(pos, base), _poly(pos, was)} & hotspots or _within(base, was):
            counts[state] = None
            continue
        keeping = sum(1 for states in below if _keeps(states, state, state in dropped, base))
        counts[state] = (keeping, len(below))
    return MappingProxyType(counts)


def kept_branch_states(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    name: str,
    expected: ExpectedStates,
) -> frozenset[StateKey]:
    """The states of the branch from ``name``'s parent to ``name`` that at least
    MIN_KEPT_SHARE of the nodes below ``name`` keep (``branch_keeping``); never a state
    at a hotspot poly. A node with nothing below it keeps all."""
    return frozenset(
        state
        for state, counts in branch_keeping(tree, parents, name, expected).items()
        if counts is not None and (not counts[1] or counts[0] >= MIN_KEPT_SHARE * counts[1])
    )


def kept_root_child_states(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    root: str,
    expected: ExpectedStates,
) -> Mapping[str, frozenset[StateKey]]:
    """``kept_branch_states`` of each branch just below ``root``."""
    return MappingProxyType(
        {
            name: kept_branch_states(tree, parents, name, expected)
            for name, parent in parents.items()
            if parent == root
        }
    )
