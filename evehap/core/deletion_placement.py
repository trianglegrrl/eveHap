"""Where a deletion beside an ambiguity code is read: by the tree's states.

A deletion meeting a code that holds the repeat's base may stop before the code or
cross it, the code carried 5' (``evehap.adapters.deletions``): the same sequence either
way, so the sample cannot choose. Always crossing read M2a2's 8501-8502, written as one
R, as 8502d with 8501R, the deletion on the node's own 8502G; never crossing left
8281-8289d at 8272-8280 when a Y sat in the repeat.

So each placement is compared with the states the nodes of the sample's own branch carry
(the classifier's, ``Classifier._place_deletions``) at the positions where the placements
differ, a code fitting any of its bases: a placement's misfit is
the fewest of those positions at which some node's state is not what it shows. The one
placement with the least misfit is read; when several share it, the sample says nothing
about those positions, which are left unobserved (the code is still reported). Nothing
is picked by a fixed direction.
"""

from typing import FrozenSet, Iterable, List, Mapping, Optional, Set, Tuple

from evehap.core.polys import Insertion, state_of
from evehap.core.profile import AlleleObservation, AlleleProfile, DeletionReading

#: A node's state key at each position it carries a base or deletion at
NodeAlleles = Mapping[int, str]


def node_alleles(states: Iterable[Tuple[int, str]]) -> NodeAlleles:
    """A node's expected (position, state key) pairs without its insertions."""
    return {
        position: key
        for position, key in states
        if not isinstance(state_of(position, key), Insertion)
    }


def place_deletions(
    profile: AlleleProfile, nodes: List[NodeAlleles], reference: str
) -> AlleleProfile:
    """``profile`` with each deletion of ``profile.deletion_placements`` read at the
    placement the tree's states fit best (module docstring); the same profile if none
    changes. The profile given is not changed."""
    if not profile.deletion_placements:
        return profile
    new = profile.copy_with(deletion_placements=[])
    for readings in profile.deletion_placements:
        differ = _differing(readings)
        misfits = [_misfit(reading, differ, nodes, reference) for reading in readings]
        best = [i for i, misfit in enumerate(misfits) if misfit == min(misfits)]
        if len(best) == 1:
            _read(new, readings[best[0]])
        else:
            _leave_unobserved(new, differ)
    return new


def _differing(readings: Tuple[DeletionReading, ...]) -> List[int]:
    """The positions at which the placements do not all show the same alleles."""
    shown = [{p: _alleles(obs) for p, obs in reading.items()} for reading in readings]
    return sorted(p for p in shown[0] if len({s[p] for s in shown}) > 1)


def _alleles(obs: Optional[AlleleObservation]) -> FrozenSet[str]:
    return frozenset() if obs is None else frozenset(obs.alleles)


def _misfit(
    reading: DeletionReading, differ: List[int], nodes: List[NodeAlleles], reference: str
) -> int:
    """The fewest positions of ``differ`` at which a node's state is not one the reading
    shows there (a position without an observation fits anything)."""
    shown = [reading[p] for p in differ]
    seen: Set[Tuple[str, ...]] = set()
    best = len(differ)
    for node in nodes:
        states = tuple(node.get(p, reference[p - 1]) for p in differ)
        if states in seen:
            continue
        seen.add(states)
        misfit = sum(
            1
            for obs, state in zip(shown, states, strict=True)
            if obs is not None and state not in obs.alleles
        )
        best = min(best, misfit)
    return best


def _read(profile: AlleleProfile, reading: DeletionReading) -> None:
    """Write ``reading`` over its positions of ``profile`` (a copy being built)."""
    for position in reading:
        profile.observations.pop(position, None)
        profile.heteroplasmic_sites.pop(position, None)
        profile.unobserved_positions.discard(position)
    for position, obs in reading.items():
        if obs is None:
            continue
        if len(obs.alleles) > 1:
            profile.add_heteroplasmic_site(obs, [position])
        else:
            profile.add_observation(obs)


def _leave_unobserved(profile: AlleleProfile, positions: Iterable[int]) -> None:
    """No call at ``positions`` of ``profile`` (a copy being built); a code there is
    still reported."""
    for position in positions:
        profile.observations.pop(position, None)
        profile.mark_unobserved(position)
