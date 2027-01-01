"""Where a profile is not the reference's shared observations (TASKS.md R20).

Two readers give every profile the same objects for the rCRS's own base: the fast FASTA
reader (R13) and the HSD reader (R22). A complete sequence's profile is then 16,568
observations of which about 40 are its own, and classifying read all of them to find
those. ``differences`` finds them by identity: the positions whose observation is not the
shared object, and the shared positions the profile has no observation for. What the
profile's facts (``evehap.core.profile_facts``) and its answers for a tree's states
(``evehap.core.state_answers``) then read is those positions alone.

Nothing is kept. A profile does not know where it differs and no reader says: the
positions are worked out from the profile's dictionary as it is each time its facts are
read, so a profile that was copied, filtered, rewritten or changed by a caller of the
Python API is read as it then is. What makes an identical object safe to skip is what the
readers already rely on: an ``AlleleObservation`` cannot change, and a reader's shared
dictionary is never changed once made.

The one thing held here is each reader's shared dictionary itself, by the source format of
the profiles it is for, which the reader registers when it makes it. Only the rCRS read
plainly is accepted (its own base at every position that has one, with no depth and no
second allele), so a shared observation is no variant, no mixed site, has no depth, and
answers for a tree's states as the tree's table does for the rCRS
(``StateTable.rcrs_read``). A profile of a format with no registered dictionary (a BAM's,
a VCF's, a microarray's), one that holds under half of it (a fragment) or one that turns
out to share under half of its own observations (the reference FASTA reader's) has no
differences to speak of: ``differences`` gives None and it is read in full, as before.
"""

from collections.abc import Mapping
from dataclasses import dataclass, field
from itertools import compress
from operator import is_not

from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence

#: The bases an observation of the rCRS itself can show
BASES = "ACGT"


@dataclass(frozen=True)
class Apart:
    """Where a profile's observations are not its reader's shared ones.

    Attributes:
        own: The positions whose observation is not the shared object at that position
            (another base, the same base as another object, a position the shared
            dictionary lacks), in the profile's order
        absent: The shared dictionary's positions the profile has no observation for, in
            position order
        observations: The profile's dictionary they were found in
    """

    own: tuple[int, ...]
    absent: tuple[int, ...]
    observations: Mapping[int, AlleleObservation] = field(repr=False, compare=False)


@dataclass(frozen=True)
class _Shared:
    """A reader's shared observations of the rCRS, and their positions."""

    observations: Mapping[int, AlleleObservation]
    positions: frozenset[int]


#: Each reader's shared dictionary, by the source format of the profiles made from it
_REGISTERED: dict[str, _Shared] = {}


def register(source_format: str, observations: Mapping[int, AlleleObservation]) -> None:
    """Make ``observations`` the shared observations of the profiles of ``source_format``:
    the dictionary a reader copies into each of them, which it never changes. A later
    dictionary for the same format takes the earlier one's place; profiles made from the
    earlier one are then read in full.

    Raises:
        ValueError: If they are not the rCRS's own base at each position that has one,
            read plainly
    """
    _refuse_unless_plain(observations)
    _REGISTERED[source_format] = _Shared(observations, frozenset(observations))


def _refuse_unless_plain(observations: Mapping[int, AlleleObservation]) -> None:
    rcrs = rcrs_sequence()
    expected = {position for position, base in enumerate(rcrs, start=1) if base in BASES}
    plain = observations.keys() == expected and all(
        obs.ref_allele == rcrs[position - 1]
        and obs.major_allele == obs.ref_allele
        and len(obs.alleles) == 1
        and obs.depth is None
        for position, obs in observations.items()
    )
    if not plain:
        raise ValueError(
            "the observations to share are not the rCRS's own base at each position "
            "that has one, with no depth and no second allele"
        )


def shared_for(source_format: str) -> _Shared | None:
    """The shared observations registered for ``source_format``, if any."""
    return _REGISTERED.get(source_format)


def differences(profile: AlleleProfile) -> Apart | None:
    """Where ``profile``, as it is now, is not its reader's shared observations; None if
    it has none registered, holds under half of them, or shares under half of what it
    holds: such a profile is read in full."""
    shared = _REGISTERED.get(profile.source_format)
    if shared is None:
        return None
    observations = profile.observations
    theirs = shared.observations
    # A fragment: reading what it holds is shorter than listing what it lacks
    if 2 * len(observations) < len(theirs):
        return None
    # One pass and no Python call for an entry: each observation against the shared
    # object at its own key, by identity. An equal observation that is another object
    # (with a depth, a quality, a second allele, or none of them) is the profile's own
    not_shared = map(is_not, observations.values(), map(theirs.get, observations))
    own = tuple(compress(observations, not_shared))
    if 2 * len(own) > len(observations):
        return None
    if len(observations) - len(own) == len(theirs):
        # every shared observation is in the profile, at its own position
        return Apart(own, (), observations)
    return Apart(own, tuple(sorted(shared.positions.difference(observations))), observations)
