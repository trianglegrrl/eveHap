"""What classification reads from every observation of a profile, read once (TASKS.md R15).

Classifying a sample asked each of its observations the same questions on pass after pass:
whether it is a variant (for the sample's weight, twice, and for the private variants),
whether it lists a second allele (for the count of mixed sites, twice, and for their list)
and how deep it is (for the mean depth, three times, and for the shallow positions). A
complete sequence has 16,569 observations, nearly all of them the reference's base. The
facts are those answers from one reading of the profile, handed to each of those readers.

They are the facts of one profile as it was when they were read: a reader given the facts
of another profile refuses them, and nothing keeps them on the profile, so
a profile changed afterwards is simply read again.

A profile that is mostly its reader's shared reference observations (a complete FASTA
record, an HSD row) is read only where it is not (``evehap.core.shared_observations``,
TASKS.md R20): a shared observation is no variant, no mixed site and has no depth. The
positions found are handed on with the facts (``ProfileFacts.apart``), so the profile's
answers for a tree's states are read from the same ones.
"""

import math
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field

from evehap.core.profile import AlleleObservation, AlleleProfile, other_variants
from evehap.core.shared_observations import Apart, differences


@dataclass(frozen=True)
class ProfileFacts:
    """One profile's observations, as classification reads them.

    Attributes:
        profile: The profile they were read from
        variants: ``profile.get_variants()``: (position, reference allele, major allele)
            where they differ, in the profile's order
        mixed: The observations that are heteroplasmic (``is_heteroplasmic``), in the
            profile's order
        depths: The depth of each observation that has one, in the profile's order
        mean_depth: ``profile.mean_depth()``: the mean of ``depths``, None if there are none
        apart: Where the profile is not its reader's shared observations, if the facts
            were read from those positions alone; None if every observation was read
    """

    profile: AlleleProfile = field(repr=False, compare=False)
    variants: tuple[tuple[int, str, str], ...]
    mixed: tuple[AlleleObservation, ...]
    depths: tuple[float, ...]
    mean_depth: float | None
    apart: Apart | None = field(default=None, compare=False)


def profile_facts(profile: AlleleProfile) -> ProfileFacts:
    """The facts of ``profile`` as it is now."""
    apart = differences(profile)
    if apart is None:
        variants = tuple(profile.get_variants())
        mixed = _mixed(profile)
        depths = _depths(profile)
    else:
        # The observations that are not the shared reference's, in the profile's order
        observations = profile.observations
        own = [observations[position] for position in apart.own]
        # the dictionary's key, as ``get_variants`` reads it
        variants = tuple(
            (position, obs.ref_allele, obs.major_allele)
            for position, obs in zip(apart.own, own, strict=True)
            if obs.major_allele != obs.ref_allele
        ) + tuple(other_variants(own))
        mixed = _mixed_among(own)
        depths = _depths_among(own)
    return ProfileFacts(
        profile=profile,
        variants=variants,
        mixed=mixed,
        depths=depths,
        # fsum: exact, so the mean does not depend on the order the sites were added (M5)
        mean_depth=math.fsum(depths) / len(depths) if depths else None,
        apart=apart,
    )


def _mixed(profile: AlleleProfile) -> tuple[AlleleObservation, ...]:
    return _mixed_among(profile.observations.values())


def _mixed_among(observed: Iterable[AlleleObservation]) -> tuple[AlleleObservation, ...]:
    # Only an observation that lists two alleles can be mixed
    return tuple(obs for obs in observed if len(obs.alleles) > 1 and obs.is_heteroplasmic)


def _depths(profile: AlleleProfile) -> tuple[float, ...]:
    return _depths_among(profile.observations.values())


def _depths_among(observed: Iterable[AlleleObservation]) -> tuple[float, ...]:
    return tuple(depth for obs in observed if (depth := obs.depth) is not None)


def _checked(profile: AlleleProfile, facts: ProfileFacts) -> ProfileFacts:
    """``facts``, which must be those of ``profile``.

    Raises:
        ValueError: If ``facts`` were read from another profile
    """
    if facts.profile is not profile:
        raise ValueError(
            f"the facts given are of another profile ({facts.profile.sample_id!r}), "
            f"not of {profile.sample_id!r}"
        )
    return facts


def variants_of(
    profile: AlleleProfile, facts: ProfileFacts | None
) -> Sequence[tuple[int, str, str]]:
    """``profile.get_variants()``, from ``facts`` if given.

    Raises:
        ValueError: If ``facts`` were read from another profile
    """
    return profile.get_variants() if facts is None else _checked(profile, facts).variants


def apart_of(profile: AlleleProfile, facts: ProfileFacts | None) -> Apart | None:
    """Where ``profile`` is not its reader's shared observations, from ``facts`` if they
    say; None if they do not, or if the profile has been given another dictionary of
    observations since.

    Raises:
        ValueError: If ``facts`` were read from another profile
    """
    if facts is None:
        return None
    apart = _checked(profile, facts).apart
    if apart is None or apart.observations is not profile.observations:
        return None
    return apart


def mixed_of(profile: AlleleProfile, facts: ProfileFacts | None) -> tuple[AlleleObservation, ...]:
    """The profile's heteroplasmic observations, in its order, from ``facts`` if given.

    Raises:
        ValueError: If ``facts`` were read from another profile
    """
    return _mixed(profile) if facts is None else _checked(profile, facts).mixed


def depths_of(profile: AlleleProfile, facts: ProfileFacts | None) -> tuple[float, ...]:
    """The depth of each observation that has one, from ``facts`` if given.

    Raises:
        ValueError: If ``facts`` were read from another profile
    """
    return _depths(profile) if facts is None else _checked(profile, facts).depths


def mean_depth_of(profile: AlleleProfile, facts: ProfileFacts | None) -> float | None:
    """``profile.mean_depth()``, from ``facts`` if given.

    Raises:
        ValueError: If ``facts`` were read from another profile
    """
    return profile.mean_depth() if facts is None else _checked(profile, facts).mean_depth
