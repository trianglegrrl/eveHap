"""Mixed and shallow sites, counted for the report (TASKS.md G4, G11).

A site is mixed where the input shows more than one allele: reads that disagree, a VCF or
array genotype with two alleles, or an ambiguity code in a FASTA or HSD sequence. Reads
that disagree are heteroplasmy only when enough of them do: a 1:1 split at depth 2, or one
stray read in five, is what sequencing errors and damage give, and raised HETEROPLASMY for
every simulated 2-10x BAM. Such a site is counted as unresolved instead. Nothing here
changes what is scored: a site the adapter did not call stays unobserved either way.
"""

from collections.abc import Iterator
from dataclasses import dataclass
from typing import Optional

from evehap.core.profile import READS_FORMAT, AlleleObservation, AlleleProfile

#: Reads a site needs before a disagreement among them is called heteroplasmy. LOW_DEPTH's
#: threshold: below it the mean depth is already warned of as too low to trust single
#: reads, and at depth 10 a 10% minor allele (HETEROPLASMY_THRESHOLD) is a whole read.
MIN_HETEROPLASMY_DEPTH = 10
#: Reads the minor allele needs before a site is called heteroplasmic. At base quality 20
#: (the BAM adapter's default floor) a read is wrong about 1 time in 100, and wrong to one
#: given base about 1 in 300: two such reads at a 10-read site happen at roughly 1 site in
#: 2,000, a handful per genome; three, at about 1 in 200,000. One damaged or misplaced read
#: is common at low depth; three agreeing ones are not.
MIN_MINOR_ALLELE_READS = 3

#: Mean read depth below which LOW_DEPTH is raised; positions read by fewer reads are
#: counted (``low_depth_positions``)
LOW_DEPTH = 10


@dataclass(frozen=True)
class MixedSites:
    """Mixed sites of a profile.

    Attributes:
        mixed: Sites behind the profile's ``mixed_site_warning`` (HETEROPLASMY or
            AMBIGUOUS_BASE): every mixed site of input without reads; for reads, those
            at least MIN_HETEROPLASMY_DEPTH deep with at least MIN_MINOR_ALLELE_READS
            reads of the minor allele
        unresolved: Read sites left out of scoring because the reads disagree, but too
            shallow or with too few minor-allele reads to be heteroplasmy
    """

    mixed: int
    unresolved: int


def _minor_reads(obs: AlleleObservation) -> int:
    """Reads of the second commonest allele at a read site."""
    fractions = sorted(obs.alleles.values(), reverse=True)
    minor = fractions[1] if len(fractions) > 1 else 0.0
    return round(minor * (obs.depth or 0))


def is_heteroplasmy(obs: AlleleObservation) -> bool:
    """Whether a read site's disagreement is deep enough to be heteroplasmy."""
    depth = obs.depth or 0
    return depth >= MIN_HETEROPLASMY_DEPTH and _minor_reads(obs) >= MIN_MINOR_ALLELE_READS


def _mixed_observations(profile: AlleleProfile) -> Iterator[AlleleObservation]:
    """Called sites that list a minor allele above HETEROPLASMY_THRESHOLD."""
    return (obs for obs in profile.observations.values() if obs.is_heteroplasmic)


def mixed_site_counts(profile: AlleleProfile) -> MixedSites:
    """The profile's mixed sites: those its warning is raised for, and for reads those
    left out of scoring that are not heteroplasmy. A called read site whose minor allele
    is too thin is neither: it was scored, its stray reads outvoted."""
    left_out = list(profile.heteroplasmic_sites.values())
    called = list(_mixed_observations(profile))
    if profile.source_format != READS_FORMAT:
        return MixedSites(mixed=len(left_out) + len(called), unresolved=0)
    deep = sum(1 for obs in left_out if is_heteroplasmy(obs))
    return MixedSites(
        mixed=deep + sum(1 for obs in called if is_heteroplasmy(obs)),
        unresolved=len(left_out) - deep,
    )


def low_depth_positions(profile: AlleleProfile) -> Optional[int]:
    """Observed positions read by fewer than LOW_DEPTH reads; None for input without
    read depth (FASTA, HSD, arrays, a VCF without DP)."""
    depths = [obs.depth for obs in profile.observations.values() if obs.depth is not None]
    if not depths:
        return None
    return sum(1 for depth in depths if depth < LOW_DEPTH)
