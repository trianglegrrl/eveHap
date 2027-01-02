"""The mixed sites of a sample, and whether their minor alleles form a second haplotype
(TASKS.md H3).

Each mixed site (``evehap.core.mixed_sites``: the sites behind ``mixed_sites``) is listed
with its alleles. Where the input measured how much of each allele there is (reads, a VCF
with ``AD`` or a known caller's ``AF``), the commonest allele is the major and the next the
minor; FASTA, HSD, array input and a bare VCF genotype only say which alleles are present.

The minor haplotype is the sample read with each measured mixed site's minor allele in
place of its major one. Elsewhere a site stands for the minor haplotype only where a second
allele could have shown and none did: for reads, a site called with no read against it and
at least MIN_HETEROPLASMY_DEPTH reads; a site listing any other allele, or shallower, is
left unobserved, and so is whether the sample's insertions are in it. It is classified as
the sample is. Nothing here changes the sample's own
call: the summary is computed after it, from a copy.
"""

from collections.abc import Callable, Iterable
from dataclasses import dataclass

from evehap.core import either
from evehap.core.mixed_sites import MIN_HETEROPLASMY_DEPTH, is_heteroplasmy
from evehap.core.polys import Insertion, state_of
from evehap.core.profile import READS_FORMAT, VCF_FORMAT, AlleleObservation, AlleleProfile
from evehap.core.profile_facts import ProfileFacts, mixed_of
from evehap.core.roots import rcrs_sequence
from evehap.output.result import SECOND_HAPLOTYPE

#: Profile metadata key: positions of a VCF whose mixed genotype came without ``AD`` or a
#: known caller's ``AF`` (a bare ``0/1``): their alleles are present, not measured
MIXED_WITHOUT_FRACTIONS = "mixed_without_fractions"
#: Profile metadata key, True for a VCF sample with a record whose allele shares were
#: measured (``AD``, or a known caller's ``AF``; ``vcf_calls.allele_fractions``). A VCF
#: sample without it measures nothing, mixed sites or none: like FASTA and HSD, its
#: verdict is NOT_MEASURED (owner, 2026-12-10, K5)
MEASURES_ALLELE_SHARES = "measures_allele_shares"
#: Profile metadata key, set with ``--damage-filter``: sites that would have been mixed
#: sites but for the damage-type minority bases the filter left out (TASKS.md I14)
DAMAGE_REMOVED_MIXED_SITES = "damage_removed_mixed_sites"

#: Formats whose mixed sites can carry measured allele fractions
_MEASURING_FORMATS = frozenset({READS_FORMAT, VCF_FORMAT})
#: Bases a minor allele must be to be read into the minor haplotype
_BASES = frozenset("ACGT")

#: Fewest measured mixed sites with a base as the minor allele before the minor haplotype
#: is classified: one or two are what heteroplasmy at hotspots gives (TASKS.md H3)
MIN_MINOR_SITES = 3
#: Fewest of those sites the minor haplogroup must carry the minor allele of, and the
#: share of them it must carry, for the verdict SECOND_HAPLOTYPE (TASKS.md H3)
MIN_MINOR_SUPPORT = 3
MIN_MINOR_SUPPORT_SHARE = 0.75

#: ``minor_verdict`` values, with SECOND_HAPLOTYPE (from ``evehap.output.result``)
NOT_SHOWN = "not_shown"
TOO_FEW_SITES = "too_few_sites"
NOT_MEASURED = "not_measured"
#: The summary itself failed (a bug): the row keeps its call, the minor fields are empty
SUMMARY_FAILED = "error"


class MinorSummaryWarning(UserWarning):
    """The minor-allele summary of a sample failed; its row keeps its call."""


@dataclass(frozen=True)
class MixedSite:
    """One mixed site.

    Attributes:
        position: 1-based rCRS position
        alleles: The alleles shown, commonest first when measured (ties and unmeasured
            sites alphabetically)
        fractions: Each allele's share, in the order of ``alleles``; None when the input
            only says which alleles are present
        depth: Reads at the site; None without read depth
    """

    position: int
    alleles: tuple[str, ...]
    fractions: tuple[float, ...] | None
    depth: float | None

    @property
    def minor(self) -> str | None:
        """The measured minor allele: the second commonest, when it is less common than
        the first; None for a tie or an unmeasured site."""
        if self.fractions is None or len(self.fractions) < 2:
            return None
        if self.fractions[1] >= self.fractions[0]:
            return None
        return self.alleles[1]

    @property
    def minor_base(self) -> str | None:
        """``minor`` when it is a base and every allele of the site is one character (a base
        or a read deletion), the only kind read into the minor haplotype. A VCF indel keeps
        its padded alleles (``A`` and ``AC``), so its REF is never taken for a base."""
        minor = self.minor
        if minor not in _BASES or any(len(allele) != 1 for allele in self.alleles):
            return None
        return minor

    def to_dict(self) -> dict[str, object]:
        """The site for JSON: major and minor only when measured and not tied. An allele is
        a base, ``-`` (reads that delete it) or, for a VCF indel, the record's allele."""
        minor = self.minor
        return {
            "position": self.position,
            "alleles": list(self.alleles),
            "major": None if minor is None else self.alleles[0],
            "minor": minor,
            "fractions": None if self.fractions is None else [round(f, 4) for f in self.fractions],
            "depth": self.depth,
        }


@dataclass(frozen=True)
class MinorSummary:
    """What the minor alleles say (TASKS.md H3).

    Attributes:
        haplogroup: The minor haplotype's call; None when it was not classified
        support: Measured minor bases the minor haplogroup carries; None when not classified
        conflict: Measured minor bases it does not carry; None when not classified
        verdict: SECOND_HAPLOTYPE, NOT_SHOWN, TOO_FEW_SITES or NOT_MEASURED
    """

    haplogroup: str | None
    support: int | None
    conflict: int | None
    verdict: str


def _measured(profile: AlleleProfile, position: int) -> bool:
    if profile.source_format not in _MEASURING_FORMATS:
        return False
    return position not in profile.metadata.get(MIXED_WITHOUT_FRACTIONS, frozenset())


def _site(profile: AlleleProfile, obs: AlleleObservation) -> MixedSite:
    """``obs`` as a MixedSite."""
    if not _measured(profile, obs.position):
        return MixedSite(obs.position, tuple(sorted(obs.alleles)), None, obs.depth)
    ranked = sorted(obs.alleles.items(), key=lambda item: (-item[1], item[0]))
    return MixedSite(
        obs.position,
        tuple(allele for allele, _ in ranked),
        tuple(fraction for _, fraction in ranked),
        obs.depth,
    )


def mixed_site_list(
    profile: AlleleProfile, facts: ProfileFacts | None = None
) -> tuple[MixedSite, ...]:
    """The sites ``mixed_site_counts(profile).mixed`` counts, by position. ``facts`` is
    ``profile_facts(profile)`` if the caller has it."""
    left_out = profile.heteroplasmic_sites.values()
    called = mixed_of(profile, facts)
    reads = profile.source_format == READS_FORMAT
    chosen = [obs for obs in (*left_out, *called) if not reads or is_heteroplasmy(obs)]
    return tuple(_site(profile, obs) for obs in sorted(chosen, key=lambda o: o.position))


def _stands_for_minor(profile: AlleleProfile, obs: AlleleObservation) -> bool:
    """Whether a called site's major allele may stand for the minor haplotype too."""
    if len(obs.alleles) > 1:
        return False
    if profile.source_format != READS_FORMAT:
        return True
    return (obs.depth or 0) >= MIN_HETEROPLASMY_DEPTH


def minor_profile(profile: AlleleProfile, sites: Iterable[MixedSite]) -> AlleleProfile:
    """A copy of ``profile`` read as its minor haplotype (module docstring)."""
    minors = {site.position: site for site in sites if site.minor_base is not None}
    kept = {
        pos: obs
        for pos, obs in profile.observations.items()
        if pos not in minors and _stands_for_minor(profile, obs)
    }
    dropped = set(profile.observations) - set(kept) - set(minors)
    for pos, site in minors.items():
        kept[pos] = AlleleObservation(
            position=pos,
            ref_allele=rcrs_sequence()[pos - 1],
            alleles={site.minor_base or "": 1.0},
            depth=site.depth,
            source=profile.source_format,
        )
    return profile.copy_with(
        observations=kept,
        covered_positions=(profile.covered_positions - dropped) | set(minors),
        unobserved_positions=(profile.unobserved_positions | dropped) - set(minors),
        heteroplasmic_sites={},
        # The sample's insertions say nothing sure of a minority's: unknown there
        insertions={},
        unknown_insertions=profile.unknown_insertions | set(profile.insertions),
    )


def minor_support(
    sites: Iterable[MixedSite], expected: Iterable[tuple[int, str]]
) -> tuple[int, int]:
    """(carried, not carried): of the sites' minor bases, those a haplogroup with these
    expected states (changes from rCRS) carries, and those it does not."""
    states: dict[int, set[str]] = {}
    for pos, key in expected:
        # An insertion after a position says nothing of the base at it
        if not isinstance(state_of(pos, key), Insertion):
            # an either state carries each state it contains (TASKS.md A43)
            states.setdefault(pos, set()).update(either.MEMBERS.get(key, (key,)))
    rcrs = rcrs_sequence()
    carried = conflicting = 0
    for site in sites:
        if site.minor_base is None:
            continue
        own = states.get(site.position) or {rcrs[site.position - 1]}
        if site.minor_base in own:
            carried += 1
        else:
            conflicting += 1
    return carried, conflicting


def verdict(apart_from_call: bool, support: int, conflict: int) -> str:
    """SECOND_HAPLOTYPE when the minor haplogroup is neither the sample's call nor an
    ancestor of it (``apart_from_call``; such a minor call is no evidence of a second person, but
    one below the call is: sisters mixed make the call back off to their parent) and
    carries at least MIN_MINOR_SUPPORT of the minor bases, and at least
    MIN_MINOR_SUPPORT_SHARE of them; else NOT_SHOWN."""
    if not apart_from_call or support < MIN_MINOR_SUPPORT:
        return NOT_SHOWN
    if support < MIN_MINOR_SUPPORT_SHARE * (support + conflict):
        return NOT_SHOWN
    return SECOND_HAPLOTYPE


@dataclass(frozen=True)
class MinorTree:
    """What the summary asks of the tree and classifier.

    Attributes:
        classify: The call of a profile
        expected_of: A haplogroup's expected states; None for one the tree does not hold
        call_or_ancestor: Whether a haplogroup (second) is the call (first) or an ancestor
            of it
        no_call: The name of no call
        hotspots: Positions of the tree's hotspot polys (``hotspots.hotspot_positions``):
            a minor base there is listed but not used, as recurrent as the poly itself
    """

    classify: Callable[[AlleleProfile], str]
    expected_of: Callable[[str], frozenset[tuple[int, str]] | None]
    call_or_ancestor: Callable[[str, str], bool]
    no_call: str
    hotspots: frozenset[int] = frozenset()


def summarize(
    profile: AlleleProfile, called: str, sites: tuple[MixedSite, ...], tree: MinorTree
) -> MinorSummary:
    """The minor summary of ``profile``, whose own call is ``called``."""
    if profile.source_format not in _MEASURING_FORMATS:
        return MinorSummary(None, None, None, NOT_MEASURED)
    if profile.source_format == VCF_FORMAT and not profile.metadata.get(MEASURES_ALLELE_SHARES):
        return MinorSummary(None, None, None, NOT_MEASURED)
    # Mixed sites none of which was measured (a VCF of bare 0/1 genotypes) say nothing
    if sites and all(site.fractions is None for site in sites):
        return MinorSummary(None, None, None, NOT_MEASURED)
    usable = [
        site for site in sites if site.minor_base is not None and site.position not in tree.hotspots
    ]
    if len(usable) < MIN_MINOR_SITES:
        return MinorSummary(None, None, None, TOO_FEW_SITES)
    minor = tree.classify(minor_profile(profile, usable))
    support, conflict = minor_support(usable, tree.expected_of(minor) or ())
    apart_from_call = minor != tree.no_call and not tree.call_or_ancestor(called, minor)
    return MinorSummary(minor, support, conflict, verdict(apart_from_call, support, conflict))
