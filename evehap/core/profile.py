"""AlleleProfile and AlleleObservation data structures for eveHap.

These are the core data structures that represent mtDNA allele observations
from any input source (BAM, VCF, FASTA, etc.).
"""

import copy
import math
from collections.abc import Collection, Iterable, Mapping
from dataclasses import dataclass
from functools import cached_property
from types import MappingProxyType
from typing import Any

from evehap.core.indels import insertion_anchors, right_align_insertion
from evehap.core.letter_case import upper_case
from evehap.core.roots import rcrs_sequence
from evehap.output.result import HETEROPLASMY

# mtDNA genome length (rCRS)
MTDNA_LENGTH = 16569

#: Minor allele share at or above which a site is heteroplasmic. Chosen with the first
#: profile (9eb8e99), not tuned on data; the VCF allele fraction follows it
#: (vcf_calls.MIN_MAJOR_ALLELE_FRACTION). See TASKS.md I5
HETEROPLASMY_THRESHOLD = 0.10

# Bases an insertion may hold
INSERTED_BASES = frozenset("ACGTN")

# Profile metadata keys set when the read-level damage filter ran (adapters/bam.py):
# whether it ran, and how many read bases it ignored
DAMAGE_FILTERED = "damage_filtered"
DAMAGE_MASKED_BASES = "damage_masked_bases"

#: source_format of profiles read from BAM or CRAM reads (BAMAdapter.format_name)
READS_FORMAT = "BAM"
#: source_format of profiles read from a VCF (VCFAdapter.format_name)
VCF_FORMAT = "VCF"
#: source_format of profiles read from a FASTA (FASTAAdapter.format_name)
FASTA_FORMAT = "FASTA"


@dataclass(frozen=True)
class AlleleObservation:
    """Allele observation at a single mtDNA position.

    Represents the observed allele(s) at a position in the mtDNA genome,
    along with associated quality metrics. An observation cannot change once made
    (its alleles are a read-only copy of those given), so profiles can share it;
    ``dataclasses.replace`` makes a changed one.

    Attributes:
        position: 1-based position in mtDNA (1-16569)
        ref_allele: rCRS reference allele at this position
        alleles: Read-only mapping of allele to frequency (e.g., {'G': 0.98, 'A': 0.02})
        depth: Read depth at position (None for FASTA/microarray); a VCF's FORMAT DP
            declared Type=Float is a float
        quality: Mean base quality (None if unavailable)
        source: Source format identifier ('bam', 'vcf', 'fasta', etc.)
        read_end_distance: Fewest bases between the called base and its read's nearer end,
            among the reads showing the called base (soft clips counted as part of the
            read, as the damage filter counts them); None unless the BAM adapter read
            each read (``--damage-filter``)
        other_states: The other states written at the position beside the observation's
            own: an HSD line that writes two different tokens there (``152C 152A``) keeps
            both, and the tree chooses (TASKS.md B23, R-286). A state the tree expects is
            carried if it is the major allele or one of these. Empty for every other input
    """

    position: int
    ref_allele: str
    alleles: Mapping[str, float]
    depth: float | None = None
    quality: float | None = None
    source: str = "unknown"
    read_end_distance: int | None = None
    other_states: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        """Validate the observation."""
        if not 1 <= self.position <= MTDNA_LENGTH:
            raise ValueError(f"Position {self.position} out of range [1, {MTDNA_LENGTH}]")
        if not self.alleles:
            raise ValueError("At least one allele must be provided")
        if not self.ref_allele:
            raise ValueError("Reference allele must be provided")
        object.__setattr__(self, "alleles", MappingProxyType(dict(self.alleles)))

    @cached_property
    def major_allele(self) -> str:
        """Return the most frequent allele.

        In case of a tie, returns the alphabetically first allele. Found once: the alleles
        cannot change, and scoring asks for it hundreds of times a sample (TASKS.md F2).
        ``dataclasses.replace`` makes a new observation, which finds its own.
        """
        if not self.alleles:
            raise ValueError("No alleles present")

        max_freq = max(self.alleles.values())
        # Get all alleles with max frequency (handle ties)
        candidates = [a for a, f in self.alleles.items() if f == max_freq]
        # Return alphabetically first to ensure consistency
        return sorted(candidates)[0]

    @property
    def is_variant(self) -> bool:
        """True if major allele differs from reference allele."""
        return self.major_allele != self.ref_allele

    @property
    def is_heteroplasmic(self) -> bool:
        """True if multiple alleles present above heteroplasmy threshold.

        Default threshold is 10% minor allele frequency.
        """
        if len(self.alleles) <= 1:
            return False

        # Count alleles above threshold
        above_threshold = sum(1 for freq in self.alleles.values() if freq >= HETEROPLASMY_THRESHOLD)
        return above_threshold > 1

    def allele_frequency(self, allele: str) -> float:
        """Get frequency of specific allele, 0.0 if absent.

        Args:
            allele: The allele to query (A, C, G, T, or other)

        Returns:
            Frequency of the allele (0.0-1.0), or 0.0 if not present
        """
        return self.alleles.get(allele, 0.0)


#: One placement of a deletion beside ambiguity codes: the observation at each position
#: it may cover, None for one with none
DeletionReading = dict[int, AlleleObservation | None]


def other_states_apart(
    observations: Mapping[int, "AlleleObservation"], reference: str, shown: Collection[str]
) -> list[tuple[int, str]]:
    """(position, state) where an HSD line wrote two states and the observation's own is
    the ``reference`` base there, or is not one of ``shown``, and another of its states
    (``AlleleObservation.other_states``) is shown and is not that base: the first such.
    The position is then a variant of the sample though its own state is not one, as its
    row lists it, whichever token was written first (TASKS.md B23, R-286 and R-293)."""
    found = []
    for position, obs in observations.items():
        base = reference[position - 1]
        if obs.other_states and (obs.major_allele == base or obs.major_allele not in shown):
            apart = [state for state in obs.other_states if state in shown and state != base]
            found += [(position, apart[0])] if apart else []
    return found


def other_variants(observations: Iterable[AlleleObservation]) -> list[tuple[int, str, str]]:
    """(position, ref, state) of each other state written at a position beside its
    observation's own (``AlleleObservation.other_states``) that is not the reference base."""
    return [
        (obs.position, obs.ref_allele, state)
        for obs in observations
        if obs.other_states
        for state in obs.other_states
        if state != obs.ref_allele
    ]


class AlleleProfile:
    """Complete mtDNA allele profile for a sample.

    Stores allele observations for all covered positions and provides
    methods for querying the profile.

    Attributes:
        sample_id: Sample identifier
        source_format: Source format ('bam', 'vcf', 'fasta', etc.)
        observations: Dictionary mapping position to AlleleObservation
        covered_positions: Set of all covered positions
        metadata: Additional sample metadata
    """

    def __init__(
        self,
        sample_id: str,
        source_format: str,
        assumes_full_coverage: bool = False,
    ) -> None:
        """Initialize an AlleleProfile.

        Args:
            sample_id: Sample identifier
            source_format: Source format identifier
            assumes_full_coverage: If True, missing positions are assumed to be
                covered with the reference allele. This is typical for VCF data
                where only variants are recorded.
        """
        self.sample_id = sample_id
        self.source_format = source_format
        self.assumes_full_coverage = assumes_full_coverage
        self.observations: dict[int, AlleleObservation] = {}
        self.covered_positions: set[int] = set()
        # Positions the input has a record for but no usable call (no-call, ambiguous
        # genotype, heteroplasmic site), or that a gVCF or callable-regions BED does not
        # observe. Never read as reference, even when assumes_full_coverage is True.
        self.unobserved_positions: set[int] = set()
        # Heteroplasmic sites left out of scoring, kept so they can be reported
        self.heteroplasmic_sites: dict[int, AlleleObservation] = {}
        # The QC warning a mixed site raises: HETEROPLASMY for reads or a genotype that
        # show a mixture, AMBIGUOUS_BASE where the input wrote an ambiguity code (FASTA, HSD)
        self.mixed_site_warning = HETEROPLASMY
        # Inserted bases after an anchor position. Only meaningful if the input can
        # show insertions (observes_insertions); microarray input cannot.
        self.insertions: dict[int, str] = {}
        self.observes_insertions = False
        # Anchors whose base is observed but whether bases are inserted after it is not
        # (no read spans the repeat an insertion there may be written in)
        self.unknown_insertions: set[int] = set()
        # Anchors an insertion holding N or an ambiguity code may be stored at
        # (add_unknown_insertion): no insertion is known there, whatever else is added
        self.unknown_insertion_anchors: set[int] = set()
        # For each deletion beside an ambiguity code that the sample's sequence lets
        # sit at several placements, its reading at each (5' to 3'); the profile holds
        # the 3'-most until the tree's states choose (evehap.core.deletion_placement)
        self.deletion_placements: list[tuple[DeletionReading, ...]] = []
        # False when the input cannot say which positions were measured (a variant-only
        # VCF): coverage is then reported as unknown, see reported_coverage()
        self.coverage_is_measured = True
        # QC warning codes the adapter raises about its input (keys of QC_WARNINGS)
        self.input_warnings: list[str] = []
        self.metadata: dict[str, Any] = {}

    def copy_with(self, **changes: Any) -> "AlleleProfile":
        """A new profile carrying every attribute of this one, with ``changes`` applied.

        Every attribute is copied, so a profile derived from another (filtered, translated)
        keeps its no-calls, insertions, coverage flags and warnings (TASKS.md B14), and
        containers are copied so that changing the new profile leaves this one as it was.
        The observations in them are shared: they cannot be changed (AlleleObservation).

        Raises:
            TypeError: If a change names an attribute the profile does not have
        """
        unknown = sorted(set(changes) - set(vars(self)))
        if unknown:
            raise TypeError(f"AlleleProfile has no attribute(s) {', '.join(unknown)}")
        new = copy.copy(self)
        for name, value in vars(self).items():
            setattr(new, name, changes[name] if name in changes else copy.copy(value))
        return new

    def add_observation(self, obs: AlleleObservation) -> None:
        """Add an allele observation at a position.

        If an observation already exists at this position, it is replaced.

        Args:
            obs: The AlleleObservation to add
        """
        self.observations[obs.position] = obs
        self.covered_positions.add(obs.position)

    def mark_unobserved(self, position: int) -> None:
        """Record that the input has a site here but no usable call.

        Args:
            position: 1-based mtDNA position
        """
        self.unobserved_positions.add(position)

    def add_heteroplasmic_site(self, obs: AlleleObservation, positions: Iterable[int]) -> None:
        """Record a heteroplasmic site for reporting; its positions become unobserved.

        Args:
            obs: Observation holding the site's alleles and fractions
            positions: The positions the site spans
        """
        self.heteroplasmic_sites[obs.position] = obs
        for position in positions:
            self.mark_unobserved(position)

    def add_insertion(self, anchor: int, bases: str, placed: bool = False) -> None:
        """Record bases inserted after ``anchor`` (replaces any earlier record there).

        The insertion is stored at its 3'-most equivalent anchor in rCRS, where the
        tree's insertions are compared (``evehap.core.indels``): ``56.1T`` is kept as
        ``60.1T``. A reader that has ``placed`` it says so, and it is stored where given:
        the HSD reader stops an insertion before a position its line lists, where the
        sample is not the rCRS (TASKS.md B23 gap 10).

        Raises:
            ValueError: If the anchor is out of range or the bases are not A, C, G, T, N
        """
        bases = bases.upper()
        if not 1 <= anchor <= MTDNA_LENGTH:
            raise ValueError(f"Insertion anchor {anchor} out of range [1, {MTDNA_LENGTH}]")
        if not bases or not set(bases) <= INSERTED_BASES:
            raise ValueError(f"Inserted bases must be A, C, G, T or N, got {bases!r}")
        if not placed:
            anchor, bases = right_align_insertion(anchor, bases, rcrs_sequence())
        if anchor not in self.unknown_insertion_anchors:
            self.insertions[anchor] = bases

    def add_unknown_insertion(self, anchor: int, bases: str) -> None:
        """Record bases inserted after ``anchor`` that are not all A, C, G or T (an N or an
        ambiguity code): bases are inserted, but not which, so the insertion is unknown
        at every anchor they may be stored at (``evehap.core.indels.insertion_anchors``),
        not read as a base that matches nothing. The anchors' own bases stay observed.
        A known insertion at one of those anchors, added before or after, is unknown too:
        it may be all of what is inserted there or part of it.

        Raises:
            ValueError: If the anchor is out of range or no bases are given
        """
        if not 1 <= anchor <= MTDNA_LENGTH:
            raise ValueError(f"Insertion anchor {anchor} out of range [1, {MTDNA_LENGTH}]")
        if not bases:
            raise ValueError("No inserted bases given")
        for stored in insertion_anchors(anchor, upper_case(bases), rcrs_sequence()):
            self.insertions.pop(stored, None)
            self.unknown_insertions.add(stored)
            self.unknown_insertion_anchors.add(stored)

    def inserted_bases(self, anchor: int) -> str | None:
        """Bases inserted after ``anchor``: ``""`` if none, None if the input cannot tell.

        The input can tell if it shows insertions at all and the anchor is observed
        (covered, or assumed reference and not marked unobserved), and its insertion is
        not marked unknown (``unknown_insertions``).
        """
        if not self.observes_insertions:
            return None
        if anchor in self.insertions:
            return self.insertions[anchor]
        if anchor in self.unobserved_positions or anchor in self.unknown_insertions:
            return None
        if anchor in self.covered_positions or self.assumes_full_coverage:
            return ""
        return None

    def has_insertion(self, anchor: int, index: int, bases: str) -> bool | None:
        """Whether ``bases`` are inserted after ``anchor``, starting at insertion ``index``.

        ``2232.1A`` is (2232, 1, "A"); ``8289.2C`` asks for C as the second inserted base.

        Returns:
            True or False, or None if the input cannot show insertions at the anchor
        """
        inserted = self.inserted_bases(anchor)
        if inserted is None:
            return None
        start = index - 1
        return inserted[start : start + len(bases)] == bases.upper()

    def get_allele(self, position: int) -> str | None:
        """Get major allele at position, None if not covered.

        Args:
            position: 1-based mtDNA position

        Returns:
            Major allele at position, or None if position is not covered
        """
        obs = self.observations.get(position)
        if obs is None:
            return None
        return obs.major_allele

    def called_allele(self, position: int, reference: str | None) -> str | None:
        """The allele the sample is read as at ``position`` when it is scored.

        An observation is a call (the adapter called it by its own rule; a site it could
        not call is not an observation), read as its major allele, whatever minor alleles
        it lists. A position without one is read as ``reference``'s base if the profile
        assumes full coverage and the position is not marked unobserved; otherwise None.

        Args:
            position: 1-based mtDNA position
            reference: The sequence positions without an observation are read from, or
                None if none is
        """
        obs = self.observations.get(position)
        if obs is not None:
            return obs.major_allele
        if reference is None or not self.assumes_full_coverage:
            return None
        if position in self.unobserved_positions or position > len(reference):
            return None
        return reference[position - 1].upper()

    def get_observation(self, position: int) -> AlleleObservation | None:
        """Get full observation at position.

        Args:
            position: 1-based mtDNA position

        Returns:
            AlleleObservation at position, or None if not covered
        """
        return self.observations.get(position)

    def is_derived(self, position: int, derived_allele: str) -> bool | None:
        """Check if position has derived allele.

        Args:
            position: 1-based mtDNA position
            derived_allele: The allele to check for

        Returns:
            True if position has derived allele, False if not,
            None if position is not covered
        """
        allele = self.get_allele(position)
        if allele is None:
            return None
        return allele == derived_allele

    def coverage_fraction(self) -> float:
        """Fraction of mtDNA genome covered (0.0-1.0).

        If assumes_full_coverage is True (a VCF), every position without a record is
        assumed covered, so this is 1.0 less the positions marked unobserved. For a
        plain VCF that is an assumption, not a measurement (TASKS.md G3); a gVCF or a
        callable-regions BED marks every position it does not observe (H1).

        Returns:
            Fraction of the 16569 bp mtDNA genome that has coverage
        """
        return self.covered_count() / MTDNA_LENGTH

    def covered_count(self) -> int:
        """How many positions coverage_fraction() counts as covered: the positions with
        an observation, or, with assumes_full_coverage, every position not marked
        unobserved (all of them assumed for a plain VCF; those a gVCF's blocks or a
        callable-regions BED observe, TASKS.md H1)."""
        if self.assumes_full_coverage:
            unobserved = self.unobserved_positions - self.covered_positions
            return MTDNA_LENGTH - len(unobserved)
        return len(self.covered_positions)

    def reported_coverage(self) -> float | None:
        """Coverage to show the user: coverage_fraction(), or None if it is not measured.

        A plain variant-only VCF never says which positions were sequenced, so its
        coverage is unknown. Method selection and confidence still use
        coverage_fraction(), where unlisted positions are assumed reference. A gVCF or
        a callable-regions BED measures it (TASKS.md H1).
        """
        if not self.coverage_is_measured:
            return None
        return self.coverage_fraction()

    def has_data(self) -> bool:
        """True if any position is observed or assumed to be reference."""
        return self.assumes_full_coverage or bool(self.covered_positions)

    def mean_depth(self) -> float | None:
        """Mean read depth across covered positions.

        Only considers observations that have depth information.

        Returns:
            Mean depth, or None if no observations have depth
        """
        depths = [obs.depth for obs in self.observations.values() if obs.depth is not None]
        if not depths:
            return None
        # fsum: exact, so the mean does not depend on the order the sites were added (M5)
        return math.fsum(depths) / len(depths)

    def get_variants(self) -> list[tuple[int, str, str]]:
        """Return list of (position, ref, alt) variants vs reference.

        Returns:
            List of tuples (position, ref_allele, alt_allele) for all
            positions where the major allele differs from reference, then each other
            state written at a position (``AlleleObservation.other_states``) that differs
        """
        # ``is_variant``, asked here of every observation without a call for each (R15)
        variants = [
            (pos, obs.ref_allele, obs.major_allele)
            for pos, obs in self.observations.items()
            if obs.major_allele != obs.ref_allele
        ]
        return variants + other_variants(self.observations.values())

    def __repr__(self) -> str:
        """Return string representation."""
        return (
            f"AlleleProfile(sample_id={self.sample_id!r}, "
            f"source={self.source_format!r}, "
            f"positions={len(self.covered_positions)}, "
            f"coverage={self.coverage_fraction():.1%})"
        )
