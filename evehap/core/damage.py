"""Ancient DNA damage filtering for eveHap.

Deamination in a double-stranded library shows as C>T at a read's 5' end and G>A at its
3' end. A BAM stores a reverse read reverse-complemented, so its 5' C>T appears as a G>A
at the right end of the alignment and its 3' G>A as a C>T at the left end. In reference
(BAM) orientation every read, on either strand, therefore shows C>T near the left end of
its alignment and G>A near the right end (TASKS.md A14). Everything here works in that
orientation.

This module:
1. Estimates damage from a BAM against the rCRS sequence (no MD tag needed)
2. Decides, per read base, whether it may be a deaminated base (read-level filter)
"""

import math
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Iterator, List, Optional, Sequence, Tuple

import pysam

from evehap.core.roots import rcrs_sequence

if TYPE_CHECKING:
    from evehap.core.profile import AlleleProfile

# Bases from each read end the filter drops when they show the damage base. Most
# deamination sits in the first three bases (about 30/15/8% in a typical library, Briggs
# et al. 2007, PNAS 104:14616); further in it falls towards background.
DEFAULT_END_POSITIONS = 3
# Positions from each end the estimate reports one by one
ESTIMATE_POSITIONS = 5
# A base at least this far from both ends is interior: mapDamage profiles are flat there,
# so its C>T / G>A rate is the background (true variants, sequencing error) to subtract
INTERIOR_OFFSET = 10
# Terminal excess over the interior rate that counts as ancient: the old 3% threshold,
# now applied to the excess at the first base rather than to a raw 3-base average
ANCIENT_EXCESS = 0.03
# Below this many reference C (or G) bases at the first (last) read position the 95%
# interval is too wide to tell 0% from several percent (Wilson, 0 of 50: 0-7%)
MIN_TERMINAL_BASES = 50
# Normal quantile for a two-sided 95% interval
Z_95 = 1.96
# Reads sampled for an estimate, spread over the whole contig
DEFAULT_MAX_READS = 10000
# Reads below this mapping quality are not counted (the BAM adapter's default threshold)
MIN_MAPPING_QUALITY = 20

VERDICT_ANCIENT = "ancient"
VERDICT_MODERN = "modern"
VERDICT_INCONCLUSIVE = "inconclusive"


@dataclass(frozen=True)
class BaseCount:
    """Bases showing the damage base, out of bases showing it or the reference base.

    Attributes:
        changed: Bases showing the damage base (T at a reference C, A at a reference G)
        total: Bases showing either the reference base or the damage base
    """

    changed: int = 0
    total: int = 0

    @property
    def rate(self) -> float:
        """Fraction changed; 0.0 when nothing was counted."""
        return self.changed / self.total if self.total else 0.0

    def interval(self) -> Tuple[float, float]:
        """Wilson 95% interval for the rate; (0, 1) when nothing was counted."""
        if not self.total:
            return 0.0, 1.0
        n, p, z2 = self.total, self.rate, Z_95 * Z_95
        centre = (p + z2 / (2 * n)) / (1 + z2 / n)
        half = Z_95 * math.sqrt(p * (1 - p) / n + z2 / (4 * n * n)) / (1 + z2 / n)
        return max(0.0, centre - half), min(1.0, centre + half)


def _excess_bounds(
    by_position: Tuple[BaseCount, ...], interior: BaseCount
) -> Optional[Tuple[float, float]]:
    """95% bounds of the end base's rate less the interior rate; None if too few bases."""
    if not by_position or by_position[0].total < MIN_TERMINAL_BASES:
        return None
    low, high = by_position[0].interval()
    return low - interior.rate, high - interior.rate


@dataclass(frozen=True)
class DamageStats:
    """Damage measured in a BAM, in reference orientation.

    Attributes:
        total_reads: Reads analysed
        ct_by_position: C>T at the i-th base from the alignment's left end (read 5' end)
        ga_by_position: G>A at the i-th base from the alignment's right end (read 3' end)
        ct_interior: C>T at interior bases (background)
        ga_interior: G>A at interior bases (background)
    """

    total_reads: int = 0
    ct_by_position: Tuple[BaseCount, ...] = ()
    ga_by_position: Tuple[BaseCount, ...] = ()
    ct_interior: BaseCount = BaseCount()
    ga_interior: BaseCount = BaseCount()

    @property
    def ct_5prime_rate(self) -> float:
        """C>T at the first base less the interior rate (0.0 if not measured)."""
        first = self.ct_by_position[0] if self.ct_by_position else BaseCount()
        return max(0.0, first.rate - self.ct_interior.rate)

    @property
    def ga_3prime_rate(self) -> float:
        """G>A at the last base less the interior rate (0.0 if not measured)."""
        last = self.ga_by_position[0] if self.ga_by_position else BaseCount()
        return max(0.0, last.rate - self.ga_interior.rate)

    @property
    def damage_rate(self) -> float:
        """Mean of the two terminal excess rates."""
        return (self.ct_5prime_rate + self.ga_3prime_rate) / 2

    @property
    def verdict(self) -> str:
        """``ancient`` if either end's excess is above ANCIENT_EXCESS with 95% confidence;
        ``modern`` if every end with enough bases is below it; else ``inconclusive``
        (also when neither end has MIN_TERMINAL_BASES bases)."""
        bounds = [
            b
            for b in (
                _excess_bounds(self.ct_by_position, self.ct_interior),
                _excess_bounds(self.ga_by_position, self.ga_interior),
            )
            if b is not None
        ]
        if not bounds:
            return VERDICT_INCONCLUSIVE
        if any(low > ANCIENT_EXCESS for low, _ in bounds):
            return VERDICT_ANCIENT
        if all(high < ANCIENT_EXCESS for _, high in bounds):
            return VERDICT_MODERN
        return VERDICT_INCONCLUSIVE

    @property
    def is_ancient(self) -> bool:
        """True if the verdict is ``ancient``."""
        return self.verdict == VERDICT_ANCIENT


class DamageFilter:
    """Read-level filter for deaminated bases, and the damage estimate.

    In reference orientation (see the module docstring) a ``T`` within ``end_positions``
    of the alignment's left end, or an ``A`` within ``end_positions`` of its right end,
    may be a deaminated C or G, whatever the read's strand.
    """

    def __init__(
        self,
        filter_ct_5prime: bool = True,
        filter_ga_3prime: bool = True,
        end_positions: int = DEFAULT_END_POSITIONS,
        min_damage_rate: float = 0.1,
    ) -> None:
        """Initialize damage filter.

        Args:
            filter_ct_5prime: Filter C>T at read 5' ends (the alignment's left end)
            filter_ga_3prime: Filter G>A at read 3' ends (the alignment's right end)
            end_positions: Number of positions from read ends to filter
            min_damage_rate: Not used; kept for compatibility
        """
        self.filter_ct_5prime = filter_ct_5prime
        self.filter_ga_3prime = filter_ga_3prime
        self.end_positions = end_positions
        self.min_damage_rate = min_damage_rate

    def should_filter(self, base: str, read_position: int, read_length: int) -> bool:
        """Whether a read base may be deamination and should be ignored.

        The reference base is not consulted: where an ancient sample's own state is C and
        rCRS has T, a deaminated C reads T and matches rCRS, so a test against rCRS would
        keep exactly the damage that pulls the call towards rCRS. Dropping every terminal
        ``T`` (left end) and ``A`` (right end) removes damage at every site and only
        lowers the depth where the sample truly carries T or A.

        Args:
            base: The read's base as stored in the BAM (reference orientation)
            read_position: 0-based position in the stored read, soft clips included
                (they are part of the molecule's end)
            read_length: Length of the stored read

        Returns:
            True if the base may be deamination
        """
        base = base.upper()
        if self.filter_ct_5prime and base == "T" and read_position < self.end_positions:
            return True
        from_right = read_length - 1 - read_position
        return self.filter_ga_3prime and base == "A" and from_right < self.end_positions

    def filter_profile(
        self,
        profile: "AlleleProfile",
        remove_potential_damage: bool = False,
        damage_stats: Optional[DamageStats] = None,
        reference: Optional[str] = None,
    ) -> "AlleleProfile":
        """Filter a profile to remove or mark potentially damaged observations.

        For ancient DNA, this filters:
        - C→T variants (most common damage pattern)
        - G→A variants (complementary damage on opposite strand)

        When reference is provided, checks ref→alt transitions.
        Otherwise, filters all T variants (conservative approach for aDNA).

        Args:
            profile: AlleleProfile to filter
            remove_potential_damage: If True, remove damaged observations
            damage_stats: Optional damage stats for context
            reference: Optional reference sequence for precise filtering

        Returns:
            Filtered AlleleProfile (may be same object if no filtering)
        """
        if not remove_potential_damage:
            return profile

        # Every other attribute of the profile is kept (TASKS.md B14)
        filtered = profile.copy_with(
            observations={},
            covered_positions=set(),
            metadata={**profile.metadata, "damage_filtered": True},
        )

        damage_removed = 0
        total_variants = 0

        for pos, obs in profile.observations.items():
            # Check if marked as potential damage
            if hasattr(obs, "metadata") and obs.metadata:
                if obs.metadata.get("potential_damage", False):
                    damage_removed += 1
                    continue  # Skip this observation

            # Check for C→T / G→A damage pattern
            if obs.is_variant and obs.major_allele:
                total_variants += 1
                is_damage = False

                if reference and 1 <= pos <= len(reference):
                    ref_base = reference[pos - 1].upper()
                    alt_base = obs.major_allele.upper()
                    # C→T damage
                    if ref_base == "C" and alt_base == "T":
                        is_damage = True
                    # G→A damage (complement)
                    elif ref_base == "G" and alt_base == "A":
                        is_damage = True
                else:
                    # Without reference, filter all T transitions
                    # (conservative for aDNA)
                    if obs.major_allele.upper() == "T":
                        is_damage = True

                if is_damage:
                    damage_removed += 1
                    continue  # Skip damaged observation

            filtered.add_observation(obs)

        filtered.metadata["damage_removed"] = damage_removed
        filtered.metadata["original_variants"] = total_variants

        return filtered

    def filter_profile_strict(
        self,
        profile: "AlleleProfile",
        reference: str,
    ) -> "AlleleProfile":
        """Strict damage filtering: remove all C→T and G→A variants.

        This is aggressive but effective for heavily damaged aDNA.

        Args:
            profile: AlleleProfile to filter
            reference: Reference sequence (required)

        Returns:
            Filtered AlleleProfile with damage removed
        """
        return self.filter_profile(
            profile,
            remove_potential_damage=True,
            reference=reference,
        )

    def estimate_damage(
        self,
        bam_path: str,
        max_reads: int = DEFAULT_MAX_READS,
        reference: Optional[str] = None,
    ) -> DamageStats:
        """Estimate C>T and G>A rates at read ends against the reference sequence.

        Reads are sampled evenly over the mtDNA contig (every k-th read), not the first
        ``max_reads`` by coordinate. Bases are compared with ``reference`` (the bundled
        rCRS by default), so no MD tag is needed.

        Args:
            bam_path: Path to an indexed BAM/CRAM file
            max_reads: Most reads to analyse
            reference: Reference sequence the reads are aligned to (default: rCRS)

        Returns:
            DamageStats with per-position counts and the interior background

        Raises:
            FileNotFoundError: If the file does not exist
            ValueError: If there is no mtDNA contig, or no read gives a reference C or G
                to count (nothing was measured)
        """
        from evehap.adapters.bam import find_mtdna_contig

        if not Path(bam_path).is_file():
            raise FileNotFoundError(f"BAM file not found: {bam_path}")
        ref = (reference or rcrs_sequence()).upper()
        with pysam.AlignmentFile(bam_path, "rb") as bam:
            contig = find_mtdna_contig(bam)
            if contig is None:
                raise ValueError(f"No mtDNA contig in {bam_path}; contigs: {list(bam.references)}")
            counts = _DamageCounts()
            for read in _sample_reads(bam, contig, max_reads):
                counts.add_read(read, ref)
        stats = counts.stats()
        if not stats.ct_by_position[0].total and not stats.ga_by_position[0].total:
            raise ValueError(
                f"Could not estimate damage from {bam_path}: {stats.total_reads} reads "
                "analysed, none with a reference C or G at a read end"
            )
        return stats


def _sample_reads(bam: pysam.AlignmentFile, contig: str, max_reads: int) -> Iterator:
    """Primary mapped reads on ``contig``, every k-th one so at most ``max_reads`` are taken
    and they are spread over the whole contig."""
    mapped = sum(s.mapped for s in bam.get_index_statistics() if s.contig == contig)
    step = max(1, math.ceil(mapped / max(1, max_reads)))
    taken = 0
    for i, read in enumerate(bam.fetch(contig)):
        if taken >= max_reads:
            return
        if i % step or read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.is_duplicate or read.is_qcfail or read.mapping_quality < MIN_MAPPING_QUALITY:
            continue
        taken += 1
        yield read


class _DamageCounts:
    """Running counts while reads are read; ``stats()`` gives the frozen result."""

    def __init__(self) -> None:
        self.reads = 0
        # [changed, total] per position from the end, and for the interior (last entry)
        self.ct: List[List[int]] = [[0, 0] for _ in range(ESTIMATE_POSITIONS + 1)]
        self.ga: List[List[int]] = [[0, 0] for _ in range(ESTIMATE_POSITIONS + 1)]

    def add_read(self, read: pysam.AlignedSegment, reference: str) -> None:
        """Count one read's C>T (from the left end) and G>A (from the right end)."""
        seq = read.query_sequence
        if not seq:
            return
        self.reads += 1
        length = len(seq)
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos >= len(reference):
                continue
            ref, base = reference[rpos], seq[qpos].upper()
            if ref == "C" and base in "CT":
                _tally(self.ct, qpos, length - 1 - qpos, base == "T")
            elif ref == "G" and base in "GA":
                _tally(self.ga, length - 1 - qpos, qpos, base == "A")

    def stats(self) -> DamageStats:
        """The counts as DamageStats."""

        def frozen(rows: Sequence[List[int]]) -> Tuple[BaseCount, ...]:
            return tuple(BaseCount(changed, total) for changed, total in rows)

        ct, ga = frozen(self.ct), frozen(self.ga)
        return DamageStats(self.reads, ct[:-1], ga[:-1], ct[-1], ga[-1])


def _tally(rows: List[List[int]], from_end: int, from_other_end: int, changed: bool) -> None:
    """Add a base to the row for its distance from the damaged end, or to the interior."""
    if from_end < ESTIMATE_POSITIONS:
        row = rows[from_end]
    elif from_end >= INTERIOR_OFFSET and from_other_end >= INTERIOR_OFFSET:
        row = rows[-1]
    else:
        return
    row[0] += changed
    row[1] += 1
