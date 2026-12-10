"""Ancient DNA damage filtering for eveHap.

Deamination in a double-stranded library shows as C>T at a read's 5' end and G>A at its
3' end. A BAM stores a reverse read reverse-complemented, so its 5' C>T appears as a G>A
at the right end of the alignment and its 3' G>A as a C>T at the left end. In reference
(BAM) orientation every read, on either strand, therefore shows C>T near the left end of
its alignment and G>A near the right end (TASKS.md A14). Everything here works in that
orientation.

A single-stranded library shows C>T at both ends of the molecule and no G>A; its reverse
reads are stored with G>A at both ends of the alignment. ``evehap.core.library`` says
which substitution to look for at which end of each read; the estimate and the filter
follow it (TASKS.md H6).

This module:
1. Estimates damage from a BAM against the rCRS sequence (no MD tag needed)
2. Decides, per read base, whether it may be a deaminated base (read-level filter)
3. Decides whether a site's minority base is a damage-type change from its majority
   (``is_damage_change``): with the filter on, the BAM adapter leaves such bases out of
   the site's counts at any distance from the read end (TASKS.md I14)

Filtering happens on reads only (TASKS.md A15). The profile-level filters that removed
every C>T and G>A variant, true ones included, are gone: a consensus call cannot tell
damage from a real transition, and deleting only the derived-looking calls moves the
sample towards rCRS.
"""

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, List, Optional, Protocol, Sequence, Tuple

import pysam

from evehap.adapters.alignments import (
    find_mtdna_contig,
    find_rcrs_contig,
    is_counted_base,
    open_alignments,
)
from evehap.adapters.bam import is_repeat_twin
from evehap.adapters.contigs import elongation, no_mtdna_contig
from evehap.core.library import DOUBLE_STRANDED, check_library, end_substitutions
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError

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
# No excess at either end. Not evidence of modern DNA: a UDG-treated ancient library
# shows none either (owner decision, TASKS.md A14)
VERDICT_NO_DAMAGE = "no damage"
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
    """Damage measured in a BAM, at the 5' and 3' ends of reads.

    For a double-stranded library the 5' end is the alignment's left end and the 3'
    end its right end, on either strand (see the module docstring). For a
    single-stranded library both ends are counted as C>T in the molecule's own
    orientation, so the ``ga_*`` fields hold C>T at the 3' end (``three_prime_label``).

    Attributes:
        total_reads: Reads analysed
        ct_by_position: C>T at the i-th base from the read's 5' end
        ga_by_position: G>A (single-stranded: C>T) at the i-th base from the 3' end
        ct_interior: C>T at interior bases (background)
        ga_interior: The 3' substitution at interior bases (background)
        library: Library type the counts were taken for (evehap.core.library)
    """

    total_reads: int = 0
    ct_by_position: Tuple[BaseCount, ...] = ()
    ga_by_position: Tuple[BaseCount, ...] = ()
    ct_interior: BaseCount = BaseCount()
    ga_interior: BaseCount = BaseCount()
    library: str = DOUBLE_STRANDED

    @property
    def three_prime_label(self) -> str:
        """The substitution counted at the 3' end: ``G->A``, or ``C->T`` single-stranded."""
        return "G->A" if self.library == DOUBLE_STRANDED else "C->T"

    @property
    def ct_5prime_rate(self) -> float:
        """C>T at the first base less the interior rate (0.0 if not measured)."""
        first = self.ct_by_position[0] if self.ct_by_position else BaseCount()
        return max(0.0, first.rate - self.ct_interior.rate)

    @property
    def ga_3prime_rate(self) -> float:
        """The 3' substitution at the last base less the interior rate (0.0 if not
        measured)."""
        last = self.ga_by_position[0] if self.ga_by_position else BaseCount()
        return max(0.0, last.rate - self.ga_interior.rate)

    @property
    def damage_rate(self) -> float:
        """Mean of the two terminal excess rates."""
        return (self.ct_5prime_rate + self.ga_3prime_rate) / 2

    @property
    def verdict(self) -> str:
        """``ancient`` if either end's excess is above ANCIENT_EXCESS with 95% confidence;
        ``no damage`` if every end with enough bases is below it; else ``inconclusive``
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
            return VERDICT_NO_DAMAGE
        return VERDICT_INCONCLUSIVE

    @property
    def is_ancient(self) -> bool:
        """True if the verdict is ``ancient``."""
        return self.verdict == VERDICT_ANCIENT


class DamageFilter:
    """Read-level filter for deaminated bases, and the damage estimate.

    For a double-stranded library (see the module docstring) a ``T`` within
    ``end_positions`` of the alignment's left end, or an ``A`` within ``end_positions``
    of its right end, may be a deaminated C or G, whatever the read's strand. For a
    single-stranded library it is a ``T`` near either end of a forward read and an ``A``
    near either end of a reverse read.
    """

    def __init__(
        self,
        filter_ct_5prime: bool = True,
        filter_ga_3prime: bool = True,
        end_positions: int = DEFAULT_END_POSITIONS,
        min_damage_rate: float = 0.1,
        library: str = DOUBLE_STRANDED,
    ) -> None:
        """Initialize damage filter.

        Args:
            filter_ct_5prime: Filter C>T at read 5' ends (the alignment's left end)
            filter_ga_3prime: Filter G>A at read 3' ends (the alignment's right end)
            end_positions: Number of positions from read ends to filter
            min_damage_rate: Not used; kept for compatibility
            library: ``double-stranded`` or ``single-stranded`` (evehap.core.library)

        Raises:
            ValueError: If the library type is unknown
        """
        self.filter_ct_5prime = filter_ct_5prime
        self.filter_ga_3prime = filter_ga_3prime
        self.end_positions = end_positions
        self.min_damage_rate = min_damage_rate
        self.library = check_library(library)

    def should_filter(
        self, base: str, read_position: int, read_length: int, is_reverse: bool = False
    ) -> bool:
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
            is_reverse: The read is on the reverse strand (single-stranded libraries
                only; a double-stranded library is filtered alike on both strands)

        Returns:
            True if the base may be deamination
        """
        base = base.upper()
        five, three = end_substitutions(self.library, is_reverse)
        for enabled, end in ((self.filter_ct_5prime, five), (self.filter_ga_3prime, three)):
            from_end = read_position if end.from_left else read_length - 1 - read_position
            if enabled and base == end.alt and from_end < self.end_positions:
                return True
        return False

    def is_damage_change(self, major: str, base: str, is_reverse: bool) -> bool:
        """Whether a read's ``base`` where the site's majority is ``major`` (both in stored
        orientation) is a damage-type change, at any distance from the read end (TASKS.md
        I14). Double-stranded: C>T or G>A in the read's orientation, which in stored
        orientation is a T over a C or an A over a G on either strand. Single-stranded: C>T
        in the read's orientation only, a T over a C on a forward read or an A over a G on
        a reverse one."""
        ends = end_substitutions(self.library, is_reverse)
        enabled = (self.filter_ct_5prime, self.filter_ga_3prime)
        return any(
            on and end.ref == major and end.alt == base
            for on, end in zip(enabled, ends, strict=True)
        )

    def estimate_damage(
        self,
        bam_path: str,
        max_reads: int = DEFAULT_MAX_READS,
        reference: Optional[str] = None,
    ) -> DamageStats:
        """Estimate the damage rates at read ends, for the filter's library type, against
        the reference sequence.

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
            InputError: If there is no mtDNA contig, or no read gives a reference C or G
                to count (nothing was measured)
        """
        counts = DamageCounts(self.library)
        count_reads(bam_path, (counts,), max_reads, reference)
        stats = counts.stats()
        require_measured(stats, bam_path)
        return stats


class ReadCounter(Protocol):
    """Something that counts reads against the reference (``count_reads``)."""

    def add_read(self, read: pysam.AlignedSegment, reference: str) -> None: ...


def count_reads(
    bam_path: str,
    counters: Sequence[ReadCounter],
    max_reads: int = DEFAULT_MAX_READS,
    reference: Optional[str] = None,
) -> None:
    """Feed each counter the reads sampled from a BAM/CRAM (``_sample_reads``), compared
    with ``reference`` (default: the bundled rCRS, after the contig's rCRS check).

    Raises:
        FileNotFoundError: If the file does not exist
        InputError: If there is no mtDNA contig, or it is not rCRS
    """
    if not Path(bam_path).is_file():
        raise FileNotFoundError(f"BAM file not found: {bam_path}")
    ref = (reference or rcrs_sequence()).upper()
    with open_alignments(bam_path) as bam:
        # Compared with the bundled rCRS, the contig must be rCRS (TASKS.md B16)
        contig = find_rcrs_contig(bam) if reference is None else find_mtdna_contig(bam)
        if contig is None:
            raise no_mtdna_contig(bam_path, list(bam.references))
        for read in _sample_reads(bam, contig, max_reads):
            for counter in counters:
                counter.add_read(read, ref)


def measured_bases(stats: DamageStats) -> int:
    """Read-end bases the estimate counted (a reference C or G where its model counts)."""
    return stats.ct_by_position[0].total + stats.ga_by_position[0].total


#: What to do when no read-end base could be counted (TASKS.md M7)
NO_READS_FIX = "check the file has mapped mtDNA reads, or give one that has"


def require_measured(stats: DamageStats, bam_path: str, others: Sequence[DamageStats] = ()) -> None:
    """Refuse an estimate whose library model counted no read-end base.

    Args:
        stats: The estimate for the library model asked for
        bam_path: The file, for the message
        others: Estimates from the same reads under the other library models, if taken;
            the message says how many bases those counted

    Raises:
        InputError: If ``stats`` measured nothing
    """
    if not measured_bases(stats):
        raise InputError(_nothing_measured(stats, bam_path, others))


def _nothing_measured(stats: DamageStats, bam_path: str, others: Sequence[DamageStats]) -> str:
    """The message of ``require_measured``: the model that measured nothing, and what any
    other model counted on the same reads."""
    head = (
        f"Could not estimate damage from {bam_path} under the {stats.library} model: "
        f"{stats.total_reads} reads analysed"
    )
    seen = [(other.library, measured_bases(other)) for other in others if measured_bases(other)]
    if seen:
        hints = "; ".join(
            f"the {library} model counted {count} read-end bases, and --library-type "
            f"{library} will report them"
            for library, count in seen
        )
        return f"{head}, none with a read-end base that model counts; {hints}"
    if others:
        # Not "no reference C or G at a read end": a G at a read's left end is one no
        # model counts
        return f"{head}; no library model counted a read-end base; {NO_READS_FIX}"
    return f"{head}, none with a reference C or G at a read end that model counts; {NO_READS_FIX}"


def _sample_reads(bam: pysam.AlignmentFile, contig: str, max_reads: int) -> Iterator:
    """Primary mapped reads on ``contig``, every k-th one so at most ``max_reads`` are taken
    and they are spread over the whole contig. On an elongated rCRS a read in its repeated
    first bases below the mapping quality is taken when the calls take it
    (``evehap.adapters.bam.is_repeat_twin``, TASKS.md H10)."""
    extra = max(elongation(bam.get_reference_length(contig)), 0)
    mapped = sum(s.mapped for s in bam.get_index_statistics() if s.contig == contig)
    step = max(1, math.ceil(mapped / max(1, max_reads)))
    taken = 0
    for i, read in enumerate(bam.fetch(contig)):
        if taken >= max_reads:
            return
        if i % step or read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.is_duplicate or read.is_qcfail:
            continue
        if read.mapping_quality < MIN_MAPPING_QUALITY and not (
            extra and is_repeat_twin(read, extra)
        ):
            continue
        taken += 1
        yield read


class DamageCounts:
    """Running counts while reads are read; ``stats()`` gives the frozen result."""

    def __init__(self, library: str = DOUBLE_STRANDED) -> None:
        self.library = library
        self.reads = 0
        # [changed, total] per position from the end, and for the interior (last entry)
        self.ct: List[List[int]] = [[0, 0] for _ in range(ESTIMATE_POSITIONS + 1)]
        self.ga: List[List[int]] = [[0, 0] for _ in range(ESTIMATE_POSITIONS + 1)]

    def add_read(self, read: pysam.AlignedSegment, reference: str) -> None:
        """Count one read's 5'-end and 3'-end substitutions (evehap.core.library), at the
        adapter's base quality (``is_counted_base``)."""
        seq = read.query_sequence
        if not seq:
            return
        self.reads += 1
        last = len(seq) - 1
        rows_and_ends = tuple(
            zip((self.ct, self.ga), end_substitutions(self.library, read.is_reverse), strict=True)
        )
        # A base aligned past the contig's end (a read across the origin, or on an
        # elongated contig's copy of rCRS's first bases) is at its position from 1
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if not is_counted_base(read, qpos):
                continue
            ref, base = reference[rpos % len(reference)], seq[qpos].upper()
            for rows, end in rows_and_ends:
                if ref == end.ref and base in (end.ref, end.alt):
                    near, far = (qpos, last - qpos) if end.from_left else (last - qpos, qpos)
                    _tally(rows, near, far, base == end.alt)

    def stats(self) -> DamageStats:
        """The counts as DamageStats."""

        def frozen(rows: Sequence[List[int]]) -> Tuple[BaseCount, ...]:
            return tuple(BaseCount(changed, total) for changed, total in rows)

        ct, ga = frozen(self.ct), frozen(self.ga)
        return DamageStats(self.reads, ct[:-1], ga[:-1], ct[-1], ga[-1], self.library)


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
