"""Which library type a BAM's damage fits: double-stranded or single-stranded (TASKS.md H6).

Both library types put C>T at the 5' end of a molecule. They differ at the 3' end:
G>A in a double-stranded library, C>T in a single-stranded one. In stored (reference)
orientation that leaves two substitutions only a double-stranded library makes and two
only a single-stranded one makes:

- double-stranded only: G>A at a forward read's right end, C>T at a reverse read's left
  end (the 3' G>A, stored reverse-complemented on reverse reads);
- single-stranded only: C>T at a forward read's right end, G>A at a reverse read's left
  end.

The shared substitutions (C>T at a forward read's left end, G>A at a reverse read's
right end) say nothing about the library. Each model's own estimate cannot decide it
either: the single-stranded model reads double-stranded data as 30% damage at the 5'
end and none at the 3' end, which is still "ancient", and the old hint then suggested
``--library-type single-stranded`` on double-stranded data.

Each library-specific substitution tests the other model, which predicts none of it.
The fit names a library when its own signal is present (the lower 95% bound of its
excess, first base less interior, above FIT_FLOOR, from at least MIN_FIT_BASES terminal
bases) and the other library's is absent (its lower bound at or below FIT_FLOOR, also from at
least MIN_FIT_BASES bases: two bases cannot show a signal is absent).
Otherwise it says "cannot tell": no damage (also UDG-treated), too few reads, or both
signals (a mixture). The result is advice: nothing here changes ``--library-type``.
"""

from dataclasses import dataclass
from typing import Dict, List, Tuple

import pysam

from evehap.adapters.alignments import is_counted_base
from evehap.core.damage import (
    ANCIENT_EXCESS,
    DEFAULT_MAX_READS,
    INTERIOR_OFFSET,
    BaseCount,
    DamageCounts,
    DamageStats,
    count_reads,
    require_measured,
)
from evehap.core.library import (
    DOUBLE_STRANDED,
    LIBRARY_TYPES,
    SINGLE_STRANDED,
    EndSubstitution,
    check_library,
)

CANNOT_TELL = "cannot tell"

# Excess a library-specific signal must exceed, with 95% confidence, to count as
# present: the damage verdict's threshold (ANCIENT_EXCESS)
FIT_FLOOR = ANCIENT_EXCESS
# Terminal bases the present signal needs before the fit names a library. Measured on
# 2,100 simulated BAMs (ds and ss, 30/15/8/4/2% and half that damage or none, 0.05x to
# 3x of 50-bp reads, 0% and 1% sequencing error, 30 seeds; TASKS.md H6): every wrong
# call below 10 bases was one sequencing error among 4-6 terminal bases (Wilson lower
# bound of 1/4 is 4.6%). From 10 bases two spurious changes are needed (1/10: 1.8%,
# 2/10: 5.7%); no wrong call and no library named on undamaged data at 10 or more. The
# other library's signal counts as absent only on as many bases (owner decision, H6): on
# the same grid that takes 38 of 1,106 right calls to "cannot tell", none wrong either way.
MIN_FIT_BASES = 10

# Per strand (is_reverse), the substitution only each library type makes
_LIBRARY_ONLY: Dict[str, Dict[bool, EndSubstitution]] = {
    DOUBLE_STRANDED: {
        False: EndSubstitution(False, "G", "A"),
        True: EndSubstitution(True, "C", "T"),
    },
    SINGLE_STRANDED: {
        False: EndSubstitution(False, "C", "T"),
        True: EndSubstitution(True, "G", "A"),
    },
}


@dataclass(frozen=True)
class Signal:
    """One library-specific substitution: at the read end and in the interior."""

    terminal: BaseCount = BaseCount()
    interior: BaseCount = BaseCount()

    @property
    def excess(self) -> float:
        """Terminal rate less interior rate."""
        return self.terminal.rate - self.interior.rate

    def excess_interval(self) -> Tuple[float, float]:
        """95% interval of the terminal rate, less the interior rate."""
        low, high = self.terminal.interval()
        return low - self.interior.rate, high - self.interior.rate

    @property
    def is_present(self) -> bool:
        """Above FIT_FLOOR with 95% confidence, from at least MIN_FIT_BASES bases."""
        return self.terminal.total >= MIN_FIT_BASES and self.excess_interval()[0] > FIT_FLOOR

    @property
    def is_absent(self) -> bool:
        """At or below FIT_FLOOR with 95% confidence, from at least MIN_FIT_BASES bases."""
        return self.terminal.total >= MIN_FIT_BASES and self.excess_interval()[0] <= FIT_FLOOR


@dataclass(frozen=True)
class LibraryFit:
    """The double-stranded-only and single-stranded-only signals, and which fits."""

    signals: Tuple[Tuple[str, Signal], ...]

    def signal(self, library: str) -> Signal:
        return dict(self.signals)[library]

    @property
    def verdict(self) -> str:
        """``double-stranded``, ``single-stranded`` or ``cannot tell`` (module docstring)."""
        present = [lib for lib, signal in self.signals if signal.is_present]
        absent = [lib for lib, signal in self.signals if signal.is_absent]
        if len(present) == 1 and len(absent) == len(self.signals) - 1:
            return present[0]
        return CANNOT_TELL


class _FitCounts:
    """Running counts of the library-specific substitutions."""

    def __init__(self) -> None:
        # Per library: [changed, total] at the first base, then in the interior
        self.rows: Dict[str, List[List[int]]] = {
            library: [[0, 0], [0, 0]] for library in LIBRARY_TYPES
        }

    def add_read(self, read: pysam.AlignedSegment, reference: str) -> None:
        seq = read.query_sequence
        if not seq:
            return
        last = len(seq) - 1
        ends = [(self.rows[lib], only[read.is_reverse]) for lib, only in _LIBRARY_ONLY.items()]
        # Bases aligned past the contig's end (a read across the origin) are skipped:
        # the estimates are shares over every read's ends, which these few bases barely move
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos >= len(reference) or not is_counted_base(read, qpos):
                continue
            ref, base = reference[rpos], seq[qpos].upper()
            for rows, end in ends:
                if ref != end.ref or base not in (end.ref, end.alt):
                    continue
                near = qpos if end.from_left else last - qpos
                if near == 0:
                    row = rows[0]
                elif near >= INTERIOR_OFFSET and last - near >= INTERIOR_OFFSET:
                    row = rows[1]
                else:
                    continue
                row[0] += base == end.alt
                row[1] += 1

    def fit(self) -> LibraryFit:
        return LibraryFit(
            tuple(
                (lib, Signal(BaseCount(*rows[0]), BaseCount(*rows[1])))
                for lib, rows in self.rows.items()
            )
        )


def measure_libraries(
    bam_path: str, *, library: str = DOUBLE_STRANDED, max_reads: int = DEFAULT_MAX_READS
) -> Tuple[Dict[str, DamageStats], LibraryFit]:
    """Damage under both library models and which one fits, from one pass over the reads.

    Args:
        bam_path: BAM or CRAM file
        library: The model the estimate is reported for; it must have measured something
        max_reads: Most reads to sample

    Raises:
        FileNotFoundError: If the file does not exist
        InputError: If there is no rCRS mtDNA contig, or ``library``'s model measured
            nothing
    """
    counts = {library: DamageCounts(library) for library in LIBRARY_TYPES}
    fit = _FitCounts()
    count_reads(bam_path, (*counts.values(), fit), max_reads)
    stats = {library: c.stats() for library, c in counts.items()}
    others = tuple(measured for name, measured in stats.items() if name != library)
    require_measured(stats[check_library(library)], bam_path, others)
    return stats, fit.fit()


def fit_library(bam_path: str, *, max_reads: int = DEFAULT_MAX_READS) -> LibraryFit:
    """Which library type the damage fits, without the estimate: one pass over the same
    sampled reads as ``measure_libraries``. Used by ``classify --damage-filter`` to warn
    when the fit disagrees with ``--library-type``; the filter's own read loop cannot give
    it, since it drops the terminal bases the fit counts.

    Raises:
        FileNotFoundError: If the file does not exist
        OSError: If pysam cannot open or read it (unreadable, truncated)
        InputError: If it holds no alignments, has no rCRS mtDNA contig, or cannot be
            decoded
    """
    fit = _FitCounts()
    count_reads(bam_path, (fit,), max_reads)
    return fit.fit()
