"""How a BAM/CRAM site is called from its read counts (TASKS.md A19).

The commonest base is called when it has at least ``min_major_fraction`` of the reads, or
when a single read disagrees with all the others and the site has at least
ONE_DISCORDANT_READ_MIN_DEPTH reads. A tie is never called.

At a fraction of 1.0 every read must agree: the one-read allowance does not apply (owner
decision, TASKS.md A19). Below 1.0 it applies whatever the fraction, so between 0.9 and
1.0 a stricter fraction removes calls with two or more discordant reads but not with one
(4:1 is still called at 0.95). A site that is not called is
a mixed site: the adapter reports it and leaves it unobserved.

With the default fraction (0.9) this is: at most max(1, floor(10% of depth)) discordant
reads from 4 reads up, and none below 4 (1:1 and 2:1 are not called; one or two
agreeing reads are).
"""

from collections.abc import Sequence
from typing import Optional

# One discordant read is tolerated from this depth up, whatever the fraction. Below 10
# reads a 90% fraction cannot absorb a single sequencing error or deaminated base (4:1 is
# 80%), so one stray read discarded a well-covered site. At 3 reads one discordant read
# is a 2:1 split, as likely a mixture as an error, so it is not called. Chosen on
# simulated BAMs (2x-10x, 0.5% and 1% substitution error, with and without terminal
# damage; TASKS.md A19), not derived from real data.
ONE_DISCORDANT_READ_MIN_DEPTH = 4
# The fraction at which every read must agree and the allowance is off
UNANIMOUS = 1.0


def major_base(counts: Sequence[int], min_major_fraction: float) -> Optional[int]:
    """Index into ``counts`` of the base to call, or None for a mixed site.

    Args:
        counts: Read counts per base (A, C, G, T), at least one read
        min_major_fraction: Share of the reads the commonest base needs, in (0.5, 1];
            at 1.0 every read must agree

    Returns:
        Index of the called base, or None (tie, or too many discordant reads)
    """
    total = sum(counts)
    ranked = sorted(range(len(counts)), key=lambda i: counts[i], reverse=True)
    first = counts[ranked[0]]
    if total == 0 or (len(ranked) > 1 and counts[ranked[1]] == first):
        return None
    if first / total >= min_major_fraction:
        return ranked[0]
    if min_major_fraction >= UNANIMOUS:
        return None
    if total - first == 1 and total >= ONE_DISCORDANT_READ_MIN_DEPTH:
        return ranked[0]
    return None
