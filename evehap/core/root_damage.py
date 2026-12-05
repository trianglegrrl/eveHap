"""A hint for a read sample refused as too far from the root: its differences look like
ancient-DNA damage (TASKS.md A32).

Without ``--damage-filter`` every damaged base of a low-depth ancient sample is read as
called, and a true root sample can differ from the root at more sites than
``root_difference_limit`` allows (review: ROOT_TOO_DISTANT in 19 of 50 root runs at a
damage rate of 0.5). The count is not changed; the row says what to try instead when
most differences are the changes damage makes, C>T and G>A against the root's base.
"""

from typing import Callable, Dict, List, Optional, Tuple

from evehap.core.polys import split_insertion_key
from evehap.core.profile import DAMAGE_FILTERED, AlleleProfile
from evehap.core.roots import rcrs_sequence

#: Warning code: refused as too far from the root, and most differences look like damage
DAMAGE_SUSPECTED = "DAMAGE_SUSPECTED"
#: source_format of profiles read from BAM or CRAM reads (BAMAdapter.format_name)
READS_FORMAT = "BAM"
#: The changes deamination makes on either strand: C>T, and G>A on the other strand
DAMAGE_CHANGES = frozenset({("C", "T"), ("G", "A")})
#: Share of a sample's differences from the root that must be damage changes. Simulated
#: reads (N(60, 20) bp, depth 0.3-5, double-stranded damage at 0.1-0.5 halving inward,
#: 10 seeds a cell, default options, either tree): every damaged true root refused (33)
#: has a share of 1.00; the RSRS with 40, 50 or 80 random transitions, undamaged, refused
#: 98 times, at most 0.68; the same damaged at 0.3, 56 times, at most 0.84 (for those the
#: filter is right too). 0.8 leaves room for sequencing errors and private changes of a
#: real root sample and is 0.12 above any undamaged distant sample
DAMAGE_SHARE = 0.8

_SHOWN = frozenset("ACGT-")

Carries = Callable[[int, str], Optional[bool]]
State = Tuple[int, str]


def damage_suspected(profile: AlleleProfile, carries: Carries, states: List[State]) -> bool:
    """Whether a read sample not run with ``--damage-filter`` differs from the root's
    ``states`` mostly by damage changes (at least DAMAGE_SHARE of its differences)."""
    if profile.source_format != READS_FORMAT or profile.metadata.get(DAMAGE_FILTERED):
        return False
    changes = root_changes(profile, carries, states)
    damage = sum(change in DAMAGE_CHANGES for change in changes)
    return bool(changes) and damage >= DAMAGE_SHARE * len(changes)


def root_changes(
    profile: AlleleProfile, carries: Carries, states: List[State]
) -> List[Tuple[str, str]]:
    """(root base, sample base) for each difference ``backoff.differences_from`` counts:
    a root state the sample is seen not to carry, and a non-rCRS base where the root
    expects rCRS's."""
    rcrs = rcrs_sequence()
    expects: Dict[int, str] = {p: k for p, k in states if split_insertion_key(k) is None}
    changes = []
    for pos, key in sorted(expects.items()):
        allele = profile.get_allele(pos)
        if allele is not None and carries(pos, key) is False:
            changes.append((key, allele))
    for pos, obs in sorted(profile.observations.items()):
        allele = obs.major_allele
        if pos not in expects and allele in _SHOWN and allele != rcrs[pos - 1]:
            changes.append((rcrs[pos - 1], allele))
    return changes
