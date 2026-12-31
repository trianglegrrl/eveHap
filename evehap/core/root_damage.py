"""A hint for a read sample refused as too far from the root: its differences look like
ancient-DNA damage (TASKS.md A32).

Without ``--damage-filter`` every damaged base of a low-depth ancient sample is read as
called, and a true root sample can differ from the root at more sites than
``root_difference_limit`` allows (ROOT_TOO_DISTANT in 19 of 50 root runs at a
damage rate of 0.5). The count is not changed; the row says what to try instead when
most differences are the changes damage makes, C>T and G>A against the root's base.
"""

from collections.abc import Callable

from evehap.core.indel_events import missing_positions, run_starts
from evehap.core.polys import DELETED, Insertion, state_of
from evehap.core.profile import DAMAGE_FILTERED, READS_FORMAT, AlleleProfile
from evehap.core.roots import rcrs_sequence

#: Warning code: refused as too far from the root, and most differences look like damage
DAMAGE_SUSPECTED = "DAMAGE_SUSPECTED"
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

Carries = Callable[[int, str], bool | None]
StateKey = tuple[int, str]


def damage_suspected(profile: AlleleProfile, carries: Carries, states: list[StateKey]) -> bool:
    """Whether a read sample not run with ``--damage-filter`` differs from the root's
    ``states`` mostly by damage changes (at least DAMAGE_SHARE of its differences)."""
    if profile.source_format != READS_FORMAT or profile.metadata.get(DAMAGE_FILTERED):
        return False
    changes = root_changes(profile, carries, states)
    damage = sum(change in DAMAGE_CHANGES for change in changes)
    return bool(changes) and damage >= DAMAGE_SHARE * len(changes)


def root_changes(
    profile: AlleleProfile, carries: Carries, states: list[StateKey]
) -> list[tuple[str, str]]:
    """(root base, sample base) for each difference ``backoff.differences_from`` counts:
    a root state the sample is seen not to carry, and a non-rCRS base where the root
    expects rCRS's; a deletion of several bases once (TASKS.md A34)."""
    rcrs = rcrs_sequence()
    expects: dict[int, str] = {p: k for p, k in states if not isinstance(state_of(p, k), Insertion)}
    changes = []
    for pos in missing_positions(expects, carries):
        allele = profile.get_allele(pos)
        if allele is not None:
            changes.append((expects[pos], allele))
    extra = [
        (pos, obs.major_allele)
        for pos, obs in sorted(profile.observations.items())
        if pos not in expects and obs.major_allele in _SHOWN and obs.major_allele != rcrs[pos - 1]
    ]
    starts = run_starts(pos for pos, allele in extra if allele == DELETED)
    changes.extend(
        (rcrs[pos - 1], allele) for pos, allele in extra if allele != DELETED or pos in starts
    )
    return changes
