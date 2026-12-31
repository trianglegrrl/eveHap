"""Recurrent hotspot polys left out of classification (TASKS.md A20).

Haplogrep excludes these from every sample before classifying: length variants in the
poly-C and AC tracts, and 16519C, which arise again and again in every lineage and which
PhyloTree does not use to define haplogroups. The exact polys are excluded, not their
positions: 16519A, 16193T, 309d, 16182T and 16183G are tree polys at the same positions.
"""

import re
from collections.abc import Iterable
from functools import lru_cache

from evehap.core.indels import right_align_insertion
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleProfile
from evehap.core.roots import rcrs_sequence

# Haplogrep 3's list for PhyloTree 17 (the ``hotspots:`` entry of its tree files, bundled
# as evehap/data/phylotree/tree-rcrs.yaml and tree-rsrs.yaml, TASKS.md E5; a test checks
# that this list is theirs; Weissensteiner et al. 2016, Nucleic Acids Res 44:W58)
HAPLOGREP_HOTSPOTS: tuple[str, ...] = (
    "315.1C",
    "309.1C",
    "309.1CC",
    "523d",
    "524d",
    "524.1AC",
    "524.1ACAC",
    "3107d",
    "16182C",
    "16183C",
    "16193.1C",
    "16193.1CC",
    "16519C",
)

# QC warning on a result whose sample showed a hotspot poly (output/result.py)
HOTSPOT_WARNING = "HOTSPOT_VARIANT"

# 16519C, 523d, 315.1C, 524.1AC: position, then a base, "d", or ".1" and inserted bases
_HOTSPOT = re.compile(r"^(\d+)(?:([ACGT])|(d)|\.1([ACGT]+))$")
_SITE, _INSERTION = "site", "insertion"


@lru_cache(maxsize=256)
def _parse(poly: str) -> tuple[int, str, str]:
    """(position, kind, bases) of a hotspot poly; an insertion is at its 3'-most anchor.
    Read once: the polys are a tree's, the same for every sample (TASKS.md R15).

    Raises:
        ValueError: If ``poly`` is not a substitution, a one-position deletion or an
            insertion after its position
    """
    match = _HOTSPOT.match(poly)
    if match is None:
        raise ValueError(f"Cannot read hotspot poly {poly!r}")
    position, base, deleted, inserted = match.groups()
    if inserted:
        anchor, bases = right_align_insertion(int(position), inserted, rcrs_sequence())
        return anchor, _INSERTION, bases
    return int(position), _SITE, DELETED if deleted else base


def hotspot_positions(hotspots: Iterable[str]) -> frozenset[int]:
    """Positions of the hotspot polys that change a site (a base or a deletion), not
    insertions: where a mixed site's minor allele says nothing of a lineage (TASKS.md H3).

    Raises:
        ValueError: If a hotspot poly cannot be read
    """
    return frozenset(pos for pos, kind, _ in map(_parse, hotspots) if kind == _SITE)


def _shown(profile: AlleleProfile, hotspot: tuple[int, str, str]) -> bool:
    """Whether the profile shows the parsed hotspot poly."""
    position, kind, bases = hotspot
    if kind == _INSERTION:
        return profile.insertions.get(position) == bases
    return profile.get_allele(position) == bases


def exclude_hotspots(
    profile: AlleleProfile, hotspots: Iterable[str]
) -> tuple[AlleleProfile, tuple[str, ...]]:
    """A copy of ``profile`` without the hotspot polys it shows, and those polys.

    A substitution or deletion makes its position unobserved (neither reference nor
    derived); an insertion is dropped. The copy carries HOTSPOT_WARNING when any poly was
    excluded. The profile given is not changed.

    Raises:
        ValueError: If a hotspot poly cannot be read
    """
    parsed = [(poly, _parse(poly)) for poly in hotspots]
    shown = [(poly, hotspot) for poly, hotspot in parsed if _shown(profile, hotspot)]
    if not shown:
        return profile, ()
    sites = {pos for _, (pos, kind, _) in shown if kind == _SITE}
    anchors = {pos for _, (pos, kind, _) in shown if kind == _INSERTION}
    # A copy less the sites, in the profile's order
    observations = dict(profile.observations)
    for site in sites:
        observations.pop(site, None)
    excluded = profile.copy_with(
        observations=observations,
        covered_positions=profile.covered_positions - sites,
        unobserved_positions=profile.unobserved_positions | sites,
        insertions={a: b for a, b in profile.insertions.items() if a not in anchors},
        input_warnings=[*profile.input_warnings, HOTSPOT_WARNING],
    )
    return excluded, tuple(poly for poly, _ in shown)
