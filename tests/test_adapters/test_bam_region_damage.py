"""The damage filter inside an indel region, for both library types (review Z).

A base read for a region is masked as an aligned base is: by its base, its index in the
stored read (soft clips included), the read's strand and the library type
(``DamageFilter.should_filter``). At the filter's default (DEFAULT_END_POSITIONS, 3) this
never happens: a read counts for a region only with READ_ANCHOR (5) aligned bases beyond
it on each side, so every base it shows there is at least 5 from either end. It does
with a wider filter. Reads are simulated (``tests.truth.bam_writer``).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.bam_indels import READ_ANCHOR
from evehap.core.damage import DEFAULT_END_POSITIONS, DamageFilter
from evehap.core.library import DOUBLE_STRANDED, SINGLE_STRANDED
from tests.test_adapters.test_bam_indel_alleles import _columns, _hap, _window, _write

# 249d's region is 247-250 (rCRS GAAT, the sample GAT); reads from 242 show it at
# query indices 5-7, the T at 250 at 7, alternating strands
REGION = range(247, 251)
FIRST = 242
WIDE = 8


def _region(path: str, damage: DamageFilter | None) -> dict[int, tuple[str, int]]:
    profile = BAMAdapter().extract_profile(path, damage_filter=damage)
    return {
        p: (profile.observations[p].major_allele, profile.observations[p].depth)
        for p in REGION
        if p in profile.observations
    }


@pytest.fixture
def anchored(tmp_path: Path) -> str:
    assert REGION[0] - FIRST == READ_ANCHOR
    return _write(
        tmp_path / "d.bam", [_window(_columns(_hap(deletions=[249]), False), FIRST, 100)] * 10
    )


@pytest.mark.parametrize("library", [DOUBLE_STRANDED, SINGLE_STRANDED])
def test_the_default_filter_masks_nothing_in_a_region(anchored: str, library: str) -> None:
    assert DEFAULT_END_POSITIONS < READ_ANCHOR
    assert _region(anchored, DamageFilter(library=library)) == _region(anchored, None)
    assert _region(anchored, None) == {
        247: ("G", 10),
        248: ("A", 10),
        249: ("-", 10),
        250: ("T", 10),
    }


def test_a_wider_filter_masks_a_regions_bases_as_aligned_ones(anchored: str) -> None:
    """Double-stranded: a T within WIDE of the alignment's left end, on either strand
    (the T at 250, index 7, in every read). Single-stranded: a T near either end of a
    forward read, an A near either end of a reverse one."""
    double = _region(anchored, DamageFilter(end_positions=WIDE))
    assert double == {247: ("G", 10), 248: ("A", 10), 249: ("-", 10)}
    single = _region(anchored, DamageFilter(end_positions=WIDE, library=SINGLE_STRANDED))
    assert single == {247: ("G", 10), 248: ("A", 5), 249: ("-", 10), 250: ("T", 5)}
