"""The coordinate tables that place an array export's mtDNA positions on rCRS (A12)."""

from __future__ import annotations

import pytest

from evehap.adapters.array_coordinates import COORDINATE_TABLES, YORUBA, to_rcrs


@pytest.mark.parametrize(
    ("yoruba", "rcrs"),
    # Yoruba 303-318 is CCCCCCCC T CCCCCC G, rCRS 303-316 CCCCCCC T CCCCC G: the T at
    # Yoruba 311 is rCRS 310, and each C run has one C more than rCRS's
    [(309, 309), (310, None), (311, 310), (312, None), (313, 311), (318, 316)],
)
def test_the_yoruba_310_region_keeps_the_t_at_rcrs_310(yoruba: int, rcrs: int | None) -> None:
    assert to_rcrs(COORDINATE_TABLES[YORUBA], yoruba) == rcrs


@pytest.mark.parametrize(
    ("yoruba", "rcrs"),
    [
        (309, 309),
        (311, 310),
        (312, None),
        (313, 311),
        (3106, 3104),
        (3108, 3106),
        (3109, 3108),  # Yoruba has no base for rCRS's 3107 placeholder
        (3110, 3109),
        (16183, 16182),
        (16184, None),
        (16185, 16183),
        (16186, 16184),
        (16191, 16189),
        (16300, 16298),
        (16571, 16569),
    ],
)
def test_each_yoruba_boundary(yoruba: int, rcrs: int | None) -> None:
    assert to_rcrs(COORDINATE_TABLES[YORUBA], yoruba) == rcrs
