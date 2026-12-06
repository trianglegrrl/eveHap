"""An alignment column that must hold a base and does not is an internal error, raised
whatever Python's optimisation flags (review Z 5e: these were ``assert`` statements)."""

from __future__ import annotations

import pytest

from evehap.adapters.region_alleles import _index, _pair


def test_a_gap_where_a_base_must_be_raises() -> None:
    with pytest.raises(ValueError, match="no base"):
        _index(None)
    assert _index(3) == 3


@pytest.mark.parametrize("column", [(None, 2), (1, None), (None, None)])
def test_a_column_that_is_not_a_pair_of_bases_raises(column) -> None:
    with pytest.raises(ValueError, match="not a pair of bases"):
        _pair(column)


def test_a_pair_of_bases_is_returned() -> None:
    assert _pair((1, 2)) == (1, 2)
