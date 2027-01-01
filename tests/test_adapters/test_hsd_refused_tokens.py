"""HSD tokens that can be parsed and still say nothing usable are refused aloud, and the
note says why (TASKS.md B23; ``docs/design/hsd-notation.md``, "The readings").

A base written before the position must be the rCRS base (EMPOP's Mitotype rule); an
insertion is numbered from 1 without a gap (``309.2C`` is not possible without ``309.1C``);
and one sequence has one base at an inserted place. The rCRS bases are from NC_012920:
G at 3010, T at 152.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from evehap.adapters.hsd import SKIPPED_WARNING, HSDAdapter

NOT_RCRS = "the base before the position is not the rCRS's"
NOT_NUMBERED = "the insertion is not numbered from 1"
TWO_INSERTIONS = "two insertions at one place"


def _sample(tmp_path: Path, polys: str):
    path = tmp_path / "sample.hsd"
    path.write_text(f"s1\t1-16569\tH\t263G\t{polys}\n", encoding="utf-8")
    return next(HSDAdapter().extract_profiles(str(path)))


@pytest.mark.parametrize(
    ("polys", "token", "reason"),
    [
        ("A3010G", "A3010G", NOT_RCRS),
        ("A3010A", "A3010A", NOT_RCRS),
        ("5752.2A", "5752.2A", NOT_NUMBERED),
        ("5752.1A 5752.3A", "5752.3A", NOT_NUMBERED),
        ("5752.1A 5752.1C", "5752.1C", TWO_INSERTIONS),
        ("5752.1C 5752.1A", "5752.1A", TWO_INSERTIONS),
        ("5752.1AA 5752.2A", "5752.2A", TWO_INSERTIONS),
    ],
)
def test_the_note_says_why_a_token_is_refused(
    tmp_path: Path, polys: str, token: str, reason: str
) -> None:
    assert f"'{token}' ({reason})" in _sample(tmp_path, polys).notes[0]


def test_a_token_that_cannot_be_read_has_no_reason(tmp_path: Path) -> None:
    assert "'73XY';" in _sample(tmp_path, "73XY").notes[0]


@pytest.mark.parametrize("polys", ["5752.1A 5752.1C", "5752.1C 5752.1A", "5752.2A"])
def test_a_refused_insertion_is_not_stored(tmp_path: Path, polys: str) -> None:
    assert _sample(tmp_path, polys).profile.insertions == {}


@pytest.mark.parametrize("polys", ["5752.1A 5752.1C", "5752.1C 5752.1A", "5752.2A"])
def test_the_anchor_of_a_refused_insertion_is_not_observed(tmp_path: Path, polys: str) -> None:
    assert 5752 in _sample(tmp_path, polys).profile.unobserved_positions


def test_every_insertion_token_of_a_refused_anchor_is_skipped(tmp_path: Path) -> None:
    sample = _sample(tmp_path, "5752.1A 5752.1C")
    assert sample.profile.metadata["hsd_skipped_polys"] == ("5752.1A", "5752.1C")


def test_a_wrong_base_before_the_position_is_not_a_variant(tmp_path: Path) -> None:
    assert 3010 not in _sample(tmp_path, "A3010G").profile.observations


def test_the_rcrs_base_before_the_position_is_read(tmp_path: Path) -> None:
    assert _sample(tmp_path, "G3010A").profile.get_allele(3010) == "A"


def test_the_rcrs_base_before_the_position_is_not_skipped(tmp_path: Path) -> None:
    assert SKIPPED_WARNING not in _sample(tmp_path, "G3010A").profile.input_warnings


@pytest.mark.parametrize("polys", ["5752.1A 5752.1A", "5752.1A 5752.2C", "5752.1AC"])
def test_an_insertion_written_once_or_alike_twice_is_read(tmp_path: Path, polys: str) -> None:
    assert SKIPPED_WARNING not in _sample(tmp_path, polys).profile.input_warnings


def test_the_same_insertion_token_twice_is_one_insertion(tmp_path: Path) -> None:
    assert _sample(tmp_path, "5752.1A 5752.1A").profile.insertions == {5752: "A"}


def test_an_unknown_base_beside_a_base_at_one_index_is_not_a_clash(tmp_path: Path) -> None:
    # an N at an index is kept over a base there, in either order (TASKS.md B18)
    assert SKIPPED_WARNING not in _sample(tmp_path, "5752.1A 5752.1N").profile.input_warnings
