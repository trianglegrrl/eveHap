"""A lower-case base in an HSD line, by the owner's split rule (TASKS.md B23, R-284;
``docs/design/hsd-notation.md``, "The readings"): the rCRS base, a transition from it or an
inserted base in lower case is unclear and not scored; a transversion is the firm base.

The expected values are the tree's (``motif``: H+152 is H with 152C, H1 is H with 3010A,
H40a is H40 with 5752.1A) and the rCRS's bases: T at 152, G at 3010, C at 299, A at 249.
"""

from __future__ import annotations

from typing import Any

import pytest

from tests.empop_notation_forms import COVERED, GENOME, LOWER_CASE, MIXED, SKIPPED, motif
from tests.hsd_lines import run_lines

#: key: (node, tokens)
LINES = {
    "the rCRS base before the position": ("H", "c299"),
    "another base before the position": ("H", "a152c"),
    "two inserted bases, one lower": ("H40", "5752.1Aa"),
    "an inserted n": ("H40", "5752.1n"),
    "past the genome": ("H", "16570a"),
    "firm, then lower": ("H", "152C 152c"),
    "lower, then firm": ("H", "152c 152C"),
    "two lower": ("H", "152c 152a"),
    "two lower, reversed": ("H", "152a 152c"),
    "a code, then lower": ("H", "3010R 3010a"),
    "lower, then a code": ("H", "3010a 3010R"),
    "two codes": ("H", "247R 247Y"),
    "two codes, reversed": ("H", "247Y 247R"),
    "a code and N": ("H", "247R 247N"),
    "N and a code": ("H", "247N 247R"),
    "a deleted range over a lower-case base": ("H", "150-153d 152c"),
    "N beside a firm base": ("H", "152C 152N"),
}


@pytest.fixture(scope="module")
def rows(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    lines = {key: f"{motif(node)} {tokens}" for key, (node, tokens) in LINES.items()}
    return run_lines(tmp_path_factory.mktemp("lower"), lines).rows


def _covered(unknown: int) -> float:
    return round((COVERED - unknown) / GENOME, 5)


def _sites(row: dict[str, Any]) -> list[tuple[int, str]]:
    return [(site["position"], "".join(site["alleles"])) for site in row["mixed_site_list"]]


def test_the_rcrs_base_in_lower_case_before_the_position_is_unclear(rows: dict) -> None:
    assert rows["the rCRS base before the position"]["coverage_fraction"] == _covered(1)


def test_the_rcrs_base_in_lower_case_before_the_position_warns(rows: dict) -> None:
    assert rows["the rCRS base before the position"]["warnings"] == [LOWER_CASE]


def test_a_lower_case_token_whose_first_base_is_not_the_rcrs_s_is_refused(rows: dict) -> None:
    """The check of the base before the position comes first: `a152c` claims A at 152."""
    assert rows["another base before the position"]["warnings"] == [SKIPPED]


def test_one_lower_case_base_of_two_inserted_leaves_the_insertion_unknown(rows: dict) -> None:
    """H40a is H40 with 5752.1A: the firm A of `5752.1Aa` alone would be that."""
    assert rows["two inserted bases, one lower"]["haplogroup"] == "H40"


def test_one_lower_case_base_of_two_inserted_warns(rows: dict) -> None:
    assert rows["two inserted bases, one lower"]["warnings"] == [LOWER_CASE]


def test_one_lower_case_base_of_two_inserted_keeps_the_anchor_observed(rows: dict) -> None:
    assert rows["two inserted bases, one lower"]["coverage_fraction"] == _covered(0)


def test_an_inserted_n_in_lower_case_is_read_as_any_inserted_n(rows: dict) -> None:
    """`n` is no base in either case: the token is read, as `5752.1N` is, and says nothing
    of which base was inserted, so nothing is skipped and nothing is warned of."""
    assert rows["an inserted n"]["warnings"] == []


def test_an_inserted_n_in_lower_case_keeps_its_anchor_observed(rows: dict) -> None:
    assert rows["an inserted n"]["coverage_fraction"] == _covered(0)


def test_an_inserted_n_in_lower_case_is_not_the_insertion_of_h40a(rows: dict) -> None:
    assert rows["an inserted n"]["haplogroup"] == "H40"


def test_a_lower_case_base_past_the_genome_is_skipped_as_any_base_there(rows: dict) -> None:
    assert rows["past the genome"]["warnings"] == [SKIPPED]


PAIRS_AT_152 = ("firm, then lower", "lower, then firm", "two lower", "two lower, reversed")


@pytest.mark.parametrize("key", PAIRS_AT_152)
def test_a_firm_token_beside_an_unclear_one_is_not_scored(key: str, rows: dict) -> None:
    """H+152 is H with 152C: a reader that keeps the firm token calls it."""
    assert rows[key]["haplogroup"] == "H"


@pytest.mark.parametrize("key", PAIRS_AT_152)
def test_a_firm_token_beside_an_unclear_one_leaves_the_position_unobserved(
    key: str, rows: dict
) -> None:
    assert rows[key]["coverage_fraction"] == _covered(1)


@pytest.mark.parametrize("key", PAIRS_AT_152)
def test_a_firm_token_beside_an_unclear_one_is_listed_nowhere(key: str, rows: dict) -> None:
    listed = rows[key]["found_mutations"] + rows[key]["extra_mutations"]
    assert [token for token in listed if token.startswith("152")] == []


@pytest.mark.parametrize("key", PAIRS_AT_152)
def test_a_firm_token_beside_an_unclear_one_is_not_two_tokens(key: str, rows: dict) -> None:
    """Nothing is kept, so HSD_TWO_BASES would say what was not done."""
    assert rows[key]["warnings"] == [LOWER_CASE]


@pytest.mark.parametrize("key", ["a code, then lower", "lower, then a code"])
def test_a_code_beside_a_lower_case_base_reports_the_code_s_bases(key: str, rows: dict) -> None:
    assert _sites(rows[key]) == [(3010, "AG")]


@pytest.mark.parametrize("key", ["a code, then lower", "lower, then a code"])
def test_a_code_beside_a_lower_case_base_carries_both_codes(key: str, rows: dict) -> None:
    assert sorted(rows[key]["warnings"]) == sorted([MIXED, LOWER_CASE])


@pytest.mark.parametrize("key", ["two codes", "two codes, reversed"])
def test_two_codes_at_one_position_join_their_bases(key: str, rows: dict) -> None:
    """R is A and G, Y is C and T; the last code won, so the report followed the order."""
    assert _sites(rows[key]) == [(247, "ACGT")]


@pytest.mark.parametrize("key", ["a code and N", "N and a code"])
def test_a_code_beside_an_n_keeps_the_code_s_bases(key: str, rows: dict) -> None:
    assert _sites(rows[key]) == [(247, "AG")]


def test_a_deleted_range_over_a_lower_case_base_leaves_it_unclear(rows: dict) -> None:
    listed = rows["a deleted range over a lower-case base"]["extra_mutations"]
    assert sorted(t for t in listed if t[:3] in ("150", "151", "152", "153")) == [
        "150d",
        "151d",
        "153d",
    ]


def test_an_n_beside_a_firm_base_leaves_the_base(rows: dict) -> None:
    """Unchanged: N says nothing, so the call stands (`_beside_calls`)."""
    assert rows["N beside a firm base"]["haplogroup"] == "H+152"
