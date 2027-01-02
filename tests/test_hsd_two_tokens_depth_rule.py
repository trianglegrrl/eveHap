"""Two tokens at one position of an HSD line, under the depth rule (TASKS.md B23 on A42).

Decided when B23 was put on the depth rule: a position written with two different tokens
is one variant of the sample if either token is not the rCRS's base, whatever the other
is, and whichever was written first. That is what the row lists (`get_variants`, B23,
R-286 and R-293: both states are kept), so the rules that count a sample's variants or
its differences from a node count the position once: not twice, for its two states, and
not never, because one of them is the reference's.

The line is the rCRS with D4a1g's only site, `5459T`: a complete sequence, which the
depth rule backs off to L3 (`tests/test_core/test_backoff_complete_input.py`). One more
variant and it is H2a2a1, the reference's haplogroup, so the count of variants decides
the call on it. Expected values: the call of the same line with the one token that is not
the reference's, and the rCRS's bases at 150 (C) and 249 (A).
"""

from __future__ import annotations

import pytest

from evehap.adapters.hsd import HSDAdapter
from evehap.core.backoff import differences_from
from evehap.core.roots import rcrs_sequence
from tests.hsd_lines import Ran, run_lines

BACKED_OFF_LINE = "5459T"
#: Each two-token position, and the one token of it that is not the rCRS's base
TWO_TOKENS = {"150T 150C": "150T", "249A 249d": "249d"}
#: Neither token is the rCRS's base (A); `16183C` is a hotspot, so the call stays L3
BOTH_VARIANTS = "16183C 16183d"
FIELDS = ("haplogroup", "score", "call_status", "warnings", "extra_mutations")


def _reversed(tokens: str) -> str:
    return " ".join(reversed(tokens.split()))


@pytest.fixture(scope="module")
def ran(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    lines = {"alone": BACKED_OFF_LINE}
    for tokens, variant in TWO_TOKENS.items():
        lines[tokens] = f"{BACKED_OFF_LINE} {tokens}"
        lines[_reversed(tokens)] = f"{BACKED_OFF_LINE} {_reversed(tokens)}"
        lines[variant] = f"{BACKED_OFF_LINE} {variant}"
    lines[BOTH_VARIANTS] = f"{BACKED_OFF_LINE} {BOTH_VARIANTS}"
    lines[_reversed(BOTH_VARIANTS)] = f"{BACKED_OFF_LINE} {_reversed(BOTH_VARIANTS)}"
    return run_lines(tmp_path_factory.mktemp("two"), lines)


def _call(row: dict) -> tuple:
    return tuple(row[name] for name in FIELDS)


@pytest.mark.parametrize("position, base", [(150, "C"), (249, "A"), (16183, "A")])
def test_the_rcrs_base_is_the_one_the_tokens_are_chosen_by(position: int, base: str) -> None:
    assert rcrs_sequence()[position - 1] == base


def test_the_line_alone_is_backed_off_by_the_depth_rule(ran: Ran) -> None:
    row = ran.rows["alone"]
    assert (row["haplogroup"], "BACKED_OFF" in row["warnings"]) == ("L3", True)


@pytest.mark.parametrize("tokens", [*TWO_TOKENS, BOTH_VARIANTS])
def test_the_call_does_not_depend_on_the_order_of_the_two_tokens(tokens: str, ran: Ran) -> None:
    assert _call(ran.rows[tokens]) == _call(ran.rows[_reversed(tokens)])


@pytest.mark.parametrize("tokens", TWO_TOKENS)
def test_a_reference_token_beside_a_variant_is_the_call_of_the_variant(
    tokens: str, ran: Ran
) -> None:
    """The position is a variant of the sample: the line is called as with the token that
    is not the reference's alone, which is not the call of the line without it."""
    called = ran.rows[TWO_TOKENS[tokens]]["haplogroup"]
    assert (ran.rows[tokens]["haplogroup"], called) == ("H2a2a1", "H2a2a1")


def test_two_variant_tokens_of_a_hotspot_leave_the_line_backed_off(ran: Ran) -> None:
    assert ran.rows[BOTH_VARIANTS]["haplogroup"] == "L3"


def _carries_nothing(position: int, state: str) -> bool:
    """No node's state is asked of the sample: the states compared with are none."""
    raise AssertionError("no state is expected")


def _differences_from_the_reference(tokens: str) -> int:
    profile = HSDAdapter()._profile("s", {"range": "1-16569", "polymorphisms": tokens.split()})
    return differences_from(profile, _carries_nothing)(set())


@pytest.mark.parametrize("tokens", [*TWO_TOKENS, BOTH_VARIANTS])
def test_a_position_with_two_tokens_is_one_difference_from_the_reference(tokens: str) -> None:
    """One position, so one difference from the states that expect the rCRS there:
    counted by hand."""
    assert _differences_from_the_reference(tokens) == 1


@pytest.mark.parametrize("tokens", [*TWO_TOKENS, BOTH_VARIANTS])
def test_the_differences_do_not_depend_on_the_order(tokens: str) -> None:
    assert _differences_from_the_reference(_reversed(tokens)) == 1
