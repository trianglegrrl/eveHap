"""Two tokens at one position of an HSD line, under the depth rule (TASKS.md B23 on A42).

Decided when B23 was put on the depth rule: a position written with two different tokens
is one variant of the sample if either token is not the rCRS's base, whatever the other
is, and whichever was written first. That is what the row lists (`get_variants`, B23,
R-286 and R-293: both states are kept), so the rules that count a sample's variants or
its differences from a node count the position once: not twice, for its two states, and
not never, because one of them is the reference's.

The line is the rCRS with D4a1g's only site, `5459T`: a complete sequence, which the
depth rule backs off to L3 (`tests/test_core/test_backoff_complete_input.py`). With `249d`
or `150T`, which the tree has on other branches, it is H2a2a1; a variant the tree does not
have leaves it L3. The count of variants does not decide that call; the two lines below
are the ones it decides. Expected values: the call of the same line with the one token
that is not the reference's, and the rCRS's bases at 150 (C) and 249 (A).

The two lines whose call the count decides:

- **The root's.** The root's motif with 33 more transitions, at positions no poly of the
  tree file names, differs from the root at 33 positions: the limit (`MAX_ROOT_DIFFERENCES`,
  TASKS.md A26), so it is the root, mt-MRCA. A 34th such position written with the rCRS's
  base and a deletion is a 34th difference: no call, ROOT_TOO_DISTANT. Counted by hand:
  the motif is the root's own states and adds none, each transition is at a position of
  its own and adds one (33), and the pair's position is none of those and adds one (34).
  Read by its first state alone, the pair's position is the rCRS's base, the count stays
  33 and the line is called the root.
- **H1c5's.** `3010A 4769G 8803G 8860G 15326G` with `249A 249d`. By the tree file the line
  is as far from H1c5a, H1c5, H1, H2 and H2a2, so the tree alone does not say which it is;
  what is expected is the call of the same line with `249d` alone.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from evehap.adapters.hsd import HSDAdapter
from evehap.cli import TREE_TYPES
from evehap.core.backoff import MAX_ROOT_DIFFERENCES, ROOT_TOO_DISTANT, differences_from
from evehap.core.roots import rcrs_sequence
from tests.empop_notation_forms import motif
from tests.hsd_lines import Ran, run_lines

BACKED_OFF_LINE = "5459T"
#: Each two-token position, and the one token of it that is not the rCRS's base
TWO_TOKENS = {"150T 150C": "150T", "249A 249d": "249d"}
#: Neither token is the rCRS's base (A); `16183C` is a hotspot, so the call stays L3
BOTH_VARIANTS = "16183C 16183d"
FIELDS = ("haplogroup", "score", "call_status", "warnings", "extra_mutations")
ROOT = "mt-MRCA"
TRANSITIONS = {"A": "G", "G": "A", "C": "T", "T": "C"}
H1C5_LINE = "3010A 4769G 8803G 8860G 15326G"
H1C5_PAIR = "249A 249d"


def _free_positions() -> list[int]:
    """34 positions no poly of the tree file names, 400 or more apart, each between two
    positions that are free too and whose bases are not its own (so a deletion there has
    one placement): read from the file's text, with no code of eveHap's tree."""
    text = Path(TREE_TYPES["rcrs"]["tree"]).read_text(encoding="utf-8")
    named = {int(digits) for digits in re.findall(r"<poly>\D*(\d+)", text)}
    rcrs = rcrs_sequence()
    found: list[int] = []
    for position in range(1000, 16000):
        near = {position - 1, position, position + 1}
        alone = rcrs[position - 2] != rcrs[position - 1] != rcrs[position]
        if alone and not near & named and (not found or position - found[-1] >= 400):
            found.append(position)
    return found[: MAX_ROOT_DIFFERENCES + 1]


def _root_line() -> str:
    """The root's motif with MAX_ROOT_DIFFERENCES transitions the tree does not have."""
    rcrs = rcrs_sequence()
    private = [f"{p}{TRANSITIONS[rcrs[p - 1]]}" for p in _free_positions()[:-1]]
    return " ".join([motif(ROOT), *private])


def _root_pair() -> str:
    """The rCRS's base and a deletion at one more position the tree does not have."""
    position = _free_positions()[-1]
    return f"{position}{rcrs_sequence()[position - 1]} {position}d"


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
    lines["root"] = _root_line()
    lines["root, pair"] = f"{_root_line()} {_root_pair()}"
    lines["root, pair reversed"] = f"{_root_line()} {_reversed(_root_pair())}"
    lines["root, deletion"] = f"{_root_line()} {_root_pair().split()[1]}"
    lines["H1c5, pair"] = f"{H1C5_LINE} {H1C5_PAIR}"
    lines["H1c5, pair reversed"] = f"{H1C5_LINE} {_reversed(H1C5_PAIR)}"
    lines["H1c5, deletion"] = f"{H1C5_LINE} 249d"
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


# --- the two lines whose call the count decides


def test_the_free_positions_are_one_more_than_the_limit() -> None:
    assert len(_free_positions()) == 34


def test_the_root_with_as_many_private_variants_as_the_limit_is_the_root(ran: Ran) -> None:
    assert ran.rows["root"]["haplogroup"] == ROOT


@pytest.mark.parametrize("key", ["root, pair", "root, pair reversed"])
def test_a_two_token_position_is_the_difference_that_puts_the_root_too_far(
    key: str, ran: Ran
) -> None:
    """The 34th difference: without it counted, the line is called the root."""
    assert ROOT_TOO_DISTANT in ran.rows[key]["warnings"]


@pytest.mark.parametrize("key", ["root, pair", "root, pair reversed"])
def test_the_root_line_with_the_pair_is_the_call_of_the_deletion_alone(key: str, ran: Ran) -> None:
    assert ran.rows[key]["haplogroup"] == ran.rows["root, deletion"]["haplogroup"]


def test_the_root_line_with_the_deletion_alone_has_no_call(ran: Ran) -> None:
    row = ran.rows["root, deletion"]
    assert (row["haplogroup"] == ROOT, ROOT_TOO_DISTANT in row["warnings"]) == (False, True)


@pytest.mark.parametrize("key", ["H1c5, pair", "H1c5, pair reversed"])
def test_the_h1c5_line_with_the_pair_is_the_call_of_the_deletion_alone(key: str, ran: Ran) -> None:
    """With the pair's position not counted as a difference from the reference, the line
    is no nearer H1c5a, where the walk starts, than the reference, and is called H1."""
    assert ran.rows[key]["haplogroup"] == ran.rows["H1c5, deletion"]["haplogroup"]


def test_the_h1c5_line_with_the_deletion_alone_is_h1c5(ran: Ran) -> None:
    assert ran.rows["H1c5, deletion"]["haplogroup"] == "H1c5"
