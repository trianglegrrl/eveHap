"""A deletion range with a space in it (``8281- 8289d`` for ``8281-8289d``) is refused
aloud, and what only looks like one is read as before (TASKS.md B23, B21).

Since ``8281-`` is read as a deletion of 8281 (B21), the two halves of a split range are
two tokens that can each be read: 8281 and 8289 deleted and the seven between as the
reference, which is no sequence anyone meant. The rule is narrow: a dash with no base
before it, directly followed by a deletion written with d or del, whose positions are
more than 1 and fewer than 9 apart. 9 is the tree's longest deleted run (8281-8289), so a
pair 9 or more apart is two deletions (C1's ``249d 290d``), and a pair 1 apart means the
same either way (``523- 524d``).

The expected values are the tree's: B4 and T2b15 have the nine-base deletion in their
motif, and T2b15 has 15452A of its own beside it; C1 has 249d, 290d and 291d.
"""

from __future__ import annotations

import pytest

from evehap.adapters.hsd import _parsed
from evehap.adapters.hsd_line import refusals
from tests.empop_notation_forms import COVERED, GENOME, HOTSPOT, MIXED, SKIPPED, motif
from tests.hsd_lines import Ran, run_lines

NINE = " ".join(f"{position}d" for position in range(8281, 8290))
REASON = "a dash before a later deletion may be a range with a space in it"
SPLIT = {
    "B4, d": ("B4", "8281- 8289d"),
    "T2b15, d": ("T2b15", "8281- 8289d"),
    "B4, del": ("B4", "8281- 8289del"),
    "T2b15, del": ("T2b15", "8281- 8289del"),
    "T2b15, D": ("T2b15", "8281- 8289D"),
}
DASHES = " ".join(f"{position}-" for position in range(8281, 8290))
AS_BEFORE = {
    "nine dashes": ("B4", NINE, DASHES),
    "nine, the last with d": ("B4", NINE, DASHES[:-1] + "d"),
    "two deletions 41 apart": ("C1", "249d 290d 291d", "249- 290d 291d"),
}


@pytest.fixture(scope="module")
def ran(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    lines = {key: f"{motif(node, NINE)} {tokens}" for key, (node, tokens) in SPLIT.items()}
    lines |= {
        key: f"{motif(node, less)} {tokens}" for key, (node, less, tokens) in AS_BEFORE.items()
    }
    lines["neighbours"] = f"{motif('H')} 523- 524d"
    return run_lines(tmp_path_factory.mktemp("split"), lines)


@pytest.mark.parametrize("key", SPLIT)
def test_a_split_range_is_refused_aloud(key: str, ran: Ran) -> None:
    """A capital D carries its own code too, as anywhere."""
    codes = ["HSD_CAPITAL_D", SKIPPED] if key.endswith("D") else [SKIPPED]
    assert ran.rows[key]["warnings"] == codes


@pytest.mark.parametrize("key", SPLIT)
def test_a_split_range_leaves_its_whole_span_unobserved(key: str, ran: Ran) -> None:
    assert ran.rows[key]["coverage_fraction"] == round((COVERED - 9) / GENOME, 5)


@pytest.mark.parametrize("key", SPLIT)
def test_the_note_names_both_halves_and_says_why(key: str, ran: Ran) -> None:
    first, second = SPLIT[key][1].split()
    assert f"{first!r} ({REASON}), {second!r} ({REASON})" in ran.stderr


@pytest.mark.parametrize("key", SPLIT)
def test_no_half_of_a_split_range_is_listed(key: str, ran: Ran) -> None:
    row = ran.rows[key]
    listed = row["found_mutations"] + row["extra_mutations"] + row["missing_mutations"]
    assert [poly for poly in listed if poly.startswith("828")] == []


@pytest.mark.parametrize("key", [key for key in SPLIT if key.startswith("T2b15")])
def test_a_node_with_a_variant_of_its_own_beside_the_deletion_keeps_its_call(
    key: str, ran: Ran
) -> None:
    """Read as two deletions with the reference between, the line was called T2b."""
    assert ran.rows[key]["haplogroup"] == "T2b15"


@pytest.mark.parametrize("key", AS_BEFORE)
def test_deletions_that_are_no_split_range_leave_every_position_observed(
    key: str, ran: Ran
) -> None:
    """The call would not show a refusal: these nodes keep it with the deletions unread."""
    assert ran.rows[key]["coverage_fraction"] == round(COVERED / GENOME, 5)


@pytest.mark.parametrize("key", AS_BEFORE)
def test_deletions_that_are_no_split_range_skip_nothing(key: str, ran: Ran) -> None:
    assert ran.rows[key]["warnings"] == []


def test_a_dash_and_its_neighbour_are_read_as_the_two_deletions(ran: Ran) -> None:
    """`523- 524d` means 523d 524d either way: the AC repeat's hotspot, left out."""
    assert ran.rows["neighbours"]["warnings"] == [HOTSPOT]


def test_as_empop_the_d_is_a_mixture_and_nothing_is_refused(
    tmp_path_factory: pytest.TempPathFactory,
) -> None:
    """Under --notation empop `8289d` is a mixed site, taken out before this rule."""
    lines = {"split": f"{motif('B4', NINE)} 8281- 8289d"}
    ran = run_lines(tmp_path_factory.mktemp("empop"), lines, "--notation", "empop")
    assert ran.rows["split"]["warnings"] == [MIXED]


def _refused(tokens: str) -> list[str]:
    reasons, _ = refusals([_parsed(token) for token in tokens.split()], {})
    return sorted(reasons)


@pytest.mark.parametrize(
    "tokens",
    ["8281- 8283d", "8281- 8289d", "8281- 8289del", "8281- 8289DEL", "8281- 8289D"],
)
def test_a_dash_then_a_deletion_two_to_eight_on_is_refused(tokens: str) -> None:
    assert _refused(tokens) == sorted(tokens.split())


@pytest.mark.parametrize(
    "tokens",
    [
        "8281- 8282d",  # neighbours
        "8281- 8290d",  # 9 apart: longer than any run of the tree
        "249- 290d",
        "8289- 8281d",  # backwards
        "8281- 73G 8289d",  # not directly followed
        "8281- 8289-",  # two dashes: each a deletion in ISFG's spelling
        "C8281- 8289d",  # the deleted base written: one deletion, spelled out
        "8281d 8289d",
    ],
)
def test_what_is_no_split_range_is_not_refused(tokens: str) -> None:
    assert _refused(tokens) == []


def test_only_the_dash_and_the_deletion_after_it_are_refused() -> None:
    assert _refused("73G 8281- 8285d 8289d") == ["8281-", "8285d"]


def test_the_span_of_a_split_range_is_not_observed() -> None:
    _, positions = refusals([_parsed(token) for token in "8281- 8289d".split()], {})
    assert positions == set(range(8281, 8290))


def test_a_split_range_past_the_genome_names_no_position_past_it() -> None:
    _, positions = refusals([_parsed(token) for token in "16567- 16572d".split()], {})
    assert positions == {16567, 16568, 16569}
