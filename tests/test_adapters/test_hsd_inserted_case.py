"""A lower-case inserted base follows the lower-case rule in every spelling of an
insertion, whatever the case of ``ins`` (TASKS.md B23, R-284; B21).

The expected values are the tree's: H40a is H40 with 5752.1A, so an inserted base that is
unclear leaves H40's motif H40, and a firm A makes it H40a.
"""

from __future__ import annotations

import itertools
import time

import pytest

from evehap.adapters.hsd import parse_polymorphism
from evehap.adapters.hsd_notation import by_convention
from tests.empop_notation_forms import LOWER_CASE, motif
from tests.hsd_lines import Ran, run_lines

#: key: the token written on H40's motif
LINES = {
    "Ins": "5752Insa",
    "iNs": "5752iNsa",
    "Ins, one of two lower": "5752InsAa",
    "Ins, upper": "5752InsA",
}
LOWER = [key for key in LINES if key != "Ins, upper"]
#: ``ins`` in each of its eight cases
INS = ["".join(cased) for cased in itertools.product(*((c, c.upper()) for c in "ins"))]
SPELLINGS = ["5752.1", "-5752.1", "5752+"] + [f"5752{ins}" for ins in INS]
BASES = ["a", "c", "g", "t", "Aa", "aA", "ac", "AcG"]
#: Every spelling of an insertion with a lower-case base among its bases
LOWER_TOKENS = [spelling + bases for spelling in SPELLINGS for bases in BASES]


@pytest.fixture(scope="module")
def runs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Ran]:
    lines = {key: f"{motif('H40')} {token}" for key, token in LINES.items()}
    return {
        "default": run_lines(tmp_path_factory.mktemp("default"), lines),
        "empop": run_lines(tmp_path_factory.mktemp("empop"), lines, "--notation", "empop"),
        "phylotree": run_lines(
            tmp_path_factory.mktemp("phylotree"), lines, "--notation", "phylotree"
        ),
    }


@pytest.mark.parametrize("key", LOWER)
def test_a_lower_case_base_after_ins_in_any_case_is_not_scored(key: str, runs: dict) -> None:
    assert runs["default"].rows[key]["haplogroup"] == "H40"


@pytest.mark.parametrize("key", LOWER)
def test_a_lower_case_base_after_ins_in_any_case_warns(key: str, runs: dict) -> None:
    assert runs["default"].rows[key]["warnings"] == [LOWER_CASE]


@pytest.mark.parametrize("key", LOWER)
def test_a_lower_case_base_after_ins_in_any_case_is_not_scored_as_empop(
    key: str, runs: dict
) -> None:
    assert runs["empop"].rows[key]["haplogroup"] == "H40"


@pytest.mark.parametrize("key", LOWER)
def test_a_lower_case_base_after_ins_in_any_case_is_firm_as_phylotree(key: str, runs: dict) -> None:
    assert runs["phylotree"].rows[key]["haplogroup"] == "H40a"


@pytest.mark.parametrize("mode", ["default", "empop", "phylotree"])
def test_an_upper_case_base_after_ins_in_mixed_case_is_firm(mode: str, runs: dict) -> None:
    assert runs[mode].rows["Ins, upper"]["haplogroup"] == "H40a"


def test_an_upper_case_base_after_ins_in_mixed_case_does_not_warn(runs: dict) -> None:
    assert runs["default"].rows["Ins, upper"]["warnings"] == []


@pytest.mark.parametrize("token", LOWER_TOKENS)
def test_every_spelling_the_parser_reads_is_one_the_rule_is_asked_of(token: str) -> None:
    """The list is of tokens the reader takes for an insertion: were one not, its warning
    would say nothing of the rule."""
    assert parse_polymorphism(token)[1].position == 5752  # type: ignore[union-attr]


@pytest.mark.parametrize("token", LOWER_TOKENS)
def test_every_spelling_of_a_lower_case_inserted_base_warns(token: str) -> None:
    assert by_convention([token]).warnings == (LOWER_CASE,)


@pytest.mark.parametrize("token", LOWER_TOKENS)
def test_every_spelling_of_a_lower_case_inserted_base_leaves_no_base_in_lower_case(
    token: str,
) -> None:
    """What the reader is given holds N for each lower-case base, and no firm base for it."""
    (given,) = by_convention([token]).tokens
    unknown = parse_polymorphism(given)[1].bases.count("N")  # type: ignore[union-attr]
    assert unknown == sum(base in "acgt" for base in token[4:])


#: Letters in the corrupt token: at 128,000 the rule's first pattern took 46 s, where one
#: pass over the token takes a few thousandths of a second
LONG = 128_000
#: Seconds allowed: far above one pass on a slow machine, far below the 46
ALLOWED = 10.0


@pytest.mark.parametrize("notation", [None, "empop", "phylotree"])
def test_a_long_corrupt_insertion_is_looked_at_once_not_once_a_letter(
    notation: str | None,
) -> None:
    token = "5752.1" + "a" * LONG + "!"
    started = time.perf_counter()
    by_convention([token], notation)
    assert time.perf_counter() - started < ALLOWED


def test_a_long_corrupt_insertion_is_left_for_the_reader_to_refuse() -> None:
    token = "5752.1" + "a" * 1000 + "!"
    assert by_convention([token]).tokens == [token]
