"""An HSD file read under ``--notation phylotree`` or ``--notation empop`` (TASKS.md B23,
R-292, R-293; ``docs/design/hsd-notation.md``, "The readings").

The expected values are the tree's (``motif``: H+152 is H with 152C, H1 is H with 3010A,
H2a5b1 is H2a5b with 249d, B4'5 has 8281-8289d and its parent R11'B6 has not), the rCRS's
bases (T at 152, A at 249, C at 299, A at 16183) and the notation's own rules: ISFG 2014,
recommendation 8 (lower case is a mixture with a deletion), IUPAC's D (A, G or T), Dür
2022, 2.1 (a lower-case code is the code with a deletion).
"""

from __future__ import annotations

import inspect
from itertools import permutations
from pathlib import Path
from typing import Any

import pytest

import evehap
from evehap.adapters.hsd import HSDAdapter
from tests.empop_notation_forms import COVERED, GENOME, MIXED, NINE, SKIPPED, TWO_BASES, motif
from tests.hsd_lines import Ran, run_lines

THREE_AT_16183 = [" ".join(order) for order in permutations(("16183g", "16183t", "16183d"))]
#: key: (node, tokens of the motif left out, tokens)
LINES = {
    "a transition": ("H", "", "152c"),
    "the rCRS base": ("H2a5b", "", "249a"),
    "the rCRS base first": ("H", "", "c299"),
    "a code": ("H", "", "152r"),
    "a lower-case n": ("H", "", "152n"),
    "d": ("H2a5b", "", "249d"),
    "del": ("H2a5b", "", "249del"),
    "a base and d": ("H", "", "152C 152d"),
    "d and a base": ("H", "", "152d 152C"),
    "a base and del": ("H", "", "152C 152del"),
    "a code and d": ("H", "", "152R 152d"),
    "a range with d": ("B4", NINE, "8281-8289d"),
    "a range with del": ("B4", NINE, "8281-8289del"),
    "firm and lower": ("H", "", "152C 152c"),
    "two lower": ("H", "", "152c 152a"),
    "two firm": ("H", "", "152C 152T"),
    "an insertion": ("H40", "", "5752.1a"),
    **{f"three: {written}": ("H", "", written) for written in THREE_AT_16183},
}


def _run(directory: Path, mode: str) -> Ran:
    lines = {key: f"{motif(node, out)} {tokens}" for key, (node, out, tokens) in LINES.items()}
    return run_lines(directory, lines, "--notation", mode)


@pytest.fixture(scope="module")
def empop(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    return _run(tmp_path_factory.mktemp("as_empop"), "empop")


@pytest.fixture(scope="module")
def phylotree(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    return _run(tmp_path_factory.mktemp("as_phylotree"), "phylotree")


def _sites(row: dict[str, Any]) -> list[tuple[int, str]]:
    return [(site["position"], "".join(sorted(site["alleles"]))) for site in row["mixed_site_list"]]


def _covered(unknown: int) -> float:
    return round((COVERED - unknown) / GENOME, 5)


# --- empop

MIXTURES = {
    "a transition": (152, "-C"),
    "the rCRS base": (249, "-A"),
    "the rCRS base first": (299, "-C"),
    "a code": (152, "-AG"),
    "d": (249, "-AGT"),
    "a base and d": (152, "-C"),
    "d and a base": (152, "-C"),
    "a code and d": (152, "-AG"),
    "firm and lower": (152, "-C"),
    "two lower": (152, "-AC"),
    **{f"three: {written}": (16183, "-GT") for written in THREE_AT_16183},
}


@pytest.mark.parametrize("key", MIXTURES)
def test_empop_notation_reports_the_mixture_the_tokens_spell(key: str, empop: Ran) -> None:
    assert _sites(empop.rows[key]) == [MIXTURES[key]]


@pytest.mark.parametrize("key", MIXTURES)
def test_empop_notation_warns_of_the_mixed_site_alone(key: str, empop: Ran) -> None:
    assert empop.rows[key]["warnings"] == [MIXED]


@pytest.mark.parametrize("key", MIXTURES)
def test_empop_notation_leaves_the_mixed_position_unscored(key: str, empop: Ran) -> None:
    assert empop.rows[key]["coverage_fraction"] == _covered(1)


def test_a_lower_case_n_under_empop_is_no_call(empop: Ran) -> None:
    """N with a deletion is any state: nothing is known, as for `152N`."""
    assert (_sites(empop.rows["a lower-case n"]), empop.rows["a lower-case n"]["warnings"]) == (
        [],
        [],
    )


def test_del_is_a_deletion_under_empop(empop: Ran) -> None:
    assert empop.rows["del"]["haplogroup"] == "H2a5b1"


def test_a_base_beside_del_under_empop_is_two_tokens(empop: Ran) -> None:
    """`del` is a deletion in every notation, so the pair contradicts itself."""
    assert empop.rows["a base and del"]["warnings"] == [TWO_BASES]


def test_a_range_with_d_is_refused_under_empop(empop: Ran) -> None:
    assert empop.rows["a range with d"]["warnings"] == [SKIPPED]


def test_a_refused_range_leaves_every_position_of_it_unobserved(empop: Ran) -> None:
    assert empop.rows["a range with d"]["coverage_fraction"] == _covered(9)


def test_a_refused_range_is_not_scored_as_the_deletion(empop: Ran) -> None:
    """Nothing is guessed: no position of the range counts as found. (The call is B4 all
    the same, from the rest of its motif; I first expected otherwise, wrongly.)"""
    found = empop.rows["a range with d"]["found_mutations"]
    assert [token for token in found if token.startswith("828")] == []


def test_a_range_with_del_is_scored_as_the_deletion(empop: Ran) -> None:
    found = empop.rows["a range with del"]["found_mutations"]
    assert [token for token in found if token.startswith("828")] != []


def test_the_note_says_why_the_range_is_refused(empop: Ran) -> None:
    assert "'8281-8289d' (a range with d is not EMPOP notation)" in empop.stderr


def test_a_range_with_del_is_the_deletion_under_empop(empop: Ran) -> None:
    assert empop.rows["a range with del"]["haplogroup"] == "B4"


def test_two_firm_tokens_are_kept_under_empop(empop: Ran) -> None:
    assert (empop.rows["two firm"]["haplogroup"], empop.rows["two firm"]["warnings"]) == (
        "H+152",
        [TWO_BASES],
    )


def test_a_lower_case_inserted_base_is_unknown_under_empop_with_no_code(empop: Ran) -> None:
    row = empop.rows["an insertion"]
    assert (row["haplogroup"], row["warnings"], row["coverage_fraction"]) == (
        "H40",
        [],
        _covered(0),
    )


# --- phylotree

FIRM = {
    "a transition": ("H+152", []),
    "the rCRS base": ("H2a5b", []),
    "the rCRS base first": ("H", []),
    "d": ("H2a5b1", []),
    "del": ("H2a5b1", []),
    "firm and lower": ("H+152", []),
    "a base and d": ("H+152", [TWO_BASES]),
    "two lower": ("H+152", [TWO_BASES]),
    "two firm": ("H+152", [TWO_BASES]),
    "a range with d": ("B4", []),
    "an insertion": ("H40a", []),
}


@pytest.mark.parametrize("key", FIRM)
def test_phylotree_notation_reads_the_token_firm(key: str, phylotree: Ran) -> None:
    assert phylotree.rows[key]["haplogroup"] == FIRM[key][0]


@pytest.mark.parametrize("key", FIRM)
def test_phylotree_notation_warns_of_a_contradiction_alone(key: str, phylotree: Ran) -> None:
    assert phylotree.rows[key]["warnings"] == FIRM[key][1]


@pytest.mark.parametrize("key", ["the rCRS base", "the rCRS base first", "a transition"])
def test_phylotree_notation_observes_the_position(key: str, phylotree: Ran) -> None:
    assert phylotree.rows[key]["coverage_fraction"] == _covered(0)


def test_a_lower_case_code_is_the_code_under_phylotree(phylotree: Ran) -> None:
    """Unchanged: a code is a mixed site whatever its case."""
    assert _sites(phylotree.rows["a code"]) == [(152, "AG")]


def test_two_lower_case_bases_under_phylotree_list_the_other(phylotree: Ran) -> None:
    assert phylotree.rows["two lower"]["extra_mutations"] == ["152A"]


# --- the adapter and the API


def test_the_hsd_adapter_takes_the_sample_and_the_notation() -> None:
    assert list(inspect.signature(HSDAdapter).parameters) == ["sample_id", "notation"]


def _profile(tmp_path: Path, notation: str | None, polys: str) -> Any:
    path = tmp_path / "row.hsd"
    path.write_text(f"s\t1-16569\t?\t{polys}\n", encoding="utf-8")
    return HSDAdapter(notation=notation).extract_profile(str(path))


def test_the_adapter_reads_two_lower_case_transitions_firm_as_phylotree(tmp_path: Path) -> None:
    """The reading R22 pinned for `73g a263g`, now the option's (the rCRS has A at both)."""
    found = _profile(tmp_path, "phylotree", "73g a263g").observations
    assert (found[73].major_allele, found[263].major_allele) == ("G", "G")


def test_the_adapter_refuses_a_notation_that_is_neither() -> None:
    with pytest.raises(ValueError, match="notation"):
        HSDAdapter(notation="isfg")


@pytest.mark.parametrize(
    ("notation", "called"), [("phylotree", "H+152"), ("empop", "H"), (None, "H")]
)
def test_the_api_takes_the_notation(notation: str | None, called: str, tmp_path: Path) -> None:
    path = tmp_path / "row.hsd"
    path.write_text(f"s\t1-16569\t?\t{motif('H')} 152c\n", encoding="utf-8")
    assert evehap.classify(path, notation=notation)[0].haplogroup == called


def test_the_api_refuses_a_notation_that_is_neither(tmp_path: Path) -> None:
    path = tmp_path / "row.hsd"
    path.write_text(f"s\t1-16569\t?\t{motif('H')}\n", encoding="utf-8")
    with pytest.raises(ValueError, match="notation"):
        evehap.classify(path, notation="isfg")
