"""The spellings of a deletion, an insertion and the rCRS base that ISFG, EMPOP and SWGDAM
write and Haplogrep's HSD does not (TASKS.md B21; ``docs/design/hsd-notation.md``, "The
readings"). The forms themselves are in ``tests/empop_notation_forms.py``; here, a base
written with one that is not the rCRS base, the spellings beside the notation option, and
the adapter's own reading.

The expected values are the tree's (``motif``: H2a5b1 is H2a5b with 249d, H40a is H40 with
5752.1A, H+152 is H with 152C) and the rCRS's bases: A at 249, T at 152, G at 3010.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from evehap.adapters.hsd import HSDAdapter, parse_polymorphism
from evehap.core.polys import Deletion, Insertion, Substitution
from tests.empop_notation_forms import COVERED, GENOME, LOWER_CASE, SKIPPED, motif
from tests.hsd_lines import Ran, run_lines

NOT_RCRS = "the base before the position is not the rCRS's"
#: key: (node, tokens)
LINES = {
    "another base deleted": ("H2a5b", "C249-"),
    "another base deleted, after del": ("H2a5b", "249delC"),
    "another base deleted, before del": ("H2a5b", "C249del"),
    "another base alone": ("H", "C152"),
    "the rCRS base alone": ("H", "T152"),
    "the rCRS base alone, beside a variant": ("H", "T152 152C"),
    "a lower-case base inserted with +": ("H40", "5752+a"),
    "a lower-case base inserted with ins": ("H40", "5752insa"),
    "a lower-case base inserted after -": ("H40", "-5752.1a"),
    "two insertions that clash": ("H40", "5752+A -5752.1C"),
    "the second inserted base alone, after -": ("H40", "-5752.2A"),
}


@pytest.fixture(scope="module")
def ran(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    lines = {key: f"{motif(node)} {tokens}" for key, (node, tokens) in LINES.items()}
    return run_lines(tmp_path_factory.mktemp("spellings"), lines)


def _covered(unknown: int) -> float:
    return round((COVERED - unknown) / GENOME, 5)


WRONG_BASE = {
    "another base deleted": "C249-",
    "another base deleted, after del": "249delC",
    "another base deleted, before del": "C249del",
    "another base alone": "C152",
}


@pytest.mark.parametrize("key", WRONG_BASE)
def test_a_base_that_is_not_the_rcrs_s_is_refused_aloud(key: str, ran: Ran) -> None:
    assert ran.rows[key]["warnings"] == [SKIPPED]


@pytest.mark.parametrize("key", WRONG_BASE)
def test_the_note_says_the_base_is_not_the_rcrs_s(key: str, ran: Ran) -> None:
    assert f"{WRONG_BASE[key]!r} ({NOT_RCRS})" in ran.stderr


@pytest.mark.parametrize("key", WRONG_BASE)
def test_a_refused_spelling_leaves_its_position_unobserved(key: str, ran: Ran) -> None:
    assert ran.rows[key]["coverage_fraction"] == _covered(1)


@pytest.mark.parametrize("key", [k for k in WRONG_BASE if "deleted" in k])
def test_a_refused_deletion_is_not_the_deletion(key: str, ran: Ran) -> None:
    """H2a5b1 is H2a5b with 249d."""
    assert ran.rows[key]["haplogroup"] == "H2a5b"


def test_the_rcrs_base_alone_is_observed(ran: Ran) -> None:
    assert ran.rows["the rCRS base alone"]["coverage_fraction"] == _covered(0)


def test_the_rcrs_base_alone_is_no_warning(ran: Ran) -> None:
    assert ran.rows["the rCRS base alone"]["warnings"] == []


def test_the_rcrs_base_alone_beside_a_variant_is_two_tokens(ran: Ran) -> None:
    """`T152` says T and `152C` says C: as `152T 152C`."""
    assert ran.rows["the rCRS base alone, beside a variant"]["haplogroup"] == "H+152"


LOWER_INSERTED = [key for key in LINES if key.startswith("a lower-case base inserted")]


@pytest.mark.parametrize("key", LOWER_INSERTED)
def test_a_lower_case_base_inserted_in_another_spelling_is_unknown(key: str, ran: Ran) -> None:
    """H40a is H40 with 5752.1A: read firm whatever the case, the line would be H40a."""
    assert ran.rows[key]["haplogroup"] == "H40"


@pytest.mark.parametrize("key", LOWER_INSERTED)
def test_a_lower_case_base_inserted_in_another_spelling_warns(key: str, ran: Ran) -> None:
    assert ran.rows[key]["warnings"] == [LOWER_CASE]


def test_two_spellings_of_insertions_that_clash_are_refused(ran: Ran) -> None:
    assert ran.rows["two insertions that clash"]["warnings"] == [SKIPPED]


def test_the_number_of_an_insertion_written_after_a_dash_is_read(ran: Ran) -> None:
    """`-5752.2A` with no first inserted base is refused as `5752.2A` is; read as
    `5752.1A` it would be H40a."""
    assert ran.rows["the second inserted base alone, after -"]["warnings"] == [SKIPPED]


def test_the_second_inserted_base_alone_after_a_dash_is_not_the_insertion(ran: Ran) -> None:
    assert ran.rows["the second inserted base alone, after -"]["haplogroup"] == "H40"


SPELLED = {
    "249-": (None, Deletion(249, 249)),
    "A249-": ("A", Deletion(249, 249)),
    "249delA": ("A", Deletion(249, 249)),
    "249DELA": ("A", Deletion(249, 249)),
    "A249del": ("A", Deletion(249, 249)),
    "A249DEL": ("A", Deletion(249, 249)),
    "-315.1C": (None, Insertion(315, 1, "C")),
    "-309.2C": (None, Insertion(309, 2, "C")),
    "315+C": (None, Insertion(315, 1, "C")),
    "309+CC": (None, Insertion(309, 1, "CC")),
    "490insT": (None, Insertion(490, 1, "T")),
    "490INST": (None, Insertion(490, 1, "T")),
    "T152": ("T", Substitution(152, "T")),
    "G3010": ("G", Substitution(3010, "G")),
}


@pytest.mark.parametrize("token", SPELLED)
def test_a_spelling_is_parsed_as_the_state_it_writes(token: str) -> None:
    assert parse_polymorphism(token) == SPELLED[token]


@pytest.mark.parametrize(
    "token", ["249--", "-249-", "315+", "315++C", "-315+C", "490ins", "T152-d"]
)
def test_what_is_no_spelling_is_not_parsed(token: str) -> None:
    with pytest.raises(ValueError):
        parse_polymorphism(token)


@pytest.mark.parametrize(
    ("notation", "called"), [(None, "H2a5b1"), ("phylotree", "H2a5b1"), ("empop", "H2a5b1")]
)
def test_a_dash_is_a_deletion_in_every_notation(
    notation: str | None, called: str, tmp_path: Path
) -> None:
    """ISFG recommendation 8 writes a deletion `249-` or `249del`; neither is the `d` that
    EMPOP reads as a mixture."""
    options = ("--notation", notation) if notation else ()
    ran = run_lines(tmp_path, {"dash": f"{motif('H2a5b')} A249-"}, *options)
    assert ran.rows["dash"]["haplogroup"] == called


def test_the_adapter_reads_the_rcrs_base_alone_as_an_observation_of_it(tmp_path: Path) -> None:
    path = tmp_path / "row.hsd"
    path.write_text("s\t1-16569\t?\tT152\n", encoding="utf-8")
    found = HSDAdapter().extract_profile(str(path)).observations[152]
    assert (found.major_allele, found.source) == ("T", "HSD")
