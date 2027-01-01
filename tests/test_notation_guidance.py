"""The sentences the HSD reader prints where a reading depends on the notation (TASKS.md
B23, step 11; ``docs/design/hsd-notation.md``, "The guidance in the output").

Each sentence is printed whole, is held word for word by ``docs/notation.md`` under the
anchor its link names, and every clause of it has a claim in ``tests/notation_claims.py``
that is run through the CLI, so a sentence cannot say what the reader does not do.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest

import evehap
from evehap.adapters.hsd_guidance import GUIDANCE, page_link
from tests.empop_notation_forms import COVERED, GENOME, motif
from tests.hsd_lines import Ran, run_lines
from tests.notation_claims import CAPITAL_D, CLAIMS, LOWER_CASE, TWO_BASES, Claim
from tests.test_notation_page import ANCHORS, PAGE, heading_ids

ROOT = Path(__file__).resolve().parent.parent

#: The sentence of each code, word for word as the design gives it; ``{tokens}`` is the
#: sample's own tokens
SENTENCES = {
    LOWER_CASE: (
        "a lower-case base is read by eveHap's default: the rCRS base or a transition from "
        "it in lower case is unclear and not scored (EMPOP writes a mixture with a deletion "
        "so), and so is an inserted base (with and without the insertion); a lower-case "
        "transversion is read as the firm base PhyloTree writes so (as 4763a is 4763A), "
        "where EMPOP means a mixture with a deletion."
    ),
    CAPITAL_D: (
        "a capital D after a position is read as a deletion, as Haplogrep reads it; in ISFG "
        "and EMPOP notation D is A, G or T."
    ),
    TWO_BASES: (
        "two different tokens at one position ({tokens}): both are kept, as Haplogrep 3 "
        "keeps them. A state the called haplogroup expects counts for it; any other is "
        "listed as private, unless it is the rCRS base or an excluded hotspot. Write one "
        "token a position, or an IUPAC code for a mixture."
    ),
}
ANCHOR_OF = {LOWER_CASE: "lower-case", CAPITAL_D: "d-and-d", TWO_BASES: "two-tokens"}
#: The sentences said once a file, whatever the number of samples that earn them
ONCE_A_FILE = (LOWER_CASE, CAPITAL_D)


@pytest.fixture(scope="module")
def claimed(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    """The row of each claim, each set of options its own run."""
    rows: dict[str, dict[str, Any]] = {}
    for options in sorted({claim.options for claim in CLAIMS}):
        lines = {
            c.id: f"{motif(c.node, c.without)} {c.tokens}" for c in CLAIMS if c.options == options
        }
        rows |= run_lines(tmp_path_factory.mktemp("claims"), lines, *options).rows
    return rows


# --- the sentences


@pytest.mark.parametrize("key", sorted(SENTENCES))
def test_the_sentence_is_the_designs(key: str) -> None:
    assert GUIDANCE[key].text == SENTENCES[key]


def test_no_sentence_is_printed_that_the_design_does_not_give() -> None:
    assert sorted(GUIDANCE) == sorted(SENTENCES)


@pytest.mark.parametrize("key", sorted(SENTENCES))
def test_the_sentence_links_its_anchor(key: str) -> None:
    assert GUIDANCE[key].anchor == ANCHOR_OF[key]


def test_the_link_names_the_page_of_this_version() -> None:
    assert page_link("two-tokens") == (
        f"https://github.com/trianglegrrl/eveHap/blob/v{evehap.__version__}"
        "/docs/notation.md#two-tokens"
    )


def test_the_page_the_link_names_is_in_this_tree() -> None:
    path = page_link("two-tokens").split(f"/blob/v{evehap.__version__}/", 1)[1].split("#")[0]
    assert (ROOT / path) == PAGE


@pytest.mark.parametrize("key", sorted(SENTENCES))
def test_the_anchor_is_a_heading_of_the_page(key: str) -> None:
    assert GUIDANCE[key].anchor in heading_ids(PAGE.read_text(encoding="utf-8"))


@pytest.mark.parametrize("key", sorted(SENTENCES))
def test_the_anchor_is_one_of_the_released_ones(key: str) -> None:
    assert GUIDANCE[key].anchor in ANCHORS


def _section(anchor: str) -> str:
    """The text of the page under the heading whose id is ``anchor``, to the next heading."""
    text = PAGE.read_text(encoding="utf-8")
    heading = next(
        line
        for line in text.splitlines()
        if line.startswith("#") and heading_ids(line + "\n") == [anchor]
    )
    body = text.split(heading, 1)[1].split("\n#", 1)[0]
    # a quoted sentence's lines each start with the quote mark
    return " ".join(body.replace("\n> ", "\n").split())


def test_the_page_holds_the_two_tokens_sentence_word_for_word() -> None:
    sentence = SENTENCES[TWO_BASES].format(tokens="152C 152T")
    assert sentence in _section("two-tokens")


@pytest.mark.parametrize("key", ONCE_A_FILE)
def test_the_page_holds_the_sentence_word_for_word(key: str) -> None:
    assert SENTENCES[key] in _section(ANCHOR_OF[key])


# --- each clause, run


@pytest.mark.parametrize("key", sorted(SENTENCES))
def test_every_sentence_has_a_claim(key: str) -> None:
    assert any(claim.sentence == key for claim in CLAIMS)


def test_no_claim_is_of_a_sentence_that_is_not_printed() -> None:
    assert {claim.sentence for claim in CLAIMS} <= set(SENTENCES)


CASES = [pytest.param(claim, id=claim.id) for claim in CLAIMS]


@pytest.mark.parametrize("claim", CASES)
def test_the_claim_is_called_as_it_says(claim: Claim, claimed: dict[str, Any]) -> None:
    assert claimed[claim.id]["haplogroup"] == claim.haplogroup


@pytest.mark.parametrize("claim", CASES)
def test_the_claim_lists_as_private_what_it_says(claim: Claim, claimed: dict[str, Any]) -> None:
    assert set(claim.private) <= set(claimed[claim.id]["extra_mutations"])


@pytest.mark.parametrize("claim", CASES)
def test_the_claim_lists_nowhere_what_it_says(claim: Claim, claimed: dict[str, Any]) -> None:
    row = claimed[claim.id]
    listed = row["found_mutations"] + row["extra_mutations"] + row["missing_mutations"]
    assert set(claim.unlisted) & set(listed) == set()


@pytest.mark.parametrize("claim", CASES)
def test_the_claim_reports_the_mixed_sites_it_says(claim: Claim, claimed: dict[str, Any]) -> None:
    sites = claimed[claim.id]["mixed_site_list"]
    assert [(s["position"], "".join(s["alleles"])) for s in sites] == list(claim.mixed)


@pytest.mark.parametrize("claim", CASES)
def test_the_claim_covers_what_it_says(claim: Claim, claimed: dict[str, Any]) -> None:
    covered = round((COVERED - claim.uncovered) / GENOME, 5)
    assert claimed[claim.id]["coverage_fraction"] == covered


@pytest.mark.parametrize("claim", CASES)
def test_the_claim_warns_as_it_says(claim: Claim, claimed: dict[str, Any]) -> None:
    assert claimed[claim.id]["warnings"] == list(claim.warnings)


# --- where the sentence is said


@pytest.fixture(scope="module")
def two(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    lines = {
        "plain": motif("H"),
        "rcrs base": f"{motif('H')} 152C 152T",
        "reversed": f"{motif('H')} 152T 152C",
        "two positions": f"{motif('H')} 152d 152C 3010T 3010C",
        "seven": motif("H") + "".join(f" {p}A {p}C" for p in range(5000, 5007)),
    }
    return run_lines(tmp_path_factory.mktemp("two_said"), lines)


def _said_of(ran: Ran, sample: str) -> list[str]:
    start = f"sample '{sample}': "
    return [line[len(start) :] for line in ran.warnings_said() if line.startswith(start)]


def test_the_two_tokens_sentence_is_said_whole_with_its_link(two: Ran) -> None:
    sentence = SENTENCES[TWO_BASES].format(tokens="152C 152T")
    assert _said_of(two, "s1") == [f"{sentence} See {page_link('two-tokens')}"]


def test_the_sentence_names_the_tokens_in_one_order_whatever_the_lines(two: Ran) -> None:
    assert _said_of(two, "s2") == _said_of(two, "s1")


def test_the_sentence_names_each_position_in_position_order(two: Ran) -> None:
    assert "(152C 152d, 3010C 3010T)" in _said_of(two, "s3")[0]


def test_the_sentence_names_five_positions_and_counts_the_rest(two: Ran) -> None:
    assert "5004A 5004C and 2 more)" in _said_of(two, "s4")[0]


def test_a_line_with_one_token_a_position_says_nothing(two: Ran) -> None:
    assert _said_of(two, "s0") == []


def test_the_sentence_is_said_once_a_sample(two: Ran) -> None:
    assert len(two.warnings_said()) == 4


def test_the_sentence_is_on_stderr_under_q(two: Ran) -> None:
    """``run_lines`` passes ``-q``: a warning is printed all the same."""
    assert two.stderr.count("two different tokens at one position") == 4


def test_the_rows_keep_their_keys(two: Ran) -> None:
    assert set(two.rows["rcrs base"]) == set(two.rows["plain"])


# --- a sentence said once a file


@pytest.fixture(scope="module")
def lower(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    lines = {
        "plain": motif("H"),
        "a transition": f"{motif('H')} 152c",
        "a transversion": f"{motif('H1')} 4763a",
        "an insertion": f"{motif('H40')} 5752.1a",
    }
    return run_lines(tmp_path_factory.mktemp("lower_said"), lines)


def test_the_lower_case_sentence_is_said_whole_with_its_link(lower: Ran) -> None:
    assert lower.warnings_said() == [f"{SENTENCES[LOWER_CASE]} See {page_link('lower-case')}"]


def test_the_lower_case_sentence_is_said_once_for_three_samples(lower: Ran) -> None:
    assert lower.stderr.count("a lower-case base is read by eveHap's default") == 1


def test_a_sample_without_a_lower_case_base_does_not_carry_the_code(lower: Ran) -> None:
    assert lower.rows["plain"]["warnings"] == []


def test_a_file_without_a_lower_case_base_says_nothing(two: Ran) -> None:
    assert two.stderr.count("lower-case") == 0


@pytest.mark.parametrize("workers", ["1", "2"])
def test_the_sentences_are_said_once_whatever_the_workers(
    workers: str, tmp_path_factory: pytest.TempPathFactory
) -> None:
    lines = {f"row {i}": f"{motif('H')} 152c 3010C 3010T" for i in range(6)}
    ran = run_lines(tmp_path_factory.mktemp("workers"), lines, "--workers", workers)
    assert (ran.stderr.count("a lower-case base"), ran.stderr.count("two different")) == (1, 6)


@pytest.fixture(scope="module")
def capital(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    lines = {
        "D": f"{motif('H2a5b')} 249D",
        "a range": f"{motif('B4')} 8281-8289D",
        "d": f"{motif('H2a5b')} 249d",
        "DEL": f"{motif('H2a5b')} 249DEL",
        "del": f"{motif('H2a5b')} 249del",
        "Del": f"{motif('H2a5b')} 249Del",
    }
    return run_lines(tmp_path_factory.mktemp("capital_said"), lines)


def test_the_capital_d_sentence_is_said_whole_once_for_two_samples(capital: Ran) -> None:
    assert capital.warnings_said() == [f"{SENTENCES[CAPITAL_D]} See {page_link('d-and-d')}"]


@pytest.mark.parametrize("key", ["d", "DEL", "del", "Del"])
def test_a_deletion_written_another_way_does_not_carry_the_code(key: str, capital: Ran) -> None:
    assert capital.rows[key]["warnings"] == []


@pytest.mark.parametrize("key", ["d", "DEL", "del", "Del"])
def test_a_deletion_written_another_way_is_the_deletion(key: str, capital: Ran) -> None:
    """H2a5b1 is H2a5b with 249d."""
    assert capital.rows[key]["haplogroup"] == "H2a5b1"
