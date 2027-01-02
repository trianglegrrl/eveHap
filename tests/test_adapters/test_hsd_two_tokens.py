"""Two different tokens at one position of an HSD line are both kept, on the observation,
and nothing that moves or drops the observation loses one (TASKS.md B23, R-286, R-293;
``docs/design/hsd-notation.md``, "Two tokens at one position").

The expected values are the tree's (the motifs, by ``tests.empop_notation_forms.motif``),
the weights file's, and the rCRS's bases: C at 3107's neighbours aside, 3107 is the
placeholder N; 290-291 is AA in a run that ends at 291; 523-524 is the last AC of five.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import evehap
from evehap.adapters.hsd import HSDAdapter
from evehap.core.profile import AlleleProfile
from tests.empop_notation_forms import motif
from tests.hsd_lines import Ran, run_lines

TWO_BASES = "HSD_TWO_BASES"
BOTH_ORDERS = {
    # the placeholder position, whose observation is dropped before scoring
    "3107 two bases": ("H", "3107C 3107T"),
    "3107 base and deletion": ("H", "3107A 3107d"),
    # a base inside a deletion run the tree knows (C1 has 290d 291d)
    "run on C1": ("C1", "291A"),
    # a base and a deletion at the first position of a run, in a repeat
    "run in a repeat": ("H", "523A 523d 524d"),
    # a base at the first position of a run of three
    "run of three": ("H", "5752G 5752-5754d"),
}


def _orders(tokens: str) -> tuple[str, str]:
    return tokens, " ".join(reversed(tokens.split()))


@pytest.fixture(scope="module")
def ran(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    lines = {}
    for key, (node, tokens) in BOTH_ORDERS.items():
        for order, written in zip(("as written", "reversed"), _orders(tokens), strict=True):
            lines[f"{key}, {order}"] = f"{motif(node)} {written}"
    lines["both known"] = f"{motif('H2a5b')} 249d 249G"
    lines["both known, reversed"] = f"{motif('H2a5b')} 249G 249d"
    lines["one known"] = f"{motif('H2a5b')} 249d"
    lines["three states"] = f"{motif('H')} 152C 152A 152d"
    lines["the same twice"] = f"{motif('H')} 152C 152C"
    lines["hotspot"] = f"{motif('H')} 16183C 16183d"
    return run_lines(tmp_path_factory.mktemp("two_tokens"), lines)


ORDERS = ("as written", "reversed")


@pytest.mark.parametrize("order", ORDERS)
@pytest.mark.parametrize("key", BOTH_ORDERS)
def test_a_line_with_two_tokens_at_one_position_is_a_row(ran: Ran, key: str, order: str) -> None:
    assert ran.rows[f"{key}, {order}"]["status"] == "ok"


@pytest.mark.parametrize("order", ORDERS)
@pytest.mark.parametrize("key", BOTH_ORDERS)
def test_the_row_is_its_node(ran: Ran, key: str, order: str) -> None:
    assert ran.rows[f"{key}, {order}"]["haplogroup"] == BOTH_ORDERS[key][0]


@pytest.mark.parametrize("order", ORDERS)
def test_a_base_in_a_run_the_tree_knows_loses_none_of_the_run(ran: Ran, order: str) -> None:
    """C1's motif has 290d and 291d; `291A` beside them contradicts one position only."""
    assert ran.rows[f"run on C1, {order}"]["missing_mutations"] == []


@pytest.mark.parametrize("order", ORDERS)
def test_a_run_beside_a_contradicted_position_is_not_moved(ran: Ran, order: str) -> None:
    """`523d 524d` is the hotspot and is left out, and `523A` is the rCRS base; nothing was
    written at 525, where the run's second position would go if it were moved (524 and
    525 are both C)."""
    assert ran.rows[f"run in a repeat, {order}"]["extra_mutations"] == []


@pytest.mark.parametrize("order", ORDERS)
def test_a_run_is_listed_as_written_each_position_once(ran: Ran, order: str) -> None:
    listed = ran.rows[f"run of three, {order}"]["extra_mutations"]
    assert sorted(listed) == ["5752G", "5752d", "5753d", "5754d"]


@pytest.mark.parametrize("order", ORDERS)
def test_the_placeholder_position_written_twice_warns(ran: Ran, order: str) -> None:
    assert TWO_BASES in ran.rows[f"3107 two bases, {order}"]["warnings"]


def _weights() -> dict[str, float]:
    """The bundled rCRS tree's weight of each poly: the file's second column."""
    path = Path(evehap.__file__).parent / "data" / "phylotree" / "weights-rcrs.txt"
    rows = (line.split("\t") for line in path.read_text(encoding="utf-8").splitlines())
    return {row[0]: float(row[1]) for row in rows if len(row) > 1 and row[0][0].isdigit()}


def test_a_token_the_tree_knows_elsewhere_counts_against_the_call(ran: Ran) -> None:
    """Worked from the weights file, not from a run: every poly of H2a5b1's motif is found,
    so the haplogroup's half of the Kulczynski score is 1; the sample also holds `249G`
    (U5a1b3a1's), so its half is the motif's weight over the motif's and 249G's."""
    weights = _weights()
    found = sum(weights[token] for token in motif("H2a5b1").split() if token in weights)
    expected = round(0.5 * (1 + found / (found + weights["249G"])), 3)
    assert ran.rows["both known"]["score"] == expected


def test_the_score_of_two_known_tokens_is_the_same_in_either_order(ran: Ran) -> None:
    assert ran.rows["both known, reversed"]["score"] == ran.rows["both known"]["score"]


def test_the_other_known_token_is_listed(ran: Ran) -> None:
    assert ran.rows["both known"]["extra_mutations"] == ["249G"]


def test_two_known_tokens_are_the_node_of_the_one_the_motif_leads_to(ran: Ran) -> None:
    assert ran.rows["both known"]["haplogroup"] == "H2a5b1"


def test_three_states_at_one_position_list_the_two_the_tree_does_not_expect(ran: Ran) -> None:
    assert sorted(ran.rows["three states"]["extra_mutations"]) == ["152A", "152d"]


def test_three_states_at_one_position_score_the_trees(ran: Ran) -> None:
    assert ran.rows["three states"]["haplogroup"] == "H+152"


def test_the_same_token_twice_is_no_contradiction(ran: Ran) -> None:
    assert ran.rows["the same twice"]["warnings"] == []


def test_a_hotspot_beside_another_token_is_left_out_alone(ran: Ran) -> None:
    """16183C is on Haplogrep's hotspot list; 16183d is not."""
    assert ran.rows["hotspot"]["extra_mutations"] == ["16183d"]


def test_a_hotspot_beside_another_token_says_both(ran: Ran) -> None:
    assert ran.rows["hotspot"]["warnings"] == [TWO_BASES, "HOTSPOT_VARIANT"]


def _profile(tmp_path: Path, polys: str) -> AlleleProfile:
    path = tmp_path / "sample.hsd"
    path.write_text(f"s1\t1-16569\tH\t{polys}\n", encoding="utf-8")
    profile = next(HSDAdapter().extract_profiles(str(path))).profile
    assert profile is not None
    return profile


@pytest.mark.parametrize("polys", ["152C 152T", "152T 152C"])
def test_the_observation_is_the_variant_whatever_the_order(tmp_path: Path, polys: str) -> None:
    assert _profile(tmp_path, polys).observations[152].major_allele == "C"


@pytest.mark.parametrize("polys", ["152C 152T", "152T 152C"])
def test_the_other_state_is_on_the_observation(tmp_path: Path, polys: str) -> None:
    assert _profile(tmp_path, polys).observations[152].other_states == ("T",)


@pytest.mark.parametrize("polys", ["152d 152A 152C", "152C 152d 152A", "152A 152C 152d"])
def test_the_states_are_ranked_a_base_before_a_deletion(tmp_path: Path, polys: str) -> None:
    found = _profile(tmp_path, polys).observations[152]
    assert (found.major_allele, found.other_states) == ("A", ("C", "-"))


def test_an_observation_has_no_other_state_unless_written(tmp_path: Path) -> None:
    assert _profile(tmp_path, "152C").observations[152].other_states == ()


def test_a_copy_of_the_profile_keeps_the_other_state(tmp_path: Path) -> None:
    copy = _profile(tmp_path, "152C 152A").copy_with()
    assert copy.observations[152].other_states == ("C",)


def test_the_variants_of_the_profile_hold_both(tmp_path: Path) -> None:
    variants = _profile(tmp_path, "152C 152A").get_variants()
    assert sorted(v for v in variants if v[0] == 152) == [(152, "T", "A"), (152, "T", "C")]


def test_the_rcrs_base_is_not_a_variant_of_the_profile(tmp_path: Path) -> None:
    variants = _profile(tmp_path, "152C 152T").get_variants()
    assert [v for v in variants if v[0] == 152] == [(152, "T", "C")]
