"""Tests for the poly grammar (evehap.core.polys) and the path replay (evehap.core.expected)."""

import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from evehap.core import polys
from evehap.core.expected import make_polarity, replay_path
from evehap.core.phylotree import Phylotree
from evehap.core.polys import UnrecognisedPolyError, parse_poly

DATA_DIR = Path(__file__).resolve().parents[2] / "evehap" / "data" / "phylotree"

EXPECTED_LABEL_COUNTS = {
    "rcrs": {
        "substitution": 16429,
        "back_substitution": 623,
        "deletion": 331,
        "insertion": 110,
        "back_insertion": 3,
        "unscored_insertion": 51,
        "unscored_position": 28,
        "unscored_iupac": 15,
    },
    "rsrs": {
        "substitution": 11801,
        "back_substitution": 1179,
        "deletion": 271,
        "insertion": 75,
        "back_insertion": 3,
        "unscored_insertion": 55,
    },
}


@pytest.mark.parametrize(
    ("text", "kind", "position", "derived", "back"),
    [
        ("73G", polys.SUBSTITUTION, 73, "G", False),
        ("152C!", polys.SUBSTITUTION, 152, "C", True),
        ("182T!!", polys.SUBSTITUTION, 182, "T", True),
        ("249d", polys.DELETION, 249, "-", False),
        ("2232.1A", polys.INSERTION, 2232, "A", False),
        ("8289.1CCCCCTCTA", polys.INSERTION, 8289, "CCCCCTCTA", False),
        ("5899.1C!", polys.INSERTION, 5899, "C", True),
        ("573.XC", polys.UNSCORED_INSERTION, 573, "C", False),
        ("16172Y", polys.UNSCORED_IUPAC, 16172, "Y", False),
        ("8289", polys.UNSCORED_POSITION, 8289, "", False),
    ],
)
def test_parse_poly(text, kind, position, derived, back):
    mutation = parse_poly(f" {text} ")
    assert mutation.kind == kind
    assert mutation.position == position
    assert mutation.derived == derived
    assert mutation.is_backmutation is back
    assert str(mutation) == text


def test_range_deletion_keeps_its_end():
    mutation = parse_poly("8281-8289d")
    assert mutation.position == 8281
    assert mutation.end == 8289
    assert mutation.derived == "-"


def test_insertion_keeps_its_index():
    assert parse_poly("8289.2C").insertion_index == 2


@pytest.mark.parametrize("text", ["", "!152C", "73g", "73G?", "8281-d", "315.C", "73!", "9-5d"])
def test_unknown_notation_raises(text):
    with pytest.raises(UnrecognisedPolyError):
        parse_poly(text)


def test_unscored_kinds_never_match():
    assert not parse_poly("16172Y").is_scored
    # Not a profile, on purpose: an unscored kind must not read it
    assert parse_poly("16172Y").matches(object()) is None  # type: ignore[arg-type]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_every_poly_in_the_bundled_tree_is_parsed(tree_type):
    path = DATA_DIR / f"tree-{tree_type}.xml"
    in_file = sum(1 for p in ET.parse(path).getroot().iter("poly") if p.text and p.text.strip())
    counts = Phylotree.load(str(path)).poly_counts()
    assert sum(counts.values()) == in_file
    assert dict(counts) == EXPECTED_LABEL_COUNTS[tree_type]


def test_loading_fails_on_an_unknown_poly(tmp_path):
    tree = tmp_path / "tree.xml"
    tree.write_text(
        '<phylotree><haplogroup name="A"><details><poly>73G</poly><poly>73?</poly>'
        "</details></haplogroup></phylotree>"
    )
    with pytest.raises(UnrecognisedPolyError, match="'A'.*73\\?"):
        Phylotree.load(str(tree))


def _replay(*texts):
    return [str(m) for m in replay_path(parse_poly(t) for t in texts)]


def test_back_mutation_with_the_current_letter_undoes_it():
    assert _replay("16192T", "73G", "16192T!") == ["73G"]


def test_back_mutation_with_another_letter_sets_it():
    assert _replay("263A", "263G!") == ["263G!"]


def test_back_mutation_restores_the_earlier_state():
    assert _replay("150T", "150C", "150C!") == ["150T"]


def test_later_forward_mutation_overrides_earlier():
    assert _replay("16189C", "16189T") == ["16189T"]


def test_back_insertion_removes_the_insertion():
    assert _replay("5899.1C", "73G", "5899.1C!") == ["73G"]


def test_unscored_polys_are_not_expected():
    assert _replay("573.XC", "16172Y", "8289", "73G") == ["73G"]


def test_replay_does_not_change_its_input():
    path = (parse_poly("16192T"), parse_poly("16192T!"))
    assert replay_path(path) == ()
    assert [str(m) for m in path] == ["16192T", "16192T!"]


def test_reverting_to_a_root_state_that_differs_from_the_reference_is_expected():
    # As 152 on the RSRS tree: root C, reference T; 152T then 152T! returns to C
    polarity = make_polarity(root="ACGTC", reference="ACGTT")
    assert [(m.position, m.derived) for m in replay_path((parse_poly("5T"),), polarity)] == []
    path = (parse_poly("5T"), parse_poly("5T!"))
    assert [(m.position, m.derived) for m in replay_path(path, polarity)] == [(5, "C")]


def test_states_equal_to_the_reference_are_not_expected():
    polarity = make_polarity(root="ACGTA", reference="ACGTT")
    path = (parse_poly("5T"), parse_poly("2G"))
    assert [(m.position, m.derived) for m in replay_path(path, polarity)] == [(2, "G")]


def test_untouched_root_differences_are_expected():
    polarity = make_polarity(root="ACGTA", reference="ACGTT")
    assert [(m.position, m.derived) for m in replay_path((), polarity)] == [(5, "A")]


def test_polarity_needs_equal_lengths():
    with pytest.raises(ValueError, match="length"):
        make_polarity("ACGT", "ACG")
