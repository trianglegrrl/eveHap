"""Tree metadata and output notation: back mutations with nothing to revert, canonical
mutation strings, and lookups by any spelling of a haplogroup name."""

import warnings
from collections import Counter

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.phylotree import Phylotree
from evehap.core.polys import Mutation, parse_poly
from evehap.core.roots import DATA_DIR
from evehap.output.result import HaplogroupResult

TREES = DATA_DIR / "phylotree"
# Back mutations on a branch whose path never changed that position (or insertion
# anchor): nothing to revert
UNRESOLVED_RSRS = {"16233C!": 6, "1438A!": 1, "5899.1C!": 1}


def _load(tree_type: str) -> Phylotree:
    return Phylotree.load(str(TREES / f"tree-{tree_type}.xml"))


def test_rsrs_back_mutations_with_nothing_to_revert_are_listed():
    tree = _load("rsrs")
    assert Counter(notation for _, notation in tree.unresolved_back_mutations) == Counter(
        UNRESOLVED_RSRS
    )
    assert ("D5a2", "1438A!") in tree.unresolved_back_mutations
    assert ("L3x1a1", "5899.1C!") in tree.unresolved_back_mutations


def test_rcrs_back_mutations_all_have_something_to_revert():
    assert _load("rcrs").unresolved_back_mutations == ()


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_bundled_trees_load_without_warnings(tree_type):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _load(tree_type)


def test_info_on_a_tree_shows_its_metadata():
    result = CliRunner().invoke(main, ["info", str(TREES / "tree-rsrs.xml")])
    assert result.exit_code == 0, result.output
    assert "Root: RSRS" in result.output
    assert "Back mutations with nothing to revert: 8" in result.output
    assert "D5a2 1438A!" in result.output


def test_output_mutations_are_states_in_one_notation():
    """States against rCRS: no back-mutation marks, deletions as ``d``."""
    mutations = [
        parse_poly("152C!"),
        parse_poly("182T!!"),
        Mutation(position=8281, ancestral="C", derived="-"),
        parse_poly("2232.1A"),
        parse_poly("8281-8289d"),
        Mutation(position=73, ancestral="A", derived="G"),
    ]
    result = HaplogroupResult(sample_id="s", haplogroup="X", expected_mutations=mutations)
    assert result.to_dict()["expected_mutations"] == [
        "152C",
        "182T",
        "8281d",
        "2232.1A",
        "8281-8289d",
        "73G",
    ]


@pytest.mark.parametrize("spelling", ["H2a2a1", " H2a2a1 ", "H2a2a1\t"])
def test_get_haplogroup_normalises_like_the_loader(spelling):
    node = _load("rcrs").get_haplogroup(spelling)
    assert node is not None
    assert node.haplogroup == "H2a2a1"


def test_get_haplogroup_accepts_typographic_quotes():
    tree = _load("rsrs")
    ascii_name = next(n for n in tree.nodes if "''" in n)
    typographic = ascii_name.replace("'", "’")
    node = tree.get_haplogroup(typographic)
    assert node is not None
    assert node.haplogroup == ascii_name


@pytest.mark.parametrize("name", ["", "   ", "NOT_A_NODE"])
def test_get_haplogroup_returns_none_for_unknown_names(name):
    assert _load("rcrs").get_haplogroup(name) is None
