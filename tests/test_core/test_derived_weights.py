"""A mitoLeaf tree is scored with weights derived from its own branch counts (TASKS.md A35,
A37).

The rule is ``w = 10 - 9 ln(n) / ln(n_max)``, rounded half up to hundredths and then to
tenths, ``n`` the number of times the poly is written in the tree. Its expected values come
from two independent sources: a tree written by hand here, whose counts and weights are
worked in the comments, and Haplogrep's bundled weights files, read line by line against
counts taken from the bundled trees by this file's own XML reader.
"""

from __future__ import annotations

import hashlib
import json
import math
import warnings
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import BUNDLED_REFERENCE, main
from evehap.core.classifier import Classifier
from evehap.core.derived_weights import derive_weights, weight_of, weights_sha256
from evehap.core.phylotree import Phylotree, UnweightedTreeWarning
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from evehap.core.weights import load_mutation_weights
from evehap.resources import PHYLOTREE_DIR, TREE_TYPES
from tests.reference_fastas import write_fasta

#: The top node's eleven differences from rCRS, each written once in the tree
TOP = "73G 263G 750G 1438G 2706G 4769G 7028T 8860G 11719A 14766T 15326G"
#: 16111T is written on three branches (A, B, C), the most of any poly: weight 1.0.
#: 195C is written on two (B, C): 10 - 9 ln 2 / ln 3 = 4.3216, weight 4.3; its reversal
#: T195 (C1) is a poly of its own, or 195C would be written three times and weigh 1.0.
#: Every other poly is written once: weight 10.0.
TREE = {
    "name": "mt-MRCA",
    "HG": TOP,
    "children": [
        {
            "name": "A",
            "HG": "16111T 663G 1736G 4248C",
            "children": [
                {"name": "A+@16111", "HG": "C16111", "children": []},
                {"name": "Ad", "HG": "6308T", "children": []},
            ],
        },
        {"name": "B", "HG": "16111T 195C", "children": []},
        {
            "name": "C",
            "HG": "16111T 195C",
            "children": [{"name": "C1", "HG": "T195", "children": []}],
        },
        {"name": "D", "HG": "3010A 9540C 10398G 12705T", "children": []},
    ],
}
#: What the sample carries: the top node's and A's mutations but 16111T, Ad's 6308T, and two
#: of D's four. In units of one weight each it carries 17 mutations; A+@16111 expects 14 and
#: all are found, 0.5 (14/14 + 14/17) = 0.9118; Ad expects 16 and 15 are found,
#: 0.5 (15/16 + 15/17) = 0.9099: the reversal wins. With the derived weights the sample
#: weighs 170; A+@16111 is 0.5 (140/140 + 140/170) = 0.9118 still; Ad expects 151 (16111T
#: weighs 1) and 150 is found, 0.5 (150/151 + 150/170) = 0.9379: Ad wins.
SAMPLE = (*TOP.split(), "663G", "1736G", "4248C", "6308T", "3010A", "9540C")
#: The derived table of TREE as text, written by hand: the rule's line, then each poly in
#: code-point order with its weight
TABLE = (
    "# evehap derived weights 1: 10 - 9*ln(n)/ln(n_max), half up to 0.01 then to 0.1\n"
    "10398G\t10.0\n11719A\t10.0\n12705T\t10.0\n1438G\t10.0\n14766T\t10.0\n15326G\t10.0\n"
    "16111T\t1.0\n1736G\t10.0\n195C\t4.3\n263G\t10.0\n2706G\t10.0\n3010A\t10.0\n"
    "4248C\t10.0\n4769G\t10.0\n6308T\t10.0\n663G\t10.0\n7028T\t10.0\n73G\t10.0\n"
    "750G\t10.0\n8860G\t10.0\n9540C\t10.0\nC16111\t10.0\nT195\t10.0\n"
)
#: A tree with an insertion, written by hand. Its top node has twenty substitutions, so
#: that a sample shows the twenty sites a call needs. 5899.1C (one C more in the C-tract
#: that ends at 5899) is written on two branches, P and S1, the most of any poly: weight
#: 1.0. Every other poly is written once: weight 10.0.
INSERTION_TOP = TOP + " 152C 195C 663G 1736G 4248C 6308T 12705T 16111T 16223T"
INSERTION_TREE = {
    "name": "mt-MRCA",
    "HG": INSERTION_TOP,
    "children": [
        {"name": "P", "HG": "5899.1C 10398G", "children": []},
        {
            "name": "S",
            "HG": "3010A",
            "children": [{"name": "S1", "HG": "5899.1C 9540C", "children": []}],
        },
    ],
}
#: The sample carries the top node's mutations, P's insertion and 10398G, and S's 3010A: it
#: weighs 200 + 1 + 10 + 10 = 221. P expects 211 and all of it is found:
#: 0.5 (211/211 + 211/221) = 0.9774. S scores 0.5 (210/210 + 210/221) = 0.9751 and S1
#: 0.5 (211/221 + 211/221) = 0.9548. Were the insertion to weigh the 5 of a mutation with no
#: weight, P would score 0.5 (215/215 + 215/225) = 0.9778.
INSERTION_SAMPLE = (*INSERTION_TOP.split(), "10398G", "3010A")
INSERTED_AFTER = 5899

#: Lines of each bundled weights file the rule gives exactly, from the bundled tree's own
#: poly counts, of the lines in the file (measured 2026-12-29). Not reproduced: rcrs,
#: 2232.2A, whose weight is that of two branches and the tree writes it once; rsrs, 15
#: lines naming a poly the tree does not write and 18 whose weight follows no count of it
#: (the file was made from the rCRS tree's and renamed)
BUNDLED_FIT = {"rcrs": (5269, 5270), "rcrs17": (4560, 4560), "rsrs": (4555, 4588)}
#: Haplogrep's weights file of each bundled tree. The rsrs tree is scored with another,
#: made from Haplogrep's (TASKS.md A44, tests/test_core/test_rsrs_branch_weights.py)
HAPLOGREP_WEIGHTS = {
    "rcrs": Path(TREE_TYPES["rcrs"]["weights"]),
    "rcrs17": Path(TREE_TYPES["rcrs17"]["weights"]),
    "rsrs": PHYLOTREE_DIR / "weights-rsrs.txt",
}
#: sha256 of Haplogrep's weights files, as ``evehap/data/NOTICE`` records them
BUNDLED_SHA256 = {
    "rcrs": "5328a963015f17156754b38acc319ad1d3afdb63e83fbe50e44ebf616412cd23",
    "rcrs17": "d0962699365c7fe6f0b41f7c1793513fa950597c971c859beeb7dc0e3f8ab92a",
    "rsrs": "c58538f6cb76cf5359833336c46f7a973cb8600ee5eaf185fe016bf742686164",
}


def _tree(tmp_path: Path, tree: dict = TREE) -> Path:
    path = tmp_path / "tree.json"
    path.write_text(json.dumps(tree))
    return path


def _weights(tmp_path: Path, tree: dict = TREE) -> dict[str, float]:
    """The weights the tree derives when it is loaded with no weights file."""
    derived = Phylotree.load(str(_tree(tmp_path, tree))).derived_weights
    assert derived is not None
    return derived


def _fasta(tmp_path: Path) -> Path:
    bases = list(rcrs_sequence())
    for poly in SAMPLE:
        bases[int(poly[:-1]) - 1] = poly[-1]
    return write_fasta(tmp_path / "one.fasta", ("s1", "".join(bases)))


def _row(tmp_path: Path) -> dict:
    args = ["classify", str(_fasta(tmp_path)), "--tree", str(_tree(tmp_path)), "-q"]
    result = CliRunner().invoke(main, [*args, "--output-format", "json"])
    row: dict
    (row,) = json.loads(result.stdout)
    return row


# --- the rule ----------------------------------------------------------------------------


def test_the_most_repeated_mutation_weighs_one() -> None:
    assert weight_of(275, 275) == 1.0


def test_a_mutation_on_one_branch_weighs_ten() -> None:
    assert weight_of(1, 275) == 10.0


def test_a_rarer_mutation_weighs_more() -> None:
    assert weight_of(2, 275) > weight_of(3, 275)


def test_the_weight_is_rounded_through_hundredths() -> None:
    """Haplogrep's rcrs file gives a count of 22 of 275 (16213A) the weight 5.1; the rule
    gives 5.0471, which is 5.0 rounded once and 5.1 rounded to 5.05 first."""
    assert weight_of(22, 275) == 5.1


def test_a_tree_that_repeats_no_mutation_weighs_each_ten() -> None:
    """ln(1) is 0: there is no most repeated mutation to scale by."""
    assert weight_of(1, 1) == 10.0


@pytest.mark.parametrize("count", [0, 4])
def test_a_count_outside_the_trees_range_is_refused(count: int) -> None:
    with pytest.raises(ValueError, match="not between 1 and the largest"):
        weight_of(count, 3)


# --- counting a tree written by hand -------------------------------------------------------


def test_a_mutation_on_two_of_three_branches(tmp_path: Path) -> None:
    assert _weights(tmp_path)["195C"] == 4.3


def test_the_most_repeated_mutation_of_the_tree(tmp_path: Path) -> None:
    assert _weights(tmp_path)["16111T"] == 1.0


def test_a_mutation_written_once(tmp_path: Path) -> None:
    assert _weights(tmp_path)["6308T"] == 10.0


def test_a_reversal_is_counted_apart_from_its_mutation(tmp_path: Path) -> None:
    assert _weights(tmp_path)["T195"] == 10.0


def test_a_range_deletion_counts_for_each_position(tmp_path: Path) -> None:
    """A JSON tree may write PhyloTree notation; the scorer looks a deleted position up as
    ``522d``, so the range is counted under each position it deletes."""
    tree = {"name": "top", "HG": "73G", "children": [{"name": "a", "HG": "522-523d 73G"}]}
    weights = _weights(tmp_path, tree)
    assert (weights["522d"], weights["523d"], weights["73G"]) == (10.0, 10.0, 1.0)


def test_the_scorer_uses_the_derived_weights(tmp_path: Path) -> None:
    tree = Phylotree.load(str(_tree(tmp_path)))
    assert KulczynskiScorer(tree).weights == derive_weights(tree)


def _insertion_row(tmp_path: Path) -> dict:
    bases = list(rcrs_sequence())
    for poly in INSERTION_SAMPLE:
        bases[int(poly[:-1]) - 1] = poly[-1]
    bases.insert(INSERTED_AFTER, "C")
    fasta = write_fasta(tmp_path / "ins.fasta", ("s1", "".join(bases)))
    tree = _tree(tmp_path, INSERTION_TREE)
    args = ["classify", str(fasta), "--tree", str(tree), "-q", "--output-format", "json"]
    row: dict
    (row,) = json.loads(CliRunner().invoke(main, args).stdout)
    return row


def test_an_insertion_written_on_two_branches(tmp_path: Path) -> None:
    assert _weights(tmp_path, INSERTION_TREE)["5899.1C"] == 1.0


def test_the_sample_with_the_insertion_is_called_at_its_node(tmp_path: Path) -> None:
    assert _insertion_row(tmp_path)["haplogroup"] == "P"


def test_an_insertion_is_scored_with_its_derived_weight(tmp_path: Path) -> None:
    """0.9774 by hand (INSERTION_SAMPLE); 0.978 if the insertion had no weight."""
    assert _insertion_row(tmp_path)["score"] == 0.977


# --- what it does to a call ----------------------------------------------------------------


def test_the_coding_mutation_outweighs_the_missed_common_one(tmp_path: Path) -> None:
    assert _row(tmp_path)["haplogroup"] == "Ad"


def test_the_score_is_the_weighted_one(tmp_path: Path) -> None:
    """0.9379 by hand (SAMPLE), which the row gives to three decimals; the unweighted
    score of the node called before, 0.9118, would be 0.912."""
    assert _row(tmp_path)["score"] == 0.938


def test_weights_given_win_over_the_derived_ones(tmp_path: Path) -> None:
    """An empty weights file weighs every mutation the same: the call before this change."""
    empty = tmp_path / "weights.txt"
    empty.write_text("")
    tree = Phylotree.load(str(_tree(tmp_path)), str(empty))
    profile = FASTAAdapter(str(BUNDLED_REFERENCE)).extract_profile(str(_fasta(tmp_path)))
    result = Classifier(tree, reference=rcrs_sequence()).classify(profile)
    assert result.haplogroup == "A+@16111"


def test_a_tree_loaded_with_weights_carries_no_derived_ones(tmp_path: Path) -> None:
    empty = tmp_path / "weights.txt"
    empty.write_text("")
    assert Phylotree.load(str(_tree(tmp_path)), str(empty)).derived_weights is None


# --- what the run says ---------------------------------------------------------------------


def test_the_row_records_the_sha256_of_the_derived_table(tmp_path: Path) -> None:
    expected = hashlib.sha256(TABLE.encode()).hexdigest()
    assert _row(tmp_path)["provenance"]["weights_sha256"] == expected


def test_the_table_hashed_is_the_trees(tmp_path: Path) -> None:
    assert weights_sha256(_weights(tmp_path)) == hashlib.sha256(TABLE.encode()).hexdigest()


def test_the_tree_line_says_the_weights_are_derived(tmp_path: Path) -> None:
    args = ["classify", str(_fasta(tmp_path)), "--tree", str(_tree(tmp_path))]
    result = CliRunner().invoke(main, args)
    assert "(a mitoLeaf tree, weighted by its own branch counts; " in result.stderr


# --- the bundled trees are left alone --------------------------------------------------------


@pytest.mark.parametrize("tree_type", sorted(BUNDLED_FIT))
def test_a_bundled_tree_carries_no_derived_weights(tree_type: str) -> None:
    assert Phylotree.load(str(TREE_TYPES[tree_type]["tree"])).derived_weights is None


@pytest.mark.parametrize("tree_type", sorted(BUNDLED_FIT))
def test_a_bundled_tree_is_scored_with_its_file(tree_type: str) -> None:
    config = TREE_TYPES[tree_type]
    scorer = KulczynskiScorer(Phylotree.load(str(config["tree"])))
    assert scorer.weights == load_mutation_weights(str(config["weights"]))


@pytest.mark.parametrize("tree_type", sorted(BUNDLED_SHA256))
def test_a_bundled_weights_file_is_unchanged(tree_type: str) -> None:
    content = HAPLOGREP_WEIGHTS[tree_type].read_bytes()
    assert hashlib.sha256(content).hexdigest() == BUNDLED_SHA256[tree_type]


def test_an_xml_tree_without_weights_is_still_unweighted(tmp_path: Path) -> None:
    xml = tmp_path / "tree.xml"
    xml.write_text(
        '<?xml version="1.0" encoding="UTF-8"?><phylotree>'
        '<haplogroup name="H2a2a1"><details></details>'
        '<haplogroup name="X1"><details><poly>3010A</poly></details></haplogroup>'
        "</haplogroup></phylotree>"
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UnweightedTreeWarning)
        tree = Phylotree.load(str(xml), root_sequence=rcrs_sequence())
    assert KulczynskiScorer(tree).weights == {}


# --- the rule is the one Haplogrep's files follow ------------------------------------------


def _reproduced(tree_type: str) -> tuple[int, int]:
    """Lines of the bundled weights file whose weight the rule gives from the number of
    <poly> elements of the bundled tree with the line's text, and the lines in the file."""
    config = TREE_TYPES[tree_type]
    polys = ET.parse(config["tree"]).getroot().iter("poly")
    counts = Counter((poly.text or "").strip() for poly in polys)
    most = max(counts.values())
    lines = [line.split("\t") for line in HAPLOGREP_WEIGHTS[tree_type].read_text().splitlines()]
    same = sum(
        name in counts and math.isclose(weight_of(counts[name], most), float(weight))
        for name, weight, *_ in lines
    )
    return same, len(lines)


@pytest.mark.parametrize("tree_type", sorted(BUNDLED_FIT))
def test_the_rule_reproduces_the_bundled_weights_file(tree_type: str) -> None:
    assert _reproduced(tree_type) == BUNDLED_FIT[tree_type]
