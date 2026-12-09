"""The independent tree parser and truth replay that the truth simulation rests on."""

from __future__ import annotations

import xml.etree.ElementTree as ET

import pytest

from tests.truth.haplotype import (
    RCRS_NODE_IN_RSRS,
    derive_rsrs_root,
    haplotype,
    rcrs_sequence,
)
from tests.truth.polys import PolyKind, UnrecognisedPolyError, parse_poly
from tests.truth.tree import TREE_TYPES, load_tree, tree_path

K = PolyKind
EXPECTED_KIND_COUNTS = {
    "rcrs": {
        K.SUBSTITUTION: 16429,
        K.BACK_SUBSTITUTION: 623,
        K.DELETION: 331,
        K.INSERTION: 110,
        K.INSERTION_UNSPECIFIED_LENGTH: 51,
        K.BACK_INSERTION: 3,
        K.BARE_POSITION: 28,
        K.IUPAC: 15,
    },
    "rsrs": {
        K.SUBSTITUTION: 11801,
        K.BACK_SUBSTITUTION: 1179,
        K.DELETION: 271,
        K.INSERTION: 75,
        K.INSERTION_UNSPECIFIED_LENGTH: 55,
        K.BACK_INSERTION: 3,
    },
}
EXPECTED_TOTALS = {"rcrs": (6380, 17590), "rsrs": (5435, 13384)}


@pytest.mark.parametrize("tree_type", TREE_TYPES)
def test_every_poly_in_the_bundled_tree_is_recognised(tree_type):
    """``load_tree`` raises on any unrecognised poly; check it also lost none."""
    raw = [
        p.text.strip()
        for p in ET.parse(tree_path(tree_type)).getroot().iter("poly")
        if p.text and p.text.strip()
    ]
    tree = load_tree(tree_type)
    parsed = sum(len(node.polys) for node in tree.nodes.values())
    assert (len(tree.nodes), parsed) == EXPECTED_TOTALS[tree_type]
    assert parsed == len(raw)


@pytest.mark.parametrize("tree_type", TREE_TYPES)
def test_poly_counts_by_kind(tree_type):
    assert dict(load_tree(tree_type).kind_counts()) == EXPECTED_KIND_COUNTS[tree_type]


@pytest.mark.parametrize(
    ("text", "kind", "start", "end", "allele", "bangs"),
    [
        ("73G", K.SUBSTITUTION, 73, 73, "G", 0),
        ("152C!", K.BACK_SUBSTITUTION, 152, 152, "C", 1),
        ("182T!!", K.BACK_SUBSTITUTION, 182, 182, "T", 2),
        ("249d", K.DELETION, 249, 249, "", 0),
        ("8281-8289d", K.DELETION, 8281, 8289, "", 0),
        ("315.1C", K.INSERTION, 315, 315, "C", 0),
        ("573.XC", K.INSERTION_UNSPECIFIED_LENGTH, 573, 573, "C", 0),
        ("5899.1C!", K.BACK_INSERTION, 5899, 5899, "C", 1),
        ("16172Y", K.IUPAC, 16172, 16172, "Y", 0),
        ("8289", K.BARE_POSITION, 8289, 8289, "", 0),
    ],
)
def test_parse_poly_notations(text, kind, start, end, allele, bangs):
    poly = parse_poly(text)
    assert poly.kind == kind
    assert poly.start == start
    assert poly.end == end
    assert poly.allele == allele
    assert poly.bangs == bangs


@pytest.mark.parametrize("text", ["", "A73G", "73g", "73G?", "8281-d", "315.C"])
def test_unknown_notation_raises(text):
    with pytest.raises(UnrecognisedPolyError):
        parse_poly(text)


@pytest.mark.parametrize("tree_type", TREE_TYPES)
def test_rcrs_node_replays_to_rcrs(tree_type):
    hap = haplotype(tree_type, RCRS_NODE_IN_RSRS)
    assert hap.substitutions == ()
    assert hap.deletions == ()
    assert hap.insertions == ()
    assert hap.unresolved == ()
    assert hap.sequence() == rcrs_sequence()


def test_rsrs_root_differs_from_rcrs_at_49_positions():
    root = derive_rsrs_root()
    diffs = {i + 1: b for i, (a, b) in enumerate(zip(rcrs_sequence(), root, strict=True)) if a != b}
    assert len(diffs) == 49
    assert diffs[73] == "G"
    assert diffs[263] == "G"
    assert diffs[825] == "A"
    assert diffs[16311] == "C"


def test_both_back_mutation_conventions_replay():
    # rcrs: 182T on L3'4'6, then 182T! on mt-MRCA undoes it (rCRS has C).
    assert dict(haplotype("rcrs", "mt-MRCA").substitutions).get(182) is None
    # rsrs: 263A on L0, then 263G! on L0a'b'f'g, where G is the state reached.
    assert dict(haplotype("rsrs", "L0").substitutions).get(263) is None
    assert dict(haplotype("rsrs", "L0a'b'f'g").substitutions)[263] == "G"


def test_trees_agree_on_shared_backbone_haplotypes():
    for node in ("L0", "L3", "M", "N", "R", "H", "B4", "J1c2"):
        rcrs, rsrs = haplotype("rcrs", node), haplotype("rsrs", node)
        assert rcrs.substitutions == rsrs.substitutions, node
        assert rcrs.deletions == rsrs.deletions, node
