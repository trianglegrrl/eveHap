"""The mitoLeaf JSON tree is read in its own notation and replayed from rCRS (TASKS.md A9).

The old JSON parser dropped 1,484 of the tree's 18,114 polys (every ``A263`` reversion,
every ``8281-`` deletion, IUPAC codes), read ``-5899.1`` as position -5899 and ``315.1c``
as an insertion of ``1c``, read ``522-523d`` as its first position only, and expected the
union of a path's forward mutations: rCRS was called M39 and truth H, HV and R0 L3y.

The fixture is a fragment of the published tree (``tests/fixtures/mitoleaf/README.md``).
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import BUNDLED_REFERENCE, main
from evehap.core.classifier import Classifier
from evehap.core.mitoleaf_polys import parse_mitoleaf_poly
from evehap.core.phylotree import Phylotree
from evehap.core.polys import (
    DELETION,
    EITHER,
    INSERTION,
    SUBSTITUTION,
    UNSCORED_INSERTION,
    UNSCORED_IUPAC,
    UNSCORED_POSITION,
    UnrecognisedPolyError,
)
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta, write_hsd

FRAGMENT = Path(__file__).resolve().parents[1] / "fixtures" / "mitoleaf" / "tree-fragment.json"


@pytest.fixture(scope="module")
def tree() -> Phylotree:
    return Phylotree.load(str(FRAGMENT))


def _expected(tree: Phylotree, name: str) -> set[str]:
    return {m.canonical for m in tree.expected_mutations(tree.nodes[name]) if m.is_scored}


def _tokens(node: dict) -> list[str]:
    tokens: list[str] = node["HG"].split()
    return tokens + [t for child in node["children"] for t in _tokens(child)]


@pytest.mark.parametrize(
    ("text", "kind", "position", "derived"),
    [
        ("73G", SUBSTITUTION, 73, "G"),
        ("A263", SUBSTITUTION, 263, "A"),
        ("8281-", DELETION, 8281, "-"),
        ("573.1C", INSERTION, 573, "C"),
        ("-5899.1", INSERTION, 5899, ""),
        # either state since TASKS.md A43 (tests/test_core/test_motif_ambiguity.py)
        ("16519Y", EITHER, 16519, "Y"),
        ("315.1c", UNSCORED_INSERTION, 315, "C"),
        ("16193c", EITHER, 16193, "c"),
        ("16519N", UNSCORED_IUPAC, 16519, "N"),
        ("16193ct", UNSCORED_POSITION, 16193, "CT"),
        ("522-523d", DELETION, 522, "-"),
        ("152C!", SUBSTITUTION, 152, "C"),
    ],
)
def test_each_notation_parses(text, kind, position, derived):
    mutation = parse_mitoleaf_poly(text)
    assert mutation.kind == kind
    assert mutation.position == position
    assert mutation.derived == derived
    assert mutation.notation == text


def test_a_range_deletion_reads_its_whole_range():
    assert parse_mitoleaf_poly("522-523d").end == 523


def test_an_unknown_notation_is_refused():
    with pytest.raises(UnrecognisedPolyError, match="7x7"):
        parse_mitoleaf_poly("7x7")


def test_every_poly_of_the_fragment_is_kept(tree):
    top = json.loads(FRAGMENT.read_text())
    kept = [m for node in tree.nodes.values() for m in node.defining_mutations]
    assert len(kept) == len(_tokens(top))
    assert all(m.position > 0 for m in kept)


def test_rcrs_replays_to_no_difference(tree):
    """But the either states of the top node, each of which contains the rCRS's base
    (TASKS.md A43: they were unscored, and so left out of ``_expected``, before)."""
    assert _expected(tree, "H2a2a1") == {"16181M", "16182M", "16183M", "16519Y"}


def test_a_reversion_returns_to_the_rcrs_base(tree):
    """mt-MRCA has 263G; L0's ``A263`` returns it to rCRS's A."""
    assert "263G" in _expected(tree, "mt-MRCA")
    assert not any(s.startswith("263") for s in _expected(tree, "L0"))


def test_a_deletion_run_written_a_position_at_a_time_is_whole(tree):
    deleted = {s for s in _expected(tree, "K1a11") if s.endswith("d")}
    assert len(deleted) == 9


def test_a_lost_insertion_is_removed(tree):
    assert "5899.1C" in _expected(tree, "L3x")
    assert not any(s.startswith("5899.") for s in _expected(tree, "L3x1a1"))


def test_a_range_deletion_in_a_json_tree_deletes_the_range(tmp_path):
    path = tmp_path / "t.json"
    path.write_text(json.dumps({"name": "X", "HG": "522-523d"}))
    with pytest.warns(UserWarning, match="H2a2a1"):
        tree = Phylotree.load(str(path))
    # Both bases, moved to their 3'-most placement in the CA repeat as every deletion is
    assert _expected(tree, "X") == {"523d", "524d"}


@pytest.mark.parametrize("node", ["H2a2a1", "H", "HV", "R0", "L0", "H15", "B4d1'2'3"])
def test_truth_sequences_are_called_on_the_mitoleaf_tree(tree, node, tmp_path):
    """Each sequence is the PhyloTree truth (the bundled rCRS tree, read by the test's own
    parser), whose substitutions these nodes share in both trees; read as a FASTA."""
    truth = haplotype("rcrs", node)
    assert truth.is_resolved
    substitutions = {s for s in _expected(tree, node) if s[-1] in "ACGT" and "." not in s}
    assert substitutions == {f"{pos}{base}" for pos, base in truth.substitutions}
    fasta = write_fasta(tmp_path / "s.fasta", [("s", truth.sequence())])
    profile = FASTAAdapter(str(BUNDLED_REFERENCE)).extract_profile(str(fasta))
    result = Classifier(tree, reference=rcrs_sequence()).classify(profile)
    assert result.haplogroup == node


def test_the_cli_reads_a_mitoleaf_tree_with_its_own_weights(tmp_path):
    fasta = write_fasta(tmp_path / "h.fasta", [("s", haplotype("rcrs", "HV").sequence())])
    for extra in ([], ["--tree-type", "mitoleaf"]):
        result = CliRunner().invoke(
            main,
            ["classify", str(fasta), "--tree", str(FRAGMENT), "--output-format", "json", *extra],
        )
        assert result.exit_code == 0, result.output
        assert json.loads(result.stdout)[0]["haplogroup"] == "HV"
        assert "(a mitoLeaf tree, weighted by its own branch counts; " in result.stderr


def test_tree_type_mitoleaf_without_a_tree_file_looks_in_the_data_directory(tmp_path):
    """It was a usage error (exit 2) until a downloaded tree could be found by name
    (TASKS.md H11): now the pinned tree is looked for, and its absence exits 3."""
    hsd = write_hsd(tmp_path / "s.hsd", [("s1", haplotype("rcrs", "H1"))])
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q", "--tree-type", "mitoleaf"])
    assert result.exit_code == 3
    assert "no mitoLeaf tree in the data directory" in result.output


def _unscored(tree: Phylotree) -> int:
    return sum(not m.is_scored for node in tree.nodes.values() for m in node.defining_mutations)


def test_info_reads_a_json_tree_and_counts_its_unscored_polys(tree):
    result = CliRunner().invoke(main, ["info", str(FRAGMENT)])
    assert result.exit_code == 0, result.output
    assert "Format: mitoLeaf JSON" in result.output
    assert tree.unscored_poly_count() == _unscored(tree) > 0
    assert f"Unscored polys: {_unscored(tree)}" in result.output


def test_info_counts_an_xml_tree_s_unscored_polys_too():
    result = CliRunner().invoke(
        main, ["info", str(BUNDLED_REFERENCE.parent.parent / "phylotree" / "tree-rcrs.xml")]
    )
    assert result.exit_code == 0, result.output
    assert "Unscored polys: " in result.output


def test_classify_says_how_many_polys_of_the_tree_are_unscored(tree, tmp_path):
    fasta = write_fasta(tmp_path / "h.fasta", [("s", haplotype("rcrs", "HV").sequence())])
    result = CliRunner().invoke(main, ["classify", str(fasta), "--tree", str(FRAGMENT)])
    assert result.exit_code == 0, result.output
    assert f"(56 haplogroups, {_unscored(tree)} polys unscored)" in result.stderr


@pytest.mark.parametrize(
    ("tree_type", "suffix", "phrase"),
    [
        ("mitoleaf", ".xml", "--tree-type mitoleaf reads a mitoLeaf JSON tree"),
        ("rcrs", ".json", "--tree-type rcrs reads a PhyloTree XML tree"),
        ("rsrs", ".json", "--tree-type rsrs reads a PhyloTree XML tree"),
    ],
)
def test_a_tree_file_of_the_other_kind_than_tree_type_is_refused(
    tmp_path, tree_type, suffix, phrase
):
    tree = tmp_path / f"t{suffix}"
    tree.write_bytes(FRAGMENT.read_bytes() if suffix == ".json" else b"<phylotree/>")
    hsd = write_hsd(tmp_path / "s.hsd", [("s1", haplotype("rcrs", "H1"))])
    result = CliRunner().invoke(
        main, ["classify", str(hsd), "-q", "--tree-type", tree_type, "--tree", str(tree)]
    )
    assert result.exit_code == 2, result.output
    assert phrase in result.output


def test_a_mitoleaf_tree_leaves_haplogrep_s_hotspots_out_as_the_xml_trees_do(tree):
    from evehap.core.hotspots import HAPLOGREP_HOTSPOTS

    assert tree.hotspot_polys == HAPLOGREP_HOTSPOTS


def _json_tree(tmp_path, top: dict) -> Phylotree:
    path = tmp_path / "t.json"
    path.write_text(json.dumps(top))
    with pytest.warns(UserWarning, match="H2a2a1"):
        return Phylotree.load(str(path))


def _lost(tree: Phylotree, name: str):
    (mutation,) = [m for m in tree.nodes[name].defining_mutations if m.notation == "-100.1"]
    return mutation


def test_a_lost_insertion_matches_one_earlier_on_its_own_node(tmp_path):
    tree = _json_tree(tmp_path, {"name": "X", "HG": "100.1A -100.1"})
    assert _lost(tree, "X").kind == INSERTION
    assert _lost(tree, "X").derived == "A"
    assert not any(s.startswith("100.") for s in _expected(tree, "X"))


def test_a_slot_already_lost_is_not_lost_again(tmp_path):
    top = {
        "name": "X",
        "HG": "100.1A",
        "children": [{"name": "Y", "HG": "-100.1", "children": [{"name": "Z", "HG": "-100.1"}]}],
    }
    tree = _json_tree(tmp_path, top)
    assert _lost(tree, "Y").kind == INSERTION
    assert _lost(tree, "Z").kind == UNSCORED_INSERTION


def test_a_loss_with_nothing_to_lose_is_counted_unscored(tmp_path):
    tree = _json_tree(tmp_path, {"name": "X", "HG": "73G -100.1"})
    assert _lost(tree, "X").kind == UNSCORED_INSERTION
    assert tree.unscored_poly_count() == 1
