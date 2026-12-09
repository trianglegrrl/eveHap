"""``--root rcrs|rsrs`` states the root of a --tree file, in place of inferring it
(TASKS.md E8). Without it, a tree whose root cannot be inferred exits 3 naming the file
and the option."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from tests.subtrees import write_subtree

RCRS_FASTA = str(Path(__file__).parent.parent / "evehap" / "data" / "reference" / "rCRS.fasta")
BUNDLED = Path(__file__).parent.parent / "evehap" / "data" / "phylotree"


def _classify(*args: str):
    return CliRunner().invoke(main, ["classify", RCRS_FASTA, "-q", *args])


def _root_line(path: Path, *args: str) -> str:
    result = CliRunner().invoke(main, ["info", str(path), *args])
    assert result.exit_code == 0, result.stderr
    return next(line for line in result.output.splitlines() if line.startswith("Root:"))


@pytest.mark.parametrize(("source", "root"), [("rsrs", "RSRS"), ("rcrs", "rCRS")])
def test_info_reads_a_tree_from_the_root_given(tmp_path, source, root):
    tree = write_subtree(source, "K1a4c1", tmp_path / "sub.xml")
    assert _root_line(tree, "--root", source) == f"Root: {root}"


def test_classify_loads_a_tree_from_the_root_given(tmp_path):
    tree = write_subtree("rcrs", "P", tmp_path / "sub.xml")
    result = _classify("--tree", str(tree), "--root", "rcrs")
    assert result.exit_code == 0, result.stderr


def test_a_tree_whose_root_cannot_be_inferred_exits_3_naming_the_option(tmp_path):
    tree = write_subtree("rcrs", "P", tmp_path / "sub.xml")
    result = _classify("--tree", str(tree))
    assert result.exit_code == 3, result.stderr
    (line,) = result.stderr.splitlines()
    assert str(tree) in line
    assert "pass --root rcrs or --root rsrs" in line


def test_info_names_the_option_when_the_root_cannot_be_inferred(tmp_path):
    tree = write_subtree("rcrs", "P", tmp_path / "sub.xml")
    result = CliRunner().invoke(main, ["info", str(tree)])
    assert result.exit_code == 1, result.stderr
    assert "pass --root rcrs or --root rsrs" in result.stderr


def test_the_root_given_is_recorded_in_the_provenance(tmp_path):
    tree = write_subtree("rcrs", "P", tmp_path / "sub.xml")
    result = _classify("--tree", str(tree), "--root", "rcrs", "--output-format", "json")
    assert result.exit_code == 0, result.stderr
    (row,) = json.loads(result.stdout)
    assert "root=rcrs" in row["provenance"]["options"].split(";")


@pytest.mark.parametrize(
    ("args", "said"),
    [
        (["--root", "rsrs"], "give --tree"),
        (["--tree-type", "mitoleaf", "--tree", "tree.json", "--root", "rcrs"], "mitoLeaf is rCRS"),
    ],
    ids=["no --tree", "mitoleaf"],
)
def test_root_without_an_xml_tree_is_a_usage_error(args, said):
    result = _classify(*args)
    assert result.exit_code == 2, result.stderr
    assert said in result.stderr


def test_info_refuses_root_for_a_file_that_is_not_an_xml_tree():
    result = CliRunner().invoke(main, ["info", RCRS_FASTA, "--root", "rcrs"])
    assert result.exit_code == 2, result.stderr
    assert "a PhyloTree XML tree" in result.stderr


@pytest.mark.parametrize(("source", "stated"), [("rsrs", "rcrs"), ("rcrs", "rsrs")])
def test_a_root_the_tree_contradicts_exits_3(source, stated):
    tree = BUNDLED / f"tree-{source}.xml"
    result = _classify("--tree", str(tree), "--root", stated)
    assert result.exit_code == 3, result.stderr
    (line,) = result.stderr.splitlines()
    assert f"does not fit --root {stated}: give --root {source} or leave --root out" in line


def test_info_refuses_a_root_the_tree_contradicts():
    result = CliRunner().invoke(main, ["info", str(BUNDLED / "tree-rsrs.xml"), "--root", "rcrs"])
    assert result.exit_code == 1, result.stderr
    assert "does not fit --root rcrs" in result.stderr


def test_a_root_that_fails_the_rcrs_haplogroup_check_says_so(tmp_path):
    """H2a2a1 replays to the root itself: rCRS, never RSRS. Too little evidence to infer
    from, so the stated root is tried and fails that check."""
    tree = tmp_path / "h2.xml"
    tree.write_text(
        '<phylotree><haplogroup name="H2a2a1"><haplogroup name="X">'
        "<details><poly>73G</poly></details></haplogroup></haplogroup></phylotree>"
    )
    result = _classify("--tree", str(tree), "--root", "rsrs")
    assert result.exit_code == 3, result.stderr
    assert "does not fit --root rsrs: give --root rcrs or leave --root out" in result.stderr
    assert "a tree must be" not in result.stderr
