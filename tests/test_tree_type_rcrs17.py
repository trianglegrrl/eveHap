"""``--tree-type rcrs17``: PhyloTree Build 17 on rCRS, downloaded (TASKS.md E6).

The tree is genepi/phylotree-rcrs-17, the tree Haplogrep 3 calls ``phylotree-rcrs``. It is
not bundled: ``evehap download`` fetches the tree and its weights, pinned by sha256, and
``classify --tree-type rcrs17 --tree FILE`` reads the tree with the weights file
downloaded beside it.
"""

from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap import downloads
from evehap.cli import BUNDLED_TREE_RCRS, main
from evehap.core.weights import BUNDLED_PHYLOTREE_DIR

RCRS_FASTA = Path(__file__).parents[1] / "evehap" / "data" / "reference" / "rCRS.fasta"
TREE_FILE = downloads.DOWNLOAD_RESOURCES["phylotree17-rcrs-tree"]["filename"]
WEIGHTS_FILE = downloads.DOWNLOAD_RESOURCES["phylotree17-rcrs-weights"]["filename"]


def _classify(*args: str) -> Result:
    command = ["classify", str(RCRS_FASTA), "--output-format", "json", "-q", *args]
    return CliRunner().invoke(main, command)


@pytest.fixture
def stand_in(tmp_path: Path) -> Path:
    """A directory as ``evehap download`` leaves it, holding the bundled rCRS tree under the
    Build 17 names (the test needs a tree, not that one) and a weights file of its own."""
    shutil.copy(BUNDLED_TREE_RCRS, tmp_path / TREE_FILE)
    weights = (BUNDLED_PHYLOTREE_DIR / "weights-rcrs.txt").read_text()
    (tmp_path / WEIGHTS_FILE).write_text(weights.replace("\t1.0\t", "\t1.5\t", 1))
    return tmp_path


def test_the_choice_is_offered() -> None:
    help_text = CliRunner().invoke(main, ["classify", "--help"]).output
    assert "rcrs17" in help_text


def test_without_tree_it_says_how_to_download_it() -> None:
    result = _classify("--tree-type", "rcrs17")
    assert result.exit_code == 2, result.output
    assert "evehap download" in result.output
    assert "phylotree17-rcrs-tree" in result.output


def test_it_reads_the_weights_beside_the_tree(stand_in: Path) -> None:
    tree = stand_in / TREE_FILE
    result = _classify("--tree-type", "rcrs17", "--tree", str(tree))
    assert result.exit_code == 0, result.output
    row = json.loads(result.stdout)[0]
    weights_sha256 = hashlib.sha256((stand_in / WEIGHTS_FILE).read_bytes()).hexdigest()
    assert row["provenance"]["weights_sha256"] == weights_sha256


def test_the_row_names_the_tree_file(stand_in: Path) -> None:
    tree = stand_in / TREE_FILE
    row = json.loads(_classify("--tree-type", "rcrs17", "--tree", str(tree)).stdout)[0]
    assert row["tree"] == str(tree)


def test_missing_weights_exit_3_naming_the_resource(stand_in: Path) -> None:
    (stand_in / WEIGHTS_FILE).unlink()
    result = _classify("--tree-type", "rcrs17", "--tree", str(stand_in / TREE_FILE))
    assert result.exit_code == 3, result.output
    assert "phylotree17-rcrs-weights" in result.output


def test_a_tree_that_is_not_the_pinned_one_is_warned_of(stand_in: Path) -> None:
    result = CliRunner().invoke(
        main,
        ["classify", str(RCRS_FASTA), "--tree-type", "rcrs17", "--tree", str(stand_in / TREE_FILE)],
    )
    assert "is not the pinned PhyloTree Build 17 rCRS tree" in result.output


def test_the_existing_types_are_unchanged_by_it() -> None:
    """rcrs and rsrs still read the bundled trees and their own weights."""
    for tree_type, weights in (("rcrs", "weights-rcrs.txt"), ("rsrs", "weights-rsrs.txt")):
        row = json.loads(_classify("--tree-type", tree_type).stdout)[0]
        expected = hashlib.sha256((BUNDLED_PHYLOTREE_DIR / weights).read_bytes()).hexdigest()
        assert row["provenance"]["weights_sha256"] == expected, tree_type


def test_download_prints_the_rcrs17_command(
    stand_in: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    downloads._print_summary(stand_in)
    printed = capsys.readouterr().out
    assert f"--tree-type rcrs17 --tree {stand_in / TREE_FILE}" in printed
