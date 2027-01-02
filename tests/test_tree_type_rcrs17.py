"""``--tree-type rcrs17``: PhyloTree Build 17 on rCRS, bundled (TASKS.md E6).

The tree is genepi/phylotree-rcrs-17 at release 17.3, the tree Haplogrep 3 calls
``phylotree-rcrs``. The owner decided on 2026-12-10 that it ships in the package like rcrs and
rsrs, so it works offline with no ``--tree``.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap import downloads
from evehap.cli import main
from evehap.core.weights import BUNDLED_PHYLOTREE_DIR

RCRS_FASTA = Path(__file__).parents[1] / "evehap" / "data" / "reference" / "rCRS.fasta"
#: genepi/phylotree-rcrs-17 src/tree.xml and src/weights.txt at 4fc8e79 (release 17.3), the
#: files Haplogrep 3.3.2 installs as phylotree-rcrs@17.3
TREE_SHA256 = "5490d3756503654001d07ed3a733bcfa8ee9ee225c50cd07c8c4260d239d85b1"
WEIGHTS_SHA256 = "d0962699365c7fe6f0b41f7c1793513fa950597c971c859beeb7dc0e3f8ab92a"


def _classify(*args: str) -> Result:
    command = ["classify", str(RCRS_FASTA), "--output-format", "json", "-q", *args]
    return CliRunner().invoke(main, command)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_the_choice_is_offered() -> None:
    help_text = CliRunner().invoke(main, ["classify", "--help"]).output
    assert "rcrs17" in help_text


def test_the_bundled_tree_is_the_pinned_one() -> None:
    assert _sha256(BUNDLED_PHYLOTREE_DIR / "tree-rcrs17.xml") == TREE_SHA256


def test_the_bundled_weights_are_the_pinned_ones() -> None:
    assert _sha256(BUNDLED_PHYLOTREE_DIR / "weights-rcrs17.txt") == WEIGHTS_SHA256


def test_the_rcrs_is_h2a2a1_without_tree() -> None:
    """rCRS is H2a2a1 on every rCRS-rooted PhyloTree (van Oven and Kayser 2009)."""
    result = _classify("--tree-type", "rcrs17")
    assert result.exit_code == 0, result.output
    assert json.loads(result.stdout)[0]["haplogroup"] == "H2a2a1"


def test_the_row_records_the_tree_and_its_weights() -> None:
    row = json.loads(_classify("--tree-type", "rcrs17").stdout)[0]
    assert (row["tree"], row["provenance"]["tree_sha256"]) == ("rcrs17", TREE_SHA256)
    assert row["provenance"]["weights_sha256"] == WEIGHTS_SHA256


@pytest.mark.parametrize("name", ["phylotree17-rcrs-tree", "phylotree17-rcrs-weights"])
def test_it_is_not_downloaded(name: str) -> None:
    assert name not in downloads.DOWNLOAD_RESOURCES


def test_version_lists_it() -> None:
    output = CliRunner().invoke(main, ["version"]).output
    assert "--tree-type rcrs17  (tree-rcrs17.xml, " in output


def test_the_existing_types_are_unchanged_by_it() -> None:
    """rcrs and rsrs still read the bundled trees and their own weights (the rsrs tree's
    own is the file made from Haplogrep's, TASKS.md A44)."""
    own = (("rcrs", "weights-rcrs.txt"), ("rsrs", "weights-rsrs-branch-counts.txt"))
    for tree_type, weights in own:
        row = json.loads(_classify("--tree-type", tree_type).stdout)[0]
        expected = _sha256(BUNDLED_PHYLOTREE_DIR / weights)
        assert row["provenance"]["weights_sha256"] == expected, tree_type


#: What classify says when --tree is the Build 17 rCRS tree under another --tree-type
NOT_RCRS17 = (
    "this is the PhyloTree Build 17 rCRS tree; give --tree-type rcrs17 to score it with its own "
    "weights"
)


@pytest.fixture
def copy_of_rcrs17(tmp_path: Path) -> Path:
    path = tmp_path / "build17.xml"
    path.write_bytes((BUNDLED_PHYLOTREE_DIR / "tree-rcrs17.xml").read_bytes())
    return path


def _classify_stderr(*args: str) -> Result:
    command = ["classify", str(RCRS_FASTA), "--output-format", "json", *args]
    return CliRunner().invoke(main, command)


def test_the_build_17_tree_under_another_type_is_warned_of(copy_of_rcrs17: Path) -> None:
    result = _classify_stderr("--tree", str(copy_of_rcrs17))
    assert NOT_RCRS17 in result.stderr


def test_the_warning_leaves_the_exit_code_at_0(copy_of_rcrs17: Path) -> None:
    result = _classify_stderr("--tree", str(copy_of_rcrs17))
    assert result.exit_code == 0, result.output


def test_the_build_17_tree_with_its_own_type_is_not_warned_of(copy_of_rcrs17: Path) -> None:
    result = _classify_stderr("--tree-type", "rcrs17", "--tree", str(copy_of_rcrs17))
    assert NOT_RCRS17 not in result.stderr


def test_another_tree_is_not_warned_of() -> None:
    tree = BUNDLED_PHYLOTREE_DIR / "tree-rcrs.xml"
    result = _classify_stderr("--tree", str(tree))
    assert NOT_RCRS17 not in result.stderr


def test_a_same_size_tree_one_byte_different_is_not_warned_of(tmp_path: Path) -> None:
    data = bytearray((BUNDLED_PHYLOTREE_DIR / "tree-rcrs17.xml").read_bytes())
    # The last byte is the file's final newline; a space keeps it valid XML and the same size
    data[-1:] = b" "
    path = tmp_path / "almost.xml"
    path.write_bytes(bytes(data))
    result = _classify_stderr("--tree", str(path))
    assert NOT_RCRS17 not in result.stderr
