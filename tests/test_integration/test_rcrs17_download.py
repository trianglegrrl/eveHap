"""``--tree-type rcrs17`` on the real PhyloTree Build 17 rCRS tree (TASKS.md E6).

Needs the network: ``evehap download`` fetches the pinned tree and weights from
genepi/phylotree-rcrs-17 and refuses anything but the recorded sha256.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main

pytestmark = pytest.mark.integration

RCRS_FASTA = Path(__file__).parents[2] / "evehap" / "data" / "reference" / "rCRS.fasta"


@pytest.fixture(scope="module")
def downloaded(tmp_path_factory: pytest.TempPathFactory) -> Path:
    outdir = tmp_path_factory.mktemp("rcrs17")
    result = CliRunner().invoke(
        main,
        [
            "download",
            "--outdir",
            str(outdir),
            "--resource",
            "phylotree17-rcrs-tree",
            "--resource",
            "phylotree17-rcrs-weights",
        ],
    )
    if result.exit_code != 0:
        pytest.skip(f"download failed (network?): {result.output}")
    return outdir


def test_the_rcrs_is_h2a2a1_on_the_build_17_rcrs_tree(downloaded: Path) -> None:
    """rCRS is H2a2a1 on every rCRS-rooted PhyloTree (van Oven and Kayser 2009)."""
    tree = downloaded / "phylotree17_rcrs_tree.xml"
    result = CliRunner().invoke(
        main,
        ["classify", str(RCRS_FASTA), "--tree-type", "rcrs17", "--tree", str(tree)]
        + ["--output-format", "json", "-q"],
    )
    assert result.exit_code == 0, result.output
    assert json.loads(result.stdout)[0]["haplogroup"] == "H2a2a1"
