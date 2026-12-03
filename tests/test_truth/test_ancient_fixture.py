"""The real ancient fixture ERR1341839 (30 reads, 7.7% of the genome, about 1x).

Evidence, on both trees: 1,281 positions are seen, 1,088 of them on one read. All 22 variants
against rCRS are C>T or G>A, the changes deamination makes. The best-scoring nodes are tied,
each on one such read: H5a2a (3310T), L4b1 (10813T) and, on the rCRS tree, K1a1b1*2 (12537T,
what v0.1.1 reported; the damage filter removes that base). Their common ancestor L3'4 has
nothing observed on its own branch. Above it, L3'4'6's branch is observed at 4104 (A, not
the parent's G) and L2'3'4'6's at 10810 (T, not C), and no state is observed against
either. So the deepest supported node is L3'4'6 (TASKS.md A1), and its lineage shows 2 of
2 observed states as expected: score 1.0, times 0.3 for coverage under 10%, 0.30 "low"
(G9: the call used to print 0.0000).

Both supporting states are damage-like changes (G>A at 4104, C>T at 10810) on one read. With
--damage-filter the input is ancient, so they cannot support a branch alone, and nothing
else on the path can: NA.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Sequence

import pytest
from click.testing import CliRunner

from evehap.cli import main

BAM = Path(__file__).parent.parent / "fixtures" / "ERR1341839.chrM.bam"
pytestmark = pytest.mark.skipif(not BAM.exists(), reason="no fixture")


def _classify(tree_type: str, *extra: str) -> dict:
    args: Sequence[str] = ["classify", str(BAM), "--tree-type", tree_type, "-q"]
    result = CliRunner().invoke(main, [*args, "--output-format", "json", *extra])
    assert result.exit_code == 0, result.output
    (row,) = json.loads(result.stdout)
    return row


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_err1341839_is_l3_4_6_scored_on_its_own_lineage(tree_type):
    row = _classify(tree_type)
    assert row["haplogroup"] == "L3'4'6"
    assert row["confidence"] == pytest.approx(0.3)
    assert row["quality"] == "low"
    assert "BACKED_OFF" in row["warnings"]


@pytest.mark.parametrize(
    ("tree_type", "tied"),
    [("rcrs", ["H5a2a", "L4b1", "K1a1b1*2"]), ("rsrs", ["L4b1", "H5a2a"])],
)
def test_err1341839_names_every_tied_node_and_where_the_back_off_started(tree_type, tied):
    row = _classify(tree_type)
    assert sorted(row["best_haplogroups"]) == sorted(tied)
    assert row["backed_off_from"] == "L3'4"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_err1341839_with_the_damage_filter_is_not_called(tree_type):
    row = _classify(tree_type, "--damage-filter")
    assert row["haplogroup"] == "NA"
    assert "NO_SUPPORTED_NODE" in row["warnings"]
