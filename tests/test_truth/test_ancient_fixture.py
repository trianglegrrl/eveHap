"""The real ancient fixture ERR1341839 (30 reads, 7.7% of the genome, about 1x).

Evidence, on both trees: 1,281 positions are seen, 1,088 of them on one read. All 22 variants
against rCRS are C>T or G>A, the changes deamination makes. The best-scoring nodes are tied,
each on one such read: H5a2a (3310T), L4b1 (10813T) and, on the rCRS tree, K1a1b1*2 (12537T,
what v0.1.1 reported; the damage filter removes that base). Their common ancestor L3'4 has
nothing observed on its own branch. Above it, L3'4'6's branch is observed at 4104 (A, not
the parent's G) and L2'3'4'6's at 10810 (T, not C), and no state is observed against
either. So the deepest supported node is L3'4'6 (TASKS.md A1). Its own branch shows 1 of 1
observed state as expected, 1.0, capped at the tied best nodes' score (0.593 on the rCRS
tree, 0.612 on the RSRS tree), times 0.3 for coverage under 10%: 0.178 and 0.183, "low"
(G9: the call printed 0.0000 before 9a56104, then 0.30 from its whole lineage).

Both supporting states are damage-like changes (G>A at 4104, C>T at 10810) on one read. With
--damage-filter the input is ancient, and such a change cannot support a branch alone when
it lies near a read end, where deamination happens. 4104A is not near one: its only read at
Q20 or more (86 bases, forward) has it 42 bases from the left end and 43 from the right, in
the read's interior, so it still supports L3'4'6 and the call stands, "low" (the tied best
nodes are H5a2a and L4b1 once the filter has removed K1a1b1*2's 12537T). Until the rule
looked at read position, this sample was NA. Read as a single-stranded library, the filter
also drops every variant T at either end of a forward read, the best node becomes rCRS
(H2a2a1) and the call backs off from it to L3'4'6 on 4104A again.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.reported import CONFIDENCE_DECIMALS

BAM = Path(__file__).parent.parent / "fixtures" / "ERR1341839.chrM.bam"
pytestmark = pytest.mark.skipif(not BAM.exists(), reason="no fixture")


def _classify(tree_type: str, *extra: str) -> dict:
    args: Sequence[str] = ["classify", str(BAM), "--tree-type", tree_type, "-q"]
    result = CliRunner().invoke(main, [*args, "--output-format", "json", *extra])
    assert result.exit_code == 0, result.output
    rows: list[dict] = json.loads(result.stdout)
    (row,) = rows
    return row


@pytest.mark.parametrize(("tree_type", "best"), [("rcrs", 16 / 27), ("rsrs", 0.6116071)])
def test_err1341839_is_l3_4_6_scored_on_its_own_branch(tree_type, best):
    row = _classify(tree_type)
    assert row["haplogroup"] == "L3'4'6"
    assert row["alternative_haplogroups"][0][1] == pytest.approx(best)
    # Reported at the step it is printed in (TASKS.md G13)
    assert row["confidence"] == round(0.3 * best, CONFIDENCE_DECIMALS)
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
def test_err1341839_with_the_damage_filter_keeps_4104a_in_its_read_interior(tree_type):
    row = _classify(tree_type, "--damage-filter")
    assert row["haplogroup"] == "L3'4'6"
    assert sorted(row["best_haplogroups"]) == ["H5a2a", "L4b1"]
    assert row["backed_off_from"] == "L3'4"
    assert row["quality"] == "low"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_err1341839_as_a_single_stranded_library_is_l3_4_6(tree_type):
    row = _classify(tree_type, "--damage-filter", "--library-type", "single-stranded")
    assert row["haplogroup"] == "L3'4'6"
    assert row["best_haplogroups"] == ["H2a2a1"]
    assert row["quality"] == "low"
