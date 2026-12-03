"""An HSD line with no range: a deletion is moved to the tree's placement unless a variant
listed on the line is in the way (TASKS.md A24, owner decision of 2026-12-03).

Reporting a deletion means that stretch was sequenced, so the unlisted positions of the
repeat it sits in are taken as reference for its placement. A left-aligned
``8272-8280d`` (as a normalising caller writes it) is then PhyloTree's ``8281-8289d``,
which defines B4.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import hsd_tokens

NODE = "B4"
TREE_DELETION = tuple(range(8281, 8290))
LEFT_ALIGNED = "8272-8280d"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_left_aligned_deletion_without_a_range_reaches_b4(tmp_path: Path, tree_type: str) -> None:
    hap = all_haplotypes(tree_type)[NODE]
    assert hap.deletions == TREE_DELETION
    tokens = [t for t in hsd_tokens(hap) if not t.endswith("d")] + [LEFT_ALIGNED]
    path = tmp_path / "b4.hsd"
    path.write_text("\t".join(["b4", "?", "?", *tokens]) + "\n")
    run = classify([path], tree_type)
    assert run.exit_code == 0, run.stderr
    assert run.by_sample()["b4"].haplogroup == NODE
