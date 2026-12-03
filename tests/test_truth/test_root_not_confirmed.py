"""An unconfirmed root is NA in every output format, beside a confirmed one (TASKS.md A26).

The RSRS sequence is the root on both trees. With L0's defining sites masked nothing shows
the sample is not in L0, so the root is not positively supported: NA with
NO_SUPPORTED_NODE. The JSON names where the back-off started (``backed_off_from``) and
where it stopped (``backed_off_to``, the root); TSV columns are unchanged.
"""

from __future__ import annotations

import json

import pytest

from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import write_fasta

ROOTS = {"rcrs": "mt-MRCA", "rsrs": "mtMRCA"}
#: L0's own branch: the sites it changes from the root (9 added, 263G dropped)
L0_SITES = (263, 1048, 3516, 5442, 6185, 9042, 9347, 10589, 12007, 12720)


def _inputs(tmp_path, tree_type):
    sequence = all_haplotypes(tree_type)[ROOTS[tree_type]].sequence()
    masked = "".join("N" if i + 1 in L0_SITES else b for i, b in enumerate(sequence))
    return [
        write_fasta(tmp_path / "full.fasta", [("full", sequence)]),
        write_fasta(tmp_path / "masked.fasta", [("masked", masked)]),
    ]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_json(tmp_path, tree_type):
    run = classify(_inputs(tmp_path, tree_type), tree_type, ["--output-format", "json"])
    full, masked = json.loads(run.stdout)
    root = ROOTS[tree_type]
    assert (full["haplogroup"], full["backed_off_to"]) == (root, None)
    assert masked["haplogroup"] == "NA"
    assert masked["warnings"] == ["NO_SUPPORTED_NODE"]
    assert masked["backed_off_to"] == root
    assert masked["backed_off_from"] is not None
    assert masked["best_haplogroups"]
    assert masked["confidence"] == 0.0


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_tsv_and_text(tmp_path, tree_type):
    inputs = _inputs(tmp_path, tree_type)
    rows = classify(inputs, tree_type).rows
    assert [row.haplogroup for row in rows] == [ROOTS[tree_type], "NA"]
    assert "NO_SUPPORTED_NODE" in rows[1].warnings
    text = classify(inputs, tree_type, ["--output-format", "text"]).stdout
    assert f"Back-off stopped at: {ROOTS[tree_type]} (not confirmed)" in text
