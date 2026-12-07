"""Reference-only and other samples at partial coverage (reviewer finding on b9115c5).

The rCRS haplogroup (H2a2a1) is scored on the tree's informative states the sample covers,
as every other node is scored on its covered expected states, and the back-off and
evidence floor of TASKS.md A1 apply to it as to any node. So a correct rCRS call at 90%
coverage is "high", and at no coverage is a call a wrong branch or a descendant.
"""

from __future__ import annotations

import random
from pathlib import Path

import pysam
import pytest

from tests.truth.bam_writer import write_bam
from tests.truth.cli import classify
from tests.truth.floors import placements
from tests.truth.haplotype import all_haplotypes
from tests.truth.tree import load_tree

NODES = ("H2a2a1", "J1c2", "U5a1", "L3e1")
#: Percent of the genome kept, in random 300-bp blocks
PERCENTS = (2, 10, 25, 50, 90)
BLOCK = 300
BLOCKS = 16569 // BLOCK + 1
#: Regression floors, not targets (tests/truth/floors.py): of the five coverages, at least
#: two calls exact (50% and 90% were exact for every node) and four made; the mean levels
#: above the truth over ancestor calls at most this, measured on ac015b1 and again after
#: the G9/A1 review fixes (unchanged) plus 0.5: rcrs 8.7, 3.5, 6.5, 4.0 and rsrs 7.0, 5.0,
#: 2.0, 3.5 for the nodes in NODES' order. With two states required below an unobserved
#: branch in read input (TASKS.md A25), 90% is still exact for every node and 50% for six
#: of eight; at least one exact and three made; levels rcrs 11.7, 9.5, 4.0, 4.0 and rsrs
#: 5.7, 8.0, 4.0, 6.0, floors 0.5 above
MIN_EXACT = 1
MIN_CALLED = 3
MAX_LEVELS = {
    ("rcrs", "H2a2a1"): 12.2,
    ("rcrs", "J1c2"): 10.0,
    ("rcrs", "U5a1"): 4.5,
    ("rcrs", "L3e1"): 4.5,
    ("rsrs", "H2a2a1"): 6.2,
    ("rsrs", "J1c2"): 8.5,
    ("rsrs", "U5a1"): 4.5,
    ("rsrs", "L3e1"): 6.5,
}


def _partial_bam(directory: Path, tree_type: str, node: str, percent: int) -> Path:
    """A depth-1 BAM of ``node`` keeping the reads that lie in the kept blocks."""
    full = write_bam(directory / f"{node}.full.bam", all_haplotypes(tree_type)[node], depth=1)
    rng = random.Random(f"{tree_type}-{node}-{percent}")
    keep = set(rng.sample(range(BLOCKS), max(1, round(BLOCKS * percent / 100))))
    path = directory / f"{node}-{percent}.bam"
    with pysam.AlignmentFile(str(full)) as source:
        with pysam.AlignmentFile(str(path), "wb", template=source) as out:
            for read in source:
                end = read.reference_end
                if end and read.reference_start // BLOCK in keep and (end - 1) // BLOCK in keep:
                    out.write(read)
    pysam.index(str(path))
    return path


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("node", NODES)
def test_partial_coverage_calls_the_truth_or_an_ancestor(tmp_path, tree_type, node):
    paths = [_partial_bam(tmp_path, tree_type, node, percent) for percent in PERCENTS]
    rows = classify(paths, tree_type).rows
    allowed = load_tree(tree_type).phylogenetic_ancestors_or_self(node)
    wrong = {
        percent: (row.haplogroup, row.quality)
        for percent, row in zip(PERCENTS, rows, strict=True)
        if row.haplogroup != "NA" and row.haplogroup not in allowed
    }
    assert wrong == {}
    calls = {str(percent): row.haplogroup for percent, row in zip(PERCENTS, rows, strict=True)}
    found = placements(tree_type, {str(percent): node for percent in PERCENTS}, calls)
    assert found.exact >= MIN_EXACT, calls
    assert found.called >= MIN_CALLED, calls
    assert found.mean_levels_above <= MAX_LEVELS[(tree_type, node)], calls


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_rcrs_at_90_percent_is_a_high_h2a2a1(tmp_path, tree_type):
    row = classify([_partial_bam(tmp_path, tree_type, "H2a2a1", 90)], tree_type).rows[0]
    assert (row.haplogroup, row.quality) == ("H2a2a1", "high"), row


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_rcrs_at_2_percent_is_not_a_confident_call(tmp_path, tree_type):
    row = classify([_partial_bam(tmp_path, tree_type, "H2a2a1", 2)], tree_type).rows[0]
    assert row.haplogroup == "NA" or row.quality == "low", row
