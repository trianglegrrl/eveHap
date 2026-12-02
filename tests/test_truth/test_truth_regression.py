"""K1 / C4: error-free samples built from the bundled trees are called exactly, through the CLI.

For each tree, the named backbone nodes plus a seeded random sample of nodes whose whole path is
substitutions only (see ``tests.truth.selection.is_simple_node``) are written as an indexed VCF,
a FASTA and a 10x BAM. Cases that are wrong today because of a known defect are listed in
``KNOWN_WRONG`` and asserted as expected failures in ``test_known_defects_regression.py``.
"""

from __future__ import annotations

import pytest

from tests.truth.selection import FORMATS, KNOWN_WRONG, regression_nodes
from tests.truth.tree import TREE_TYPES

CASES = [
    pytest.param(tree_type, fmt, node, id=f"{tree_type}-{fmt}-{node}")
    for tree_type in TREE_TYPES
    for fmt in FORMATS
    for node in regression_nodes(tree_type)
    if (tree_type, fmt, node) not in KNOWN_WRONG
]


@pytest.mark.parametrize(("tree_type", "fmt", "node"), CASES)
def test_truth_node_is_recovered_exactly(regression_calls, tree_type, fmt, node):
    row = regression_calls(tree_type, fmt)[node]
    assert row is not None, f"no output row for {node}"
    assert row.haplogroup == node, f"{fmt} of {node} on {tree_type} called {row}"


def test_regression_sample_is_the_documented_size():
    for tree_type in TREE_TYPES:
        nodes = regression_nodes(tree_type)
        assert len(nodes) == len(set(nodes)) == 41
