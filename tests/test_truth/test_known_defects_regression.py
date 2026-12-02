"""Regression-sample cases that are wrong today (``KNOWN_WRONG``), asserted correct and xfailed.

Each runs on the same generated inputs and CLI runs as ``test_truth_regression.py``. When the
fix lands the case passes, strict xfail turns that into a failure, and the entry must be removed
from ``KNOWN_WRONG`` (which returns the case to the regression test) and from here.
"""

from __future__ import annotations

import pytest

from tests.truth.selection import KNOWN_WRONG

REASONS = {
    "A16": "TASKS.md A16: RSRS tree compared with an rCRS-relative sample; L3 is called W3a1d",
    "A13": "TASKS.md A13: FASTA alignment left-aligns the 8281-8289 deletion; B4 is not called",
}

CASES = [
    pytest.param(
        tree_type,
        fmt,
        node,
        id=f"{task}-{tree_type}-{fmt}-{node}",
        marks=pytest.mark.xfail(strict=True, reason=REASONS[task]),
    )
    for (tree_type, fmt, node), task in sorted(KNOWN_WRONG.items())
]


@pytest.mark.parametrize(("tree_type", "fmt", "node"), CASES)
def test_known_wrong_regression_case_is_recovered(regression_calls, tree_type, fmt, node):
    row = regression_calls(tree_type, fmt)[node]
    assert row is not None, f"no output row for {node}"
    assert row.haplogroup == node, f"{fmt} of {node} on {tree_type} called {row}"
