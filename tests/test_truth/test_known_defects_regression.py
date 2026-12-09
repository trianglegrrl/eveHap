"""Regression-sample cases that are wrong today (``KNOWN_WRONG``), asserted correct and xfailed.

Each runs on the same generated inputs and CLI runs as ``test_truth_regression.py``. When the
fix lands the case passes, strict xfail turns that into a failure, and the entry must be removed
from ``KNOWN_WRONG`` (which returns the case to the regression test) and from here.
"""

from __future__ import annotations

import pytest

from tests.truth.selection import KNOWN_WRONG

# Task id -> xfail reason, one entry per task in KNOWN_WRONG
REASONS: dict[str, str] = {}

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
