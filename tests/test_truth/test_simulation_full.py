"""C4 full tier: all 70,400 simulated samples against the committed results.

Excluded from the normal run; ``pytest -m simulation`` runs it (about 25 minutes on 12 cores;
``EVEHAP_SIM_WORKERS`` sets the processes, default all cores). Every row of the committed table
(``tests/truth/simulation/results/table.txt``) is a bound, with a margin:

- wrong calls at most the committed count plus ``max(5, committed // 10)``;
- wrong calls labelled "high" at most the committed count plus 2;
- exact calls at least the committed count minus ``max(5, committed // 50)``.

To refresh the committed results after a change that is meant to move calls, run
``python -m tests.truth.simulation --workers N --commit <sha>`` and commit both files.
"""

from __future__ import annotations

import os

import pytest

from tests.truth.simulation.grid import ALL_CELLS
from tests.truth.simulation.run import batches, simulate
from tests.truth.simulation.samples import sample_nodes
from tests.truth.simulation.tally import by_group, read_calls
from tests.truth.tree import TREE_TYPES

pytestmark = pytest.mark.simulation


@pytest.fixture(scope="module")
def tables():
    workers = int(os.environ.get("EVEHAP_SIM_WORKERS", os.cpu_count() or 1))
    rows = list(simulate(batches(TREE_TYPES, ALL_CELLS, sample_nodes), workers))
    return by_group(rows), by_group(read_calls())


def test_the_full_tier_bounds_hold_on_every_row(tables):
    found, committed = tables
    failures = []
    for row, was in committed.items():
        now = found[row]
        if now["wrong"] > was["wrong"] + max(5, was["wrong"] // 10):
            failures.append(f"{row}: wrong {was['wrong']} -> {now['wrong']}")
        if now["wrong_high"] > was["wrong_high"] + 2:
            failures.append(f"{row}: wrong high {was['wrong_high']} -> {now['wrong_high']}")
        if now["exact"] < was["exact"] - max(5, was["exact"] // 50):
            failures.append(f"{row}: exact {was['exact']} -> {now['exact']}")
    assert not failures, "\n".join(failures)
