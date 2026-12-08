"""C4 full tier: all 70,400 simulated samples against the committed results.

Excluded from the normal run; ``pytest -m simulation`` runs it (59.5 minutes on 12 workers of a
shared 44-core VM;
``EVEHAP_SIM_WORKERS`` sets the processes, default all cores). Every row of the committed table
(``tests/truth/simulation/results/table.txt``) is a bound, with a margin:

- wrong calls at most the committed count plus ``max(5, committed // 10)``;
- wrong calls labelled "high" at most the committed count plus 2;
- exact calls at least the committed count minus ``max(5, committed // 50)``;
- samples that could not be classified (``error``) at most the committed count (0).

The committed table must have been made with the current seed and node count; if not, the test
fails before simulating anything.

To refresh the committed results after a change that is meant to move calls, run
``python -m tests.truth.simulation --workers N --commit <sha>`` and commit both files.
"""

from __future__ import annotations

import os

import pytest

from tests.truth.simulation.grid import ALL_CELLS
from tests.truth.simulation.run import batches, simulate
from tests.truth.simulation.samples import NODES_PER_TREE, SEED, sample_nodes
from tests.truth.simulation.tally import by_group, read_calls, read_provenance
from tests.truth.tree import TREE_TYPES

pytestmark = pytest.mark.simulation


EXPECTED_SAMPLES = (
    f"{len(ALL_CELLS) * len(TREE_TYPES) * NODES_PER_TREE} "
    f"({len(ALL_CELLS)} cells x {len(TREE_TYPES)} trees x {NODES_PER_TREE} nodes)"
)


def test_the_committed_results_use_the_current_seed_and_sample():
    committed = read_provenance()
    assert committed.get("seed") == str(SEED), (
        f"committed results use seed {committed.get('seed')}, the simulation {SEED}: "
        "rerun python -m tests.truth.simulation and commit the results"
    )
    assert (
        committed.get("samples") == EXPECTED_SAMPLES
    ), f"committed results cover {committed.get('samples')}, the simulation {EXPECTED_SAMPLES}"


@pytest.fixture(scope="module")
def tables():
    test_the_committed_results_use_the_current_seed_and_sample()
    workers = int(os.environ.get("EVEHAP_SIM_WORKERS", os.cpu_count() or 1))
    rows = list(simulate(batches(TREE_TYPES, ALL_CELLS, sample_nodes), workers))
    return by_group(rows), by_group(read_calls())


def test_the_full_tier_bounds_hold_on_every_row(tables):
    found, committed = tables
    failures = []
    missing = sorted(set(committed) - set(found))
    assert not missing, f"rows in the committed table that the run did not produce: {missing}"
    for row, was in committed.items():
        now = found[row]
        if now["error"] > was["error"]:
            failures.append(f"{row}: unclassified {was['error']} -> {now['error']}")
        if now["wrong"] > was["wrong"] + max(5, was["wrong"] // 10):
            failures.append(f"{row}: wrong {was['wrong']} -> {now['wrong']}")
        if now["wrong_high"] > was["wrong_high"] + 2:
            failures.append(f"{row}: wrong high {was['wrong_high']} -> {now['wrong_high']}")
        if now["exact"] < was["exact"] - max(5, was["exact"] // 50):
            failures.append(f"{row}: exact {was['exact']} -> {now['exact']}")
    assert not failures, "\n".join(failures)
