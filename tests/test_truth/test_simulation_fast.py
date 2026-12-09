"""C4 fast tier: a slice of the truth simulation, with regression bounds per cell.

Every 20th of the 400 simulated nodes per tree (20 per tree, 40 samples per cell), in cells
chosen to cover the four input formats and the degradations where wrong calls were common
before the scoring fix (9469cc7): low-depth BAM with base errors or damage, perturbed samples,
and sparse input. The full tier (``python -m tests.truth.simulation``, or ``pytest -m simulation``)
runs all 70,400 samples.

The module fixture starts its own pool of up to four processes, so the file must run on one
pytest-xdist worker (``xdist_group``; ``--dist loadfile`` keeps it on one too).

The bounds come from this slice measured at the scoring fix's successor (see ``MEASURED``),
with a margin, so that a small change in calls does not fail it but the pre-fix code does:

- wrong calls per cell at most the measured count plus ``max(2, measured // 2)``;
- wrong calls labelled "high" per cell at most the measured count plus 1;
- exact calls per cell at least the measured count minus ``max(2, measured // 10)``;
- NA calls per cell at most the measured count plus ``max(2, measured // 10)``.

On 9469cc7 (before the scoring fix) five cells break their wrong-call ceiling (see ``MEASURED``).
"""

from __future__ import annotations

import os
from collections import Counter

import pytest

from tests.truth.simulation.run import SimRow, batches, simulate
from tests.truth.simulation.samples import sample_nodes
from tests.truth.simulation.tally import by_cell
from tests.truth.tree import TREE_TYPES

pytestmark = pytest.mark.xdist_group("simulation_fast")

#: One node in ``STEP`` of each tree's 400
STEP = 20
#: Processes (about 100 s on one, 40 s on four)
WORKERS = min(4, os.cpu_count() or 1)
#: Measured at the head of review-fixes (942ba06) for this slice: cell -> (exact, wrong,
#: wrong labelled high, NA), both trees together, 40 samples per cell. At 9469cc7 the five
#: 0.1x cells with errors or damage had 7, 9, 6, 13 and 8 wrong calls.
MEASURED: dict[str, tuple[int, int, int, int]] = {
    "a_fasta": (40, 0, 0, 0),
    "a_vcf": (40, 0, 0, 0),
    "a_hsd": (40, 0, 0, 0),
    "a_bam30": (40, 0, 0, 0),
    "b1_hot": (39, 1, 0, 0),
    "b3_hot": (38, 1, 0, 0),
    "c_n10": (7, 0, 0, 0),
    "c_hvs1": (16, 0, 0, 0),
    "c_array": (34, 0, 0, 0),
    "d_e05_0.1x_150": (8, 0, 0, 5),
    "d_e2_0.1x_150": (3, 0, 0, 10),
    "d_dmg30_0.1x_150": (5, 0, 0, 4),
    "d_e2_0.1x_50": (5, 0, 0, 7),
    "d_dmg30_0.1x_50": (6, 1, 0, 10),
    "d_dmg30df_0.1x_50": (6, 0, 0, 15),
    "d_e2_0.5x_50": (16, 0, 0, 0),
    "d_dmg30_2x_50": (34, 1, 0, 0),
}
FAST_CELLS = tuple(MEASURED)


def wrong_ceiling(measured: int) -> int:
    return measured + max(2, measured // 2)


def wrong_high_ceiling(measured: int) -> int:
    return measured + 1


def exact_floor(measured: int) -> int:
    return max(0, measured - max(2, measured // 10))


def na_ceiling(measured: int) -> int:
    return measured + max(2, measured // 10)


def fast_nodes(tree_type: str) -> tuple[str, ...]:
    return sample_nodes(tree_type)[::STEP]


@pytest.fixture(scope="module")
def fast_counts() -> dict[str, Counter]:
    work = batches(TREE_TYPES, FAST_CELLS, fast_nodes, size=60)
    rows: list[SimRow] = list(simulate(work, WORKERS))
    assert len(rows) == len(FAST_CELLS) * len(TREE_TYPES) * len(fast_nodes("rcrs"))
    return by_cell(rows)


def test_every_fast_sample_is_classified(fast_counts):
    assert sum(c["error"] for c in fast_counts.values()) == 0


@pytest.mark.parametrize("cell", FAST_CELLS)
def test_wrong_calls_stay_under_the_ceiling(fast_counts, cell):
    found = fast_counts[cell]["wrong"]
    assert found <= wrong_ceiling(MEASURED[cell][1]), f"{cell}: {found} wrong"


@pytest.mark.parametrize("cell", FAST_CELLS)
def test_wrong_calls_labelled_high_stay_under_the_ceiling(fast_counts, cell):
    found = fast_counts[cell]["wrong_high"]
    assert found <= wrong_high_ceiling(MEASURED[cell][2]), f"{cell}: {found} wrong and high"


@pytest.mark.parametrize("cell", FAST_CELLS)
def test_exact_calls_stay_above_the_floor(fast_counts, cell):
    found = fast_counts[cell]["exact"]
    assert found >= exact_floor(MEASURED[cell][0]), f"{cell}: {found} exact"


@pytest.mark.parametrize("cell", FAST_CELLS)
def test_na_calls_stay_under_the_ceiling(fast_counts, cell):
    found = fast_counts[cell]["NA"]
    assert found <= na_ceiling(MEASURED[cell][3]), f"{cell}: {found} NA"
