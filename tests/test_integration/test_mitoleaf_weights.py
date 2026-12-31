"""The public records of TASKS.md A35 and A37 on the pinned mitoLeaf tree, scored with the
weights derived from it.

Neither the tree (16 MB) nor the records are in the repository; without them the tests skip
(``tests/external_data.py``, ``validation/results/a35/README.md``). The weights come from
the whole tree's counts, so the tree fragment of ``tests/fixtures/mitoleaf`` cannot stand in.
Agreement with mitoLeaf's placement is concordance, not accuracy.
"""

from __future__ import annotations

import hashlib
from functools import cache

import pytest

from evehap.download_pins import DOWNLOAD_RESOURCES
from tests.external_data import A35_RECORDS, MITOLEAF_TREE, readable
from tests.truth.cli import classify

pytestmark = [
    pytest.mark.integration,
    pytest.mark.skipif(
        not (readable(MITOLEAF_TREE) and readable(A35_RECORDS)),
        reason=f"not in the repository: {MITOLEAF_TREE} and {A35_RECORDS}",
    ),
]

#: mitoLeaf's own placement of each record that eveHap called elsewhere with every mutation
#: weighing the same (its EMPOP-derived profiles, as the mtDNA diversity session's report of
#: 2026-12-29 lists them)
PLACED = {
    "DQ282418.1": "A2d",
    "MZ386932.1": "A2d",
    "JN655806.1": "L3b1a2",
    "JQ702358.1": "W9",
    "MZ387429.1": "W9",
}
#: Records the weights do not bring to mitoLeaf's placement, with eveHap's call: a record
#: of what is not fixed, not an expected value from another source. mitoLeaf places them at
#: K1a36, X2c2 and L2a1+143+16189+(16192)+@16309 (TASKS.md A37, A38)
NOT_PLACED = {
    "MZ387642.1": "K1a+195",
    "MZ920407.1": "X2m'n",
    "JQ044839.1": "L2a1+143+@16309",
}


@cache
def _calls() -> dict[str, str]:
    run = classify([A35_RECORDS], "mitoleaf", ["--tree", str(MITOLEAF_TREE)])
    return {row.sample_id: row.haplogroup for row in run.rows}


def test_the_tree_is_the_pinned_one() -> None:
    pinned = DOWNLOAD_RESOURCES["mitoleaf-tree"]["sha256"]
    assert hashlib.sha256(MITOLEAF_TREE.read_bytes()).hexdigest() == pinned


@pytest.mark.parametrize("record", sorted(PLACED))
def test_a_record_is_called_where_mitoleaf_places_it(record: str) -> None:
    assert _calls()[record] == PLACED[record]


@pytest.mark.parametrize("record", sorted(NOT_PLACED))
def test_a_record_the_weights_do_not_move_to_its_placement(record: str) -> None:
    assert _calls()[record] == NOT_PLACED[record]
