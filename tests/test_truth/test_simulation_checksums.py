"""The simulation's result header names every weights file a run reads (TASKS.md A44).

The ``rsrs`` tree is scored with two: its own, ``weights-rsrs-branch-counts.txt``, and
Haplogrep's ``weights-rsrs.txt`` for reads below the depth floor. The sha256 values are
those of ``evehap/data/NOTICE``.
"""

from __future__ import annotations

import pytest

from tests.truth.simulation.tally import data_checksums

RECORDED = {
    "tree-rcrs.xml": "07275e7a32f2d9ddb13252f357559eaa3537f677600e127f5b3a1a2c089d45be",
    "weights-rcrs.txt": "5328a963015f17156754b38acc319ad1d3afdb63e83fbe50e44ebf616412cd23",
    "tree-rsrs.xml": "6f517e79d3148abee3cb670017caa919f507d531d0493b6bd7f3f83140294de8",
    "weights-rsrs-branch-counts.txt": (
        "4bfe3fc781679b566aebfd69bec7c8f3627ed51f715b8709dd1c7620092af0ce"
    ),
    "weights-rsrs.txt": "c58538f6cb76cf5359833336c46f7a973cb8600ee5eaf185fe016bf742686164",
}


@pytest.mark.parametrize("name", sorted(RECORDED))
def test_the_header_records_a_file_the_run_reads(name: str) -> None:
    assert data_checksums().get(f"sha256 {name}") == RECORDED[name]


def test_the_header_records_no_other_file() -> None:
    assert sorted(data_checksums()) == sorted(f"sha256 {name}" for name in RECORDED)
