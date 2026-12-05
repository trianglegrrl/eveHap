"""Insertions an HSD line writes at two anchors of one repeat keep every inserted base.

rCRS 57-60 is TTTT. ``59.1T 60.1T 60.2T`` inserts one T after 59 and two after 60: three
Ts, which AlleleProfile stores at 60, the 3'-most placement. The 59.1T used to replace
the 60.1T 60.2T there (``{60: "TT"}``), losing a base.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from evehap.adapters.hsd import HSDAdapter


def _profile(tmp_path: Path, polys: str):
    path = tmp_path / "s.hsd"
    path.write_text(f"SampleId\tRange\tHaplogroup\tPolymorphisms\ns\t1-16569\t?\t{polys}\n")
    return HSDAdapter().extract_profile(str(path))


@pytest.mark.parametrize(
    ("polys", "inserted"),
    [
        ("59.1T\t60.1T\t60.2T", {60: "TTT"}),
        ("60.1T\t60.2T\t59.1T", {60: "TTT"}),
        ("57.1T\t60.1T", {60: "TT"}),
        ("60.1T", {60: "T"}),
        ("56.1C\t60.1T", {56: "C", 60: "T"}),
    ],
)
def test_insertions_moved_to_one_anchor_are_all_kept(
    tmp_path: Path, polys: str, inserted: dict
) -> None:
    assert _profile(tmp_path, polys).insertions == inserted
