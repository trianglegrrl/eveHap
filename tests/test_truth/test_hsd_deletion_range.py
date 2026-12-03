"""An HSD deletion moves to its 3'-most placement only through the declared range, or
through unlisted positions when the line has no range (TASKS.md A24).

Unlisted positions are reference only inside the range (A6), so a deletion is shifted
across them only there. rCRS 568-573 is a run of six C: ``568d`` belongs at 573, the
tree's placement, when 569-573 are in the range.
"""

from __future__ import annotations

from pathlib import Path

from evehap.adapters.hsd import HSDAdapter
from evehap.core.polys import DELETED

RUN = range(568, 574)


def _profile(tmp_path: Path, coverage_range: str, poly: str = "568d"):
    path = tmp_path / "s.hsd"
    path.write_text(f"s\t{coverage_range}\t?\t{poly}\n")
    return HSDAdapter().extract_profile(str(path))


def _alleles(profile) -> dict:
    return {pos: profile.get_allele(pos) for pos in RUN}


def test_deletion_inside_the_range_moves_to_the_tree_placement(tmp_path: Path) -> None:
    profile = _profile(tmp_path, "16024-16569;1-576")
    assert _alleles(profile) == {568: "C", 569: "C", 570: "C", 571: "C", 572: "C", 573: DELETED}


def test_deletion_at_the_range_edge_stays_inside_the_range(tmp_path: Path) -> None:
    """Before: moved to 573, outside the range 1-570, and observed there."""
    profile = _profile(tmp_path, "1-570")
    assert _alleles(profile) == {
        568: "C",
        569: "C",
        570: DELETED,
        571: None,
        572: None,
        573: None,
    }
    assert not {571, 572, 573} & profile.covered_positions


def test_deletion_without_a_range_moves_to_the_tree_placement(tmp_path: Path) -> None:
    """No range: reporting the deletion means the repeat was sequenced, so it is moved to
    the tree's placement (owner decision, 2026-12-03). Before: left at 568."""
    profile = _profile(tmp_path, "?")
    assert _alleles(profile) == {
        568: None,
        569: None,
        570: None,
        571: None,
        572: None,
        573: DELETED,
    }
    assert profile.covered_positions == {573}


def test_deletion_without_a_range_stops_at_a_listed_variant(tmp_path: Path) -> None:
    """A variant listed on the line is in the way: 568d stops at 570, before 571T."""
    profile = _profile(tmp_path, "?", "568d\t571T")
    assert _alleles(profile) == {568: None, 569: None, 570: DELETED, 571: "T", 572: None, 573: None}


def test_range_deletion_at_the_edge(tmp_path: Path) -> None:
    """A two-base deletion in the same run: 568-569d in range 1-571 ends at 571."""
    profile = _profile(tmp_path, "1-571", "568-569d")
    assert _alleles(profile) == {
        568: "C",
        569: "C",
        570: DELETED,
        571: DELETED,
        572: None,
        573: None,
    }
