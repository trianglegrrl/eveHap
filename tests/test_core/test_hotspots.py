"""Haplogrep's recurrent hotspot polys are left out of classification (TASKS.md A20).

The list is the ``hotspots:`` entry of Haplogrep 3's tree files, bundled unchanged as
evehap/data/phylotree/tree-*.yaml (TASKS.md E5, E6). The exact polys are excluded, not the positions:
16519A, 16193T, 309d, 16182T and 16183G are tree polys at the same positions and stay.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

import evehap
from evehap.core.hotspots import HAPLOGREP_HOTSPOTS, HOTSPOT_WARNING, exclude_hotspots
from evehap.core.phylotree import Phylotree
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation, AlleleProfile
from tests.truth.cli import classify
from tests.truth.haplotype import DATA_DIR

#: Haplogrep 3's tree files for the two bundled trees, as their repositories publish them
TREE_YAMLS = sorted((Path(evehap.__file__).parent / "data" / "phylotree").glob("tree-*.yaml"))


def _profile(observed: dict, insertions: dict | None = None) -> AlleleProfile:
    profile = AlleleProfile("s", "HSD")
    profile.observes_insertions = True
    for pos, (ref, allele) in observed.items():
        profile.add_observation(AlleleObservation(pos, ref, {allele: 1.0}, source="hsd"))
    for anchor, bases in (insertions or {}).items():
        profile.add_insertion(anchor, bases)
    return profile


def test_every_bundled_tree_has_haplogreps_tree_file() -> None:
    assert [path.name for path in TREE_YAMLS] == [
        "tree-rcrs.yaml",
        "tree-rcrs17.yaml",
        "tree-rsrs.yaml",
    ]


@pytest.mark.parametrize("tree_yaml", TREE_YAMLS, ids=lambda path: path.name)
def test_list_is_haplogreps(tree_yaml: Path) -> None:
    listed = tuple(yaml.safe_load(tree_yaml.read_text(encoding="utf-8"))["hotspots"])
    assert HAPLOGREP_HOTSPOTS == listed


def test_hotspot_polys_become_unobserved() -> None:
    profile = _profile(
        {16519: ("T", "C"), 523: ("A", DELETED), 524: ("C", DELETED), 73: ("A", "G")},
        {315: "C", 16193: "C", 2232: "A"},
    )
    excluded, found = exclude_hotspots(profile, HAPLOGREP_HOTSPOTS)
    assert set(found) == {"16519C", "523d", "524d", "315.1C", "16193.1C"}
    for pos in (16519, 523, 524):
        assert excluded.get_allele(pos) is None
        assert pos in excluded.unobserved_positions
    assert excluded.get_allele(73) == "G"
    assert excluded.insertions == {2232: "A"}
    assert excluded.input_warnings == [HOTSPOT_WARNING]


def test_tree_polys_at_hotspot_positions_stay() -> None:
    profile = _profile({16519: ("T", "A"), 16193: ("C", "T"), 309: ("C", DELETED)})
    excluded, found = exclude_hotspots(profile, HAPLOGREP_HOTSPOTS)
    assert found == ()
    assert excluded.get_allele(16519) == "A"
    assert excluded.get_allele(16193) == "T"
    assert excluded.input_warnings == []


def test_the_original_profile_is_not_changed() -> None:
    profile = _profile({16519: ("T", "C")}, {315: "C"})
    exclude_hotspots(profile, HAPLOGREP_HOTSPOTS)
    assert profile.get_allele(16519) == "C"
    assert profile.insertions == {315: "C"}
    assert not profile.unobserved_positions
    assert not profile.input_warnings


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_bundled_trees_carry_the_list(tree_type: str) -> None:
    tree = Phylotree.load(str(DATA_DIR / "phylotree" / f"tree-{tree_type}.xml"))
    assert tree.hotspot_polys == HAPLOGREP_HOTSPOTS


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_hotspot_variant_does_not_lower_the_call(tmp_path: Path, tree_type: str) -> None:
    """Before: rCRS with 16519C was H2a2a1 at 0.9999 (16519 is informative, 16519A)."""
    path = tmp_path / "s.hsd"
    path.write_text("s\t1-16569\t?\t16519C 315.1C\n")
    (row,) = classify([path], tree_type).rows
    assert row.haplogroup == "H2a2a1"
    assert row.score == "1.000"
    assert row.quality == "high"
    assert HOTSPOT_WARNING in row.warnings.split(";")
