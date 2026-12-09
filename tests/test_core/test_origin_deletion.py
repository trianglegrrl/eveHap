"""A deletion placed across the origin of the circular genome (TASKS.md A24).

rCRS ends with G (16569) and starts with G (1), so deleting 16569 and deleting 1 give
the same circular molecule. The 3'-most placement of either is 1 (2 is A). Placement
stopped at 16569 because the reference was treated as linear, so ``16569d`` and ``1d``
were different events (owner decision: they are the same where the sequence allows it).
The rule is shared by the tree's expected states and by every input that writes a
deletion's position (HSD, VCF, FASTA).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.hsd import HSDAdapter
from evehap.adapters.vcf import VCFAdapter
from evehap.core.expected import make_polarity, replay_path
from evehap.core.indels import right_align_deletion
from evehap.core.polys import parse_poly
from evehap.core.roots import RCRS_FASTA, rcrs_sequence
from tests.truth.writers import VcfRecord, write_vcf

R = rcrs_sequence()
LAST = len(R)


def _deleted(profile) -> tuple:
    return tuple(sorted(p for p, o in profile.observations.items() if o.major_allele == "-"))


def _hsd(tmp_path: Path, coverage: str, *polys: str):
    path = tmp_path / "s.hsd"
    path.write_text("\t".join(["s", coverage, "?", *polys]) + "\n")
    return HSDAdapter().extract_profile(str(path))


def test_the_reference_allows_it() -> None:
    assert R[LAST - 1] == R[0] == "G"
    assert R[1] == "A"


def test_placement_wraps_past_16569() -> None:
    first, last = right_align_deletion(LAST, LAST, R)
    assert (first - 1) % LAST + 1 == (last - 1) % LAST + 1 == 1


def test_placement_does_not_wrap_where_the_bases_differ() -> None:
    """16568 is T, 1 is G: deleting 16568-16569 has no other placement."""
    assert right_align_deletion(LAST - 1, LAST, R) == (LAST - 1, LAST)


class TestHsd:
    @pytest.mark.parametrize("poly", ["16569d", "1d"])
    def test_16569d_and_1d_are_one_event(self, tmp_path: Path, poly: str) -> None:
        profile = _hsd(tmp_path, "1-16569", poly)
        assert _deleted(profile) == (1,)
        assert profile.observations[1].ref_allele == "G"

    def test_without_a_range(self, tmp_path: Path) -> None:
        assert _deleted(_hsd(tmp_path, "?", "16569d")) == (1,)

    def test_a_listed_variant_at_1_stops_it(self, tmp_path: Path) -> None:
        profile = _hsd(tmp_path, "1-16569", "16569d", "1C")
        assert _deleted(profile) == (LAST,)
        assert profile.get_allele(1) == "C"

    def test_position_1_outside_the_range_stops_it(self, tmp_path: Path) -> None:
        assert _deleted(_hsd(tmp_path, "16024-16569", "16569d")) == (LAST,)


def test_vcf_deletion_of_16569_is_placed_at_1(tmp_path: Path) -> None:
    """VCF can only write it with the padding base before: 16568 TG>T."""
    record = VcfRecord(LAST - 1, R[LAST - 2 :], R[LAST - 2], ("1",))
    path = write_vcf(tmp_path / "s.vcf", ("s",), [record])
    profile = VCFAdapter(str(RCRS_FASTA)).extract_profile(str(path))
    assert _deleted(profile) == (1,)


@pytest.mark.parametrize("sequence", [R[1:], R[:-1]], ids=["first G missing", "last G missing"])
def test_fasta_without_either_origin_g_is_one_event(tmp_path: Path, sequence: str) -> None:
    """The last G missing was read as 16569d, the first as 1d."""
    path = tmp_path / "s.fasta"
    path.write_text(f">s\n{sequence}\n")
    profile = FASTAAdapter(str(RCRS_FASTA)).extract_profile(str(path))
    assert _deleted(profile) == (1,)


def test_tree_deletion_at_16569_is_placed_at_1() -> None:
    polarity = make_polarity(root=R, reference=R)
    states = replay_path((parse_poly("16569d"),), polarity)
    assert [(m.position, m.derived, m.ancestral) for m in states] == [(1, "-", "G")]
    assert str(states[0]) == "1d"


def test_hsd_deletions_on_both_sides_of_the_origin_stay(tmp_path: Path) -> None:
    """16569 and 1 both deleted: two runs (runs are not joined across the origin); the
    one at 16569 must not move onto the one at 1."""
    assert _deleted(_hsd(tmp_path, "1-16569", "16569d", "1d")) == (1, LAST)


def test_tree_deletions_on_both_sides_of_the_origin_stay() -> None:
    polarity = make_polarity(root=R, reference=R)
    states = replay_path((parse_poly("16569d"), parse_poly("1d")), polarity)
    assert sorted(m.position for m in states if m.derived == "-") == [1, LAST]
