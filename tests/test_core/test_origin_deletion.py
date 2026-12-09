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
from evehap.core.indels import (
    deletion_footprint,
    deletion_runs,
    deletion_span,
    insertion_anchors,
    right_align_deletion,
    right_align_insertion,
)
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


@pytest.mark.parametrize(
    ("first", "last", "span"),
    [
        (1, 1, (LAST, LAST + 1)),
        (LAST, LAST, (LAST, LAST + 1)),
        (LAST - 1, LAST + 2, (LAST - 3, LAST + 3)),
    ],
    ids=["1d", "16569d", "16568-16569 + 1-2"],
)
def test_a_deletion_span_wraps_both_ways(first: int, last: int, span: tuple) -> None:
    """Its 5'-most placement may lie before the origin, its 3'-most after (TASKS.md H9)."""
    assert deletion_span(first, last, R) == span


def test_a_deletion_span_away_from_the_origin_is_its_footprint() -> None:
    assert deletion_span(8281, 8289, R) == deletion_footprint(8281, 8289, R)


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
    """16569 and 1 both deleted: one 2-bp run across the origin, already at its 3'-most
    placement (2 is A); 16569 must not move onto 1."""
    assert _deleted(_hsd(tmp_path, "1-16569", "16569d", "1d")) == (1, LAST)


def test_tree_deletions_on_both_sides_of_the_origin_stay() -> None:
    polarity = make_polarity(root=R, reference=R)
    states = replay_path((parse_poly("16569d"), parse_poly("1d")), polarity)
    assert sorted(m.position for m in states if m.derived == "-") == [1, LAST]


# --- one deletion written on both sides of the origin (TASKS.md H4) ---
#
# Deleting GATG at 16566-16569 and deleting TGGA at 16568-16569 + 1-2 give the same
# circular molecule (...C GATC...); its 3'-most placement is 16569 + 1-3.
ACROSS = (1, 2, 3, LAST)


def test_runs_meeting_at_the_origin_are_one_run() -> None:
    assert deletion_runs([1, 2, LAST - 1, LAST, 500], LAST) == ((500, 500), (LAST - 1, LAST + 2))


def test_runs_are_not_joined_without_the_genome_length() -> None:
    assert deletion_runs([1, LAST]) == ((1, 1), (LAST, LAST))


def test_a_run_of_every_position_is_not_joined() -> None:
    assert deletion_runs(range(1, 11), 10) == ((1, 10),)


def test_hsd_deletion_written_across_the_origin_is_placed_like_its_other_spellings(
    tmp_path: Path,
) -> None:
    """``16568d 16569d 1d 2d`` stayed where it was, as two runs that cannot move."""
    profile = _hsd(tmp_path, "1-16569", "16568d", "16569d", "1d", "2d")
    assert _deleted(profile) == ACROSS


def test_hsd_deletion_across_the_origin_leaves_the_reference_base_behind(
    tmp_path: Path,
) -> None:
    profile = _hsd(tmp_path, "1-16569", "16568d", "16569d", "1d", "2d")
    assert profile.get_allele(LAST - 1) == "T"


def test_vcf_deletion_written_across_the_origin_is_placed_like_its_other_spellings(
    tmp_path: Path,
) -> None:
    """ATGG at 16567-16569 + 1, written as two records (VCF pads a deletion at 1 with
    the base after it)."""
    records = [
        VcfRecord(1, R[0:2], R[1], ("1",)),
        VcfRecord(LAST - 3, R[LAST - 4 :], R[LAST - 4], ("1",)),
    ]
    path = write_vcf(tmp_path / "s.vcf", ("s",), records)
    profile = VCFAdapter(str(RCRS_FASTA)).extract_profile(str(path))
    assert _deleted(profile) == ACROSS


def test_tree_deletion_written_across_the_origin_is_placed_like_its_other_spellings() -> None:
    polarity = make_polarity(root=R, reference=R)
    polys = (parse_poly(p) for p in ("16568d", "16569d", "1d", "2d"))
    states = replay_path(tuple(polys), polarity)
    assert tuple(sorted(m.position for m in states if m.derived == "-")) == ACROSS


# --- an insertion at the origin (TASKS.md H4) ---
#
# Inserting G after 16569 or after 1 gives the same circular molecule (...TG GG ATC...):
# its 3'-most placement is 1.1G, as a deletion there is placed at 1d.


def test_insertion_placement_wraps_past_16569() -> None:
    assert right_align_insertion(LAST, "G", R) == (1, "G")


def test_insertion_anchors_wrap_past_16569() -> None:
    """An unknown base inserted after 16569 may be a G, stored at 1."""
    assert tuple(insertion_anchors(LAST, "N", R)) == (LAST, 1)


@pytest.mark.parametrize("poly", ["16569.1G", "16568.1G", "1.1G"])
def test_hsd_insertion_of_a_g_at_the_origin_is_one_event(tmp_path: Path, poly: str) -> None:
    """``16569.1G`` stayed at 16569, so it did not match ``1.1G``."""
    assert _hsd(tmp_path, "1-16569", poly).insertions == {1: "G"}


def test_vcf_insertion_after_16569_is_placed_at_1(tmp_path: Path) -> None:
    path = write_vcf(tmp_path / "s.vcf", ("s",), [VcfRecord(LAST, "G", "GG", ("1",))])
    profile = VCFAdapter(str(RCRS_FASTA)).extract_profile(str(path))
    assert profile.insertions == {1: "G"}


@pytest.mark.parametrize(
    ("ref", "alt", "inserted"),
    [("G", "TG", {LAST: "T"}), ("G", "ACG", {LAST: "AC"}), ("G", "GG", {1: "G"})],
    ids=["T before 1", "AC before 1", "G before 1"],
)
def test_vcf_insertion_before_position_1_is_read_after_16569(
    tmp_path: Path, ref: str, alt: str, inserted: dict
) -> None:
    """``1 G TG`` inserts T before 1, which is after 16569 (TASKS.md H9): it was dropped
    without a warning, there being no anchor before 1."""
    path = write_vcf(tmp_path / "s.vcf", ("s",), [VcfRecord(1, ref, alt, ("1",))])
    profile = VCFAdapter(str(RCRS_FASTA)).extract_profile(str(path))
    assert profile.insertions == inserted


def test_tree_insertion_after_16569_is_placed_at_1() -> None:
    polarity = make_polarity(root=R, reference=R)
    states = replay_path((parse_poly("16569.1G"),), polarity)
    assert [str(m) for m in states] == ["1.1G"]


# --- a control-region fragment read across the origin (16024-16569 then 1-576) ---


def _fragment(tmp_path: Path, sequence: str):
    path = tmp_path / "f.fasta"
    path.write_text(f">f\n{sequence}\n")
    return FASTAAdapter(str(RCRS_FASTA)).extract_profile(str(path))


def test_fragment_across_the_origin_reads_variants_on_both_sides(tmp_path: Path) -> None:
    sequence = R[16023:16549] + "A" + R[16550:] + R[:9] + "C" + R[10:576]
    profile = _fragment(tmp_path, sequence)
    variants = sorted((p, o.major_allele) for p, o in profile.observations.items() if o.is_variant)
    assert variants == [(10, "C"), (16550, "A")]


def test_fragment_across_the_origin_places_a_deletion_spanning_it(tmp_path: Path) -> None:
    """ATGG at 16567-16569 + 1 deleted: placed like its other spellings."""
    assert _deleted(_fragment(tmp_path, R[16023:16566] + R[1:576])) == ACROSS


def test_fragment_across_the_origin_places_an_insertion_at_it(tmp_path: Path) -> None:
    assert _fragment(tmp_path, R[16023:] + "G" + R[:576]).insertions == {1: "G"}
