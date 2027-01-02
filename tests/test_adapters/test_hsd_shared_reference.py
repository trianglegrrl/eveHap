"""An HSD row's reference observations are shared between rows (TASKS.md R22).

A row with a range is the reference at every position of it that the row does not list.
The reader made a new observation for each of them, 16,568 a row of a complete sequence;
it now makes them once a process and gives each profile its own dictionary of them. The
profile is the one the reader made before: the row's variants in the order it lists
them, then the rest of its range in position order. The expectations here are worked
from that rule and the rCRS, not from the reader.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from evehap.adapters import hsd
from evehap.adapters.hsd import HSDAdapter
from evehap.core.polys import DELETED
from evehap.core.profile import MTDNA_LENGTH, AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence

REF = rcrs_sequence()
FULL = "1-16569"
#: The rCRS's placeholder N: no base, so no observation
PLACEHOLDER = 3107
EVERY_BASE = [p for p in range(1, MTDNA_LENGTH + 1) if p != PLACEHOLDER]
HVS = "16024-16569;1-576"
HVS_POSITIONS = [*range(1, 577), *range(16024, MTDNA_LENGTH + 1)]


def _row(sample_id: str, coverage: str, *tokens: str) -> str:
    return "\t".join([sample_id, coverage, "?", *tokens])


def _profiles(tmp_path: Path, *rows: str, newline: str = "\n") -> list[AlleleProfile]:
    path = tmp_path / "rows.hsd"
    path.write_bytes("".join(row + newline for row in rows).encode())
    samples = list(HSDAdapter().extract_profiles(str(path)))
    return [sample.profile for sample in samples if sample.profile is not None]


def _reference(position: int) -> AlleleObservation:
    """The observation the reader has always made of a position a row does not list."""
    base = REF[position - 1]
    return AlleleObservation(
        position=position, ref_allele=base, alleles={base: 1.0}, source="reference"
    )


# --- shared, and each profile its own ---


def test_two_rows_share_the_reference_s_observation(tmp_path: Path) -> None:
    first, second = _profiles(tmp_path, _row("a", FULL, "73G"), _row("b", FULL, "263G"))
    assert first.observations[1] is second.observations[1]


def test_two_readings_of_a_file_share_the_reference_s_observation(tmp_path: Path) -> None:
    (first,) = _profiles(tmp_path, _row("a", FULL, "73G"))
    (second,) = _profiles(tmp_path, _row("a", FULL, "73G"))
    assert first.observations[1] is second.observations[1]


def test_rows_of_two_ranges_share_the_reference_s_observation(tmp_path: Path) -> None:
    first, second = _profiles(tmp_path, _row("a", FULL), _row("b", HVS))
    assert first.observations[16100] is second.observations[16100]


def test_a_shared_observation_is_the_one_the_reader_made(tmp_path: Path) -> None:
    (profile,) = _profiles(tmp_path, _row("a", FULL))
    assert profile.observations[1] == _reference(1)


def test_a_shared_observation_s_major_allele_is_found_before_it_is_shared(
    tmp_path: Path,
) -> None:
    (profile,) = _profiles(tmp_path, _row("a", FULL))
    assert "major_allele" in vars(profile.observations[1])


def test_two_rows_observations_are_two_dictionaries(tmp_path: Path) -> None:
    first, second = _profiles(tmp_path, _row("a", FULL), _row("b", FULL))
    assert first.observations is not second.observations


def test_two_rows_covered_positions_are_two_sets(tmp_path: Path) -> None:
    first, second = _profiles(tmp_path, _row("a", FULL), _row("b", FULL))
    assert first.covered_positions is not second.covered_positions


def test_a_profile_changed_after_it_was_read_leaves_the_next_row_as_it_is(
    tmp_path: Path,
) -> None:
    path = tmp_path / "rows.hsd"
    path.write_text(_row("a", FULL) + "\n" + _row("b", FULL) + "\n")
    samples = HSDAdapter().extract_profiles(str(path))
    first = next(samples).profile
    assert first is not None
    del first.observations[100]
    first.observations[200] = AlleleObservation(200, REF[199], {"N": 1.0})
    second = next(samples).profile
    assert second is not None
    assert second.observations[100] == _reference(100)
    assert second.observations[200] == _reference(200)


def test_a_row_s_variant_is_not_the_next_row_s(tmp_path: Path) -> None:
    _, second = _profiles(tmp_path, _row("a", FULL, "73G"), _row("b", FULL))
    assert second.observations[73] == _reference(73)


def test_a_row_s_variant_is_not_the_row_before_s(tmp_path: Path) -> None:
    first, _ = _profiles(tmp_path, _row("a", FULL), _row("b", FULL, "73G"))
    assert first.observations[73] == _reference(73)


@pytest.mark.parametrize("token", ["1000R", "1000N", "1000G!", "(1000G)", "1000U"])
def test_a_position_a_row_leaves_unclear_is_the_next_row_s_reference(
    tmp_path: Path, token: str
) -> None:
    first, second = _profiles(tmp_path, _row("a", FULL, token), _row("b", FULL))
    assert 1000 not in first.observations
    assert second.observations[1000] == _reference(1000)


def test_a_deletion_in_one_row_is_not_in_the_next(tmp_path: Path) -> None:
    first, second = _profiles(tmp_path, _row("a", FULL, "8281-8289d"), _row("b", FULL))
    assert first.observations[8285].major_allele == DELETED
    assert second.observations[8285] == _reference(8285)


# --- the profile the reader made before: content and order ---

#: (range, tokens, the positions observed in order, the variants {position: base})
ROWS = {
    "no variants": (FULL, [], EVERY_BASE, {}),
    "variants in position order": (
        FULL,
        ["73G", "263G", "16519C"],
        [73, 263, 16519, *(p for p in EVERY_BASE if p not in (73, 263, 16519))],
        {73: "G", 263: "G", 16519: "C"},
    ),
    "variants out of position order": (
        FULL,
        ["16519C", "73G", "263G"],
        [16519, 73, 263, *(p for p in EVERY_BASE if p not in (73, 263, 16519))],
        {73: "G", 263: "G", 16519: "C"},
    ),
    "a position listed twice keeps its first place and the first base by rank": (
        FULL,
        ["73G", "263G", "73C"],
        [73, 263, *(p for p in EVERY_BASE if p not in (73, 263))],
        {73: "C", 263: "G"},
    ),
    # R22 pinned the firm reading of these two lower-case transitions; by the owner's
    # ruling they are unclear unless the notation is said (TASKS.md B23, R-284)
    "lower case, transitions": (
        FULL,
        ["73g", "a263g"],
        [p for p in EVERY_BASE if p not in (73, 263)],
        {},
    ),
    # the rCRS has C at 4763 and A at 73: both transversions, firm in either notation's case
    "lower case, transversions": (
        FULL,
        ["4763a", "a73c"],
        [4763, 73, *(p for p in EVERY_BASE if p not in (73, 4763))],
        {4763: "A", 73: "C"},
    ),
    "the reference's own base listed": (
        FULL,
        ["73A"],
        [73, *(p for p in EVERY_BASE if p != 73)],
        {73: "A"},
    ),
    "a base at the placeholder": (
        FULL,
        ["73G", "3107C"],
        [73, 3107, *(p for p in EVERY_BASE if p != 73)],
        {73: "G", 3107: "C"},
    ),
    "two parts of the control region": (
        HVS,
        ["16519C", "263G"],
        [16519, 263, *(p for p in HVS_POSITIONS if p not in (263, 16519))],
        {263: "G", 16519: "C"},
    ),
    "a range through the origin": (
        "16024-576",
        ["263G"],
        [263, *(p for p in HVS_POSITIONS if p != 263)],
        {263: "G"},
    ),
    "a variant outside the range": (
        "1-576",
        ["263G", "750G"],
        [263, 750, *(p for p in range(1, 577) if p != 263)],
        {263: "G", 750: "G"},
    ),
    "single positions": ("73;263;750", ["263G"], [263, 73, 750], {263: "G"}),
    "a range over the placeholder": (
        "3100-3110",
        [],
        [3100, 3101, 3102, 3103, 3104, 3105, 3106, 3108, 3109, 3110],
        {},
    ),
    "no range": ("?", ["263G", "73G"], [263, 73], {73: "G", 263: "G"}),
    "no range and no variants": ("?", [], [], {}),
    "a code": (
        FULL,
        ["73G", "1000R"],
        [73, *(p for p in EVERY_BASE if p not in (73, 1000))],
        {73: "G"},
    ),
    "an N": (
        FULL,
        ["73G", "1000N"],
        [73, *(p for p in EVERY_BASE if p not in (73, 1000))],
        {73: "G"},
    ),
    "a code beside a call": (
        FULL,
        ["1000G", "1000R", "73G"],
        [73, *(p for p in EVERY_BASE if p not in (73, 1000))],
        {73: "G"},
    ),
    "an N beside a call": (
        FULL,
        ["1000G", "1000N", "73G"],
        [1000, 73, *(p for p in EVERY_BASE if p not in (73, 1000))],
        {73: "G", 1000: "G"},
    ),
    "a token that cannot be read": (
        FULL,
        ["73G", "1000G!"],
        [73, *(p for p in EVERY_BASE if p not in (73, 1000))],
        {73: "G"},
    ),
    "a span that cannot be read": (
        FULL,
        ["2000-2003x"],
        [p for p in EVERY_BASE if p not in (2000, 2001, 2002, 2003)],
        {},
    ),
    "a token that cannot be read beside a call": (
        FULL,
        ["1000G!", "1000T"],
        [1000, *(p for p in EVERY_BASE if p != 1000)],
        {1000: "T"},
    ),
    "a code outside the range": (
        "1-576",
        ["263G", "1000R"],
        [263, *(p for p in range(1, 577) if p != 263)],
        {263: "G"},
    ),
}


@pytest.fixture(scope="module", params=list(ROWS))
def aimed(request: pytest.FixtureRequest, tmp_path_factory: pytest.TempPathFactory):
    coverage, tokens, order, variants = ROWS[request.param]
    (profile,) = _profiles(tmp_path_factory.mktemp("aimed"), _row("a", coverage, *tokens))
    return profile, order, variants


def test_a_row_is_its_variants_as_listed_then_its_range_in_order(aimed) -> None:
    profile, order, _ = aimed
    assert list(profile.observations) == order


def test_a_row_covers_the_positions_it_observes(aimed) -> None:
    profile, order, _ = aimed
    assert profile.covered_positions == set(order)


def test_a_row_s_covered_positions_are_added_one_by_one_in_its_order(aimed) -> None:
    profile, order, _ = aimed
    added: set[int] = set()
    for position in order:
        added.add(position)
    assert list(profile.covered_positions) == list(added)


def test_a_position_a_row_does_not_list_is_the_reference(aimed) -> None:
    profile, order, variants = aimed
    unlisted = [p for p in order if p not in variants]
    assert [profile.observations[p] for p in unlisted] == [_reference(p) for p in unlisted]


def test_a_position_a_row_lists_is_its_base(aimed) -> None:
    profile, _, variants = aimed
    listed = {p: dict(profile.observations[p].alleles) for p in variants}
    assert listed == {p: {base: 1.0} for p, base in variants.items()}


def test_a_listed_position_s_source_is_the_file_not_the_reference(aimed) -> None:
    profile, _, variants = aimed
    assert {profile.observations[p].source for p in variants} <= {"HSD"}


def test_each_observation_is_kept_at_its_own_position(aimed) -> None:
    profile, _, _ = aimed
    assert [obs.position for obs in profile.observations.values()] == list(profile.observations)


def test_the_one_sample_reading_is_the_same_profile(tmp_path: Path) -> None:
    path = tmp_path / "rows.hsd"
    path.write_text(_row("a", HVS, "16519C", "263G", "1000R") + "\n")
    (sample,) = HSDAdapter().extract_profiles(str(path))
    one = HSDAdapter().extract_profile(str(path))
    assert sample.profile is not None
    assert list(one.observations.items()) == list(sample.profile.observations.items())


# --- deletions are still placed by the row's own range ---


def test_a_deletion_written_5_prime_leaves_the_reference_where_it_was_written(
    tmp_path: Path,
) -> None:
    (profile,) = _profiles(tmp_path, _row("a", FULL, "8272-8280d"))
    assert profile.observations[8272] == _reference(8272)


def test_a_deletion_written_5_prime_is_moved_within_a_whole_range(tmp_path: Path) -> None:
    (profile,) = _profiles(tmp_path, _row("a", FULL, "8272-8280d"))
    deleted = sorted(p for p, obs in profile.observations.items() if obs.major_allele == DELETED)
    assert deleted == list(range(8281, 8290))


def test_a_deletion_is_not_moved_out_of_a_row_s_range(tmp_path: Path) -> None:
    (profile,) = _profiles(tmp_path, _row("a", "8000-8284", "8272-8280d"))
    deleted = sorted(p for p, obs in profile.observations.items() if obs.major_allele == DELETED)
    assert deleted == list(range(8276, 8285))


def test_a_deletion_is_not_moved_over_a_position_the_row_leaves_unclear(
    tmp_path: Path,
) -> None:
    (profile,) = _profiles(tmp_path, _row("a", FULL, "8272-8280d", "8283N"))
    deleted = sorted(p for p, obs in profile.observations.items() if obs.major_allele == DELETED)
    assert deleted == list(range(8274, 8283))


def test_the_row_after_a_narrow_range_moves_its_deletion_by_its_own(tmp_path: Path) -> None:
    _, second = _profiles(
        tmp_path, _row("a", "8000-8284", "8272-8280d"), _row("b", FULL, "8272-8280d")
    )
    deleted = sorted(p for p, obs in second.observations.items() if obs.major_allele == DELETED)
    assert deleted == list(range(8281, 8290))


# --- a range is read for each row, whatever the rows before it had ---


def test_rows_of_different_ranges_each_keep_their_own(tmp_path: Path) -> None:
    first, second, third = _profiles(
        tmp_path, _row("a", "1-576"), _row("b", FULL), _row("c", "1-576")
    )
    assert list(first.observations) == list(range(1, 577))
    assert list(second.observations) == EVERY_BASE
    assert list(third.observations) == list(range(1, 577))


def test_more_ranges_than_are_kept_are_each_read_right(tmp_path: Path) -> None:
    ends = [*range(100, 100 + hsd.RANGES_KEPT + 3), 100, 101]
    profiles = _profiles(tmp_path, *(_row(f"s{i}", f"1-{end}") for i, end in enumerate(ends)))
    assert [list(p.observations) for p in profiles] == [list(range(1, end + 1)) for end in ends]


@pytest.mark.parametrize("spelling", ["1-16569;", '"1-16569"', " 1 - 16569 ", "1-3106;3107-16569"])
def test_a_range_spelled_another_way_is_the_same_range(tmp_path: Path, spelling: str) -> None:
    first, second = _profiles(tmp_path, _row("a", FULL), _row("b", spelling))
    assert list(second.observations) == list(first.observations)


def test_a_range_that_cannot_be_read_is_refused_each_time(tmp_path: Path) -> None:
    path = tmp_path / "rows.hsd"
    rows = [_row("a", "1-99999"), _row("b", FULL), _row("c", "1-99999")]
    path.write_text("".join(row + "\n" for row in rows))
    samples = list(HSDAdapter().extract_profiles(str(path)))
    assert [sample.profile is None for sample in samples] == [True, False, True]
    assert samples[0].error == samples[2].error


def test_windows_line_ends_read_as_unix_ones(tmp_path: Path) -> None:
    rows = [_row("a", FULL, "73G", "249d"), _row("b", HVS, "263G")]
    unix = _profiles(tmp_path, *rows)
    windows = _profiles(tmp_path, *rows, newline="\r\n")
    assert [list(p.observations.items()) for p in windows] == [
        list(p.observations.items()) for p in unix
    ]
