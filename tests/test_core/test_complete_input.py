"""What counts as complete input, and the branch test it is given (TASKS.md A42).

The floors are the ones the owner's decision of 2026-12-30 was measured with (TASKS.md A42):
at least 0.99 of the genome shown and, for reads, a mean depth of at least 15. The branch
test is hand-worked on counts: more strong sites for the branch than against, and at least
one.
"""

from __future__ import annotations

import pytest

from evehap.core.branch_evidence import BranchEvidence
from evehap.core.complete_input import (
    MIN_COMPLETE_COVERAGE,
    MIN_COMPLETE_READ_DEPTH,
    is_complete,
    profile_is_complete,
)
from evehap.core.profile import READS_FORMAT, AlleleObservation, AlleleProfile
from evehap.core.profile_facts import profile_facts
from evehap.core.roots import rcrs_sequence


def test_the_coverage_floor_is_the_measured_one():
    assert MIN_COMPLETE_COVERAGE == 0.99


def test_the_read_depth_floor_is_the_measured_one():
    assert MIN_COMPLETE_READ_DEPTH == 15.0


def test_a_whole_sequence_is_complete():
    assert is_complete(reads=False, coverage=1.0, depth=None)


def test_a_sequence_at_the_coverage_floor_is_complete():
    assert is_complete(reads=False, coverage=0.99, depth=None)


def test_a_sequence_under_the_coverage_floor_is_not_complete():
    assert not is_complete(reads=False, coverage=0.9899, depth=None)


def test_input_that_is_not_reads_is_not_asked_its_depth():
    assert is_complete(reads=False, coverage=1.0, depth=2.0)


def test_reads_at_the_depth_floor_are_complete():
    assert is_complete(reads=True, coverage=1.0, depth=15.0)


def test_reads_under_the_depth_floor_are_not_complete():
    assert not is_complete(reads=True, coverage=1.0, depth=14.9)


def test_reads_without_a_depth_are_not_complete():
    assert not is_complete(reads=True, coverage=1.0, depth=None)


def test_deep_reads_under_the_coverage_floor_are_not_complete():
    assert not is_complete(reads=True, coverage=0.5, depth=100.0)


def _whole(source_format: str, depth: int | None) -> AlleleProfile:
    """The rCRS at every position, each observation at ``depth``."""
    profile = AlleleProfile("s", source_format)
    for position, base in enumerate(rcrs_sequence(), start=1):
        profile.add_observation(AlleleObservation(position, base, {base: 1.0}, depth))
    return profile


@pytest.mark.parametrize(("depth", "complete"), [(15, True), (14, False)])
def test_reads_are_complete_by_the_depth_their_facts_give(depth, complete):
    """The facts are read once for the whole call (TASKS.md R15); the answer is the one
    the profile's own mean depth gives."""
    profile = _whole(READS_FORMAT, depth)
    assert profile_is_complete(profile, profile_facts(profile)) is complete


@pytest.mark.parametrize("depth", [15, 14])
def test_reads_are_complete_alike_with_their_facts_and_without(depth):
    profile = _whole(READS_FORMAT, depth)
    assert profile_is_complete(profile, profile_facts(profile)) is profile_is_complete(profile)


def test_the_facts_of_another_profile_are_refused():
    profile, other = _whole(READS_FORMAT, 20), _whole(READS_FORMAT, 2)
    with pytest.raises(ValueError, match="another profile"):
        profile_is_complete(profile, profile_facts(other))


def test_a_profile_that_is_not_reads_is_not_read_for_its_depth(monkeypatch):
    """A complete sequence is 16,569 observations with no depth: they are not walked to
    find that out (TASKS.md R15, R20)."""
    profile = _whole("FASTA", None)

    def walked(self):
        raise AssertionError("the observations were read for a depth nothing asks")

    monkeypatch.setattr(AlleleProfile, "mean_depth", walked)
    assert profile_is_complete(profile)


@pytest.mark.parametrize(
    ("support", "weak", "conflict", "supported"),
    [
        # nothing against: one strong site is enough, as on any input
        (1, 0, 0, True),
        (0, 0, 0, False),
        (1, 1, 0, False),
        # more for than against
        (2, 0, 1, True),
        (3, 0, 2, True),
        (5, 0, 4, True),
        # as many against as for, or more
        (1, 0, 1, False),
        (2, 0, 2, False),
        (2, 0, 3, False),
        # a weak site for the branch is not counted: 1 strong against 1, 2 strong against 1
        (3, 2, 1, False),
        (4, 2, 1, True),
    ],
)
def test_on_complete_input_a_branch_needs_more_strong_sites_for_than_against(
    support, weak, conflict, supported
):
    evidence = BranchEvidence(support=support, conflict=conflict, unobserved=0, weak_support=weak)
    assert evidence.is_supported_when_complete is supported


@pytest.mark.parametrize(("support", "conflict"), [(2, 1), (3, 2), (5, 4)])
def test_the_standing_test_still_asks_three_for_beside_one_against(support, conflict):
    """The same counts under the rule for input that is not complete (TASKS.md A1)."""
    assert not BranchEvidence(support=support, conflict=conflict, unobserved=0).is_supported
