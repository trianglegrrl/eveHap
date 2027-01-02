"""A sample is asked about the tree's informative states once, and every answer is the one
it gave state by state (TASKS.md R15).

The expected values are worked here from ``AlleleProfile.called_allele`` and
``AlleleProfile.has_insertion``, one state at a time, as the scorer did before R15: the
state's answer, the count of positions shown, and the reference evidence as a loop of
``+=`` in the informative states' order. Floats are compared with ``==``: equal to the bit.
"""

from __future__ import annotations

from collections.abc import Callable
from functools import partial

import pytest

from evehap.core.classifier import Classifier
from evehap.core.profile import AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from evehap.core.shared_observations import Apart
from tests.test_scoring_once import SAMPLES, Sample, _profile, _scorer, _tree

IDS = [sample[0] for sample in SAMPLES]


def _unobserved(tree_type: str) -> AlleleProfile:
    """A variant-only profile with informative positions marked unobserved: every 50th
    without an observation, and one (263) that has an observation all the same."""
    profile = _profile(tree_type, ("F1b", 0, False))
    for position in range(50, 16569, 50):
        if position not in profile.observations:
            profile.mark_unobserved(position)
    profile.mark_unobserved(263)
    return profile


def _unknown_insertions(tree_type: str) -> AlleleProfile:
    """Every position observed, the insertions after 309 and 315 unknown, one at 16193."""
    profile = _profile(tree_type, ("L0a1", 1, True))
    profile.unknown_insertions.update({309, 315})
    profile.add_insertion(16193, "C")
    return profile


PROFILES: dict[str, Callable[[str], AlleleProfile]] = {
    **{sample[0]: partial(_profile, sample=sample) for sample in SAMPLES},
    "unobserved positions": _unobserved,
    "unknown insertions": _unknown_insertions,
}


def _one_by_one(scorer: KulczynskiScorer, profile: AlleleProfile) -> list[bool | None]:
    uses_reference = profile.assumes_full_coverage and scorer.reference is not None
    return [
        scorer._carries_state(profile, pos, key, insertion, uses_reference)
        for pos, key, insertion in scorer._ordered_informative()
    ]


def _evidence_one_by_one(scorer: KulczynskiScorer, profile: AlleleProfile) -> tuple[float, int]:
    """``_reference_evidence`` as it was before R15, with each state asked for again."""
    rcrs = rcrs_sequence()
    uses_reference = profile.assumes_full_coverage and scorer.reference is not None
    total = seen = 0.0
    covered = 0
    for pos, key, insertion in scorer._ordered_informative():
        if scorer._carries_state(profile, pos, key, insertion, uses_reference) is None:
            continue
        weight = scorer._get_mutation_weight(pos, key)
        total += weight
        covered += 1
        if insertion is not None:
            shows = profile.inserted_bases(pos) == ""
        else:
            shows = profile.called_allele(pos, rcrs if uses_reference else None) == rcrs[pos - 1]
        if shows:
            seen += weight
    return (seen / total if total else 0.0), covered


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("name", PROFILES)
def test_each_state_s_answer_is_the_one_given_state_by_state(tree_type: str, name: str) -> None:
    scorer, profile = _scorer(tree_type), PROFILES[name](tree_type)
    assert scorer.state_answers(profile).carried == _one_by_one(scorer, profile)


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("name", PROFILES)
def test_the_reference_evidence_is_the_state_by_state_sum_to_the_bit(
    tree_type: str, name: str
) -> None:
    scorer, profile = _scorer(tree_type), PROFILES[name](tree_type)
    assert scorer._reference_evidence(profile) == _evidence_one_by_one(scorer, profile)


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("name", PROFILES)
def test_the_informative_sites_are_the_positions_answered_for(tree_type: str, name: str) -> None:
    scorer, profile = _scorer(tree_type), PROFILES[name](tree_type)
    answered = zip(scorer._ordered_informative(), _one_by_one(scorer, profile), strict=True)
    expected = {pos for (pos, _, _), carries in answered if carries is not None}
    assert scorer.informative_sites(profile) == len(expected)


@pytest.mark.parametrize("name", PROFILES)
def test_a_scorer_without_a_reference_reads_no_position_as_the_reference(name: str) -> None:
    scorer = KulczynskiScorer(_tree("rcrs"))
    profile = PROFILES[name]("rcrs")
    assert scorer.state_answers(profile).carried == _one_by_one(scorer, profile)


def test_the_profiles_differ_in_what_they_cannot_tell() -> None:
    """The comparisons above are of something: the unanswered states differ by profile."""
    scorer = _scorer("rcrs")
    unanswered = {
        name: scorer.state_answers(make("rcrs")).carried.count(None)
        for name, make in PROFILES.items()
    }
    assert len(set(unanswered.values())) >= 5


def test_an_observation_at_a_position_marked_unobserved_is_still_a_call() -> None:
    """263G is observed and 263 marked unobserved: the state is carried, as
    ``called_allele`` reads an observation before the mark."""
    scorer = _scorer("rcrs")
    place = scorer._states().places[263, "G"]
    assert scorer.state_answers(_unobserved("rcrs")).carried[place] is True


def test_a_position_marked_unobserved_is_not_read_as_the_reference() -> None:
    scorer = _scorer("rcrs")
    profile = AlleleProfile("s", "test", assumes_full_coverage=True)
    profile.mark_unobserved(73)
    place = scorer._states().places[73, "G"]
    assert scorer.state_answers(profile).carried[place] is None


def test_a_weighted_scorer_and_its_unweighted_twin_order_the_states_alike() -> None:
    """The classifier hands one scorer's answers to the other (``informative_sites``)."""
    scorer = _scorer("rcrs")
    assert scorer.unweighted()._ordered_informative() == scorer._ordered_informative()


def _classified(sample: Sample, monkeypatch: pytest.MonkeyPatch) -> list[int]:
    """Classify ``sample`` on rcrs; the positions ``called_allele`` was asked for."""
    classifier = Classifier(_tree("rcrs"), reference=rcrs_sequence())
    profile = _profile("rcrs", sample)
    asked: list[int] = []
    called_allele = AlleleProfile.called_allele

    def counting(self: AlleleProfile, position: int, reference: str | None) -> str | None:
        asked.append(position)
        return called_allele(self, position, reference)

    monkeypatch.setattr(AlleleProfile, "called_allele", counting)
    assert classifier.classify(profile).haplogroup != "NA"
    return asked


@pytest.mark.parametrize("sample", SAMPLES[:4], ids=IDS[:4])
def test_classifying_does_not_ask_about_every_informative_state_again(
    sample: Sample, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Before R15 a sample was asked about each of the 5,068 informative states three
    times (the scores, the informative sites, the reference evidence): over 15,000
    questions. What is left is the back-off asking about the branches it walks."""
    assert len(_classified(sample, monkeypatch)) < 5068


def test_the_answers_are_worked_out_once_a_sample(monkeypatch: pytest.MonkeyPatch) -> None:
    classifier = Classifier(_tree("rcrs"), reference=rcrs_sequence())
    profile = _profile("rcrs", ("F1b", 0, False))
    made = []
    state_answers = KulczynskiScorer.state_answers

    def counting(self: KulczynskiScorer, sample: AlleleProfile, *apart: Apart | None) -> object:
        made.append(sample.sample_id)
        return state_answers(self, sample, *apart)

    monkeypatch.setattr(KulczynskiScorer, "state_answers", counting)
    classifier.classify(profile)
    assert made == ["s"]
