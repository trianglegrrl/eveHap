"""A profile that is mostly the reference's shared observations is read where it differs,
and gives the facts and answers it gave when all of it was read (TASKS.md R20).

The profiles are a FASTA record and an HSD row as their readers make them, then changed by
hand in the ways that could fool a reading by position: an equal observation that is
another object, a shared object under the wrong key, a base replaced in place, a key added
again last, positions dropped. The expected values do not come from the short reading:

- where a profile differs: a plain loop over its dictionary and the shared one;
- its facts: ``AlleleProfile.get_variants`` and a loop over every observation;
- its answers: ``AlleleProfile.called_allele`` and ``has_insertion``, a state at a time,
  as the scorer asked before R15;
- and for each change, the one value worked by hand that a wrong reading would miss.

``EVEHAP_FASTA`` is unset here: the reference reader shares nothing (the other file).
"""

from __future__ import annotations

from collections.abc import Callable
from functools import cache
from pathlib import Path
from typing import Any

import pytest

from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.hsd import HSDAdapter
from evehap.core import profile_facts as facts_module
from evehap.core import state_answers as answers_module
from evehap.core.classifier import Classifier
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.profile_facts import apart_of, profile_facts
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from evehap.core.shared_observations import differences, shared_for
from evehap.inputs import BUNDLED_REFERENCE
from tests.test_scoring_once import _scorer, _tree

REF = rcrs_sequence()
#: The rCRS's own private variants, so the sequence is one a tree places
VARIANTS = ((73, "G"), (263, "G"), (750, "G"), (1438, "G"), (4769, "G"), (8860, "G"))
KINDS = ("FASTA", "HSD")
TREES = ("rcrs", "rsrs")
#: The run of positions ``_dropped_run`` drops; the rCRS has a base at each
RUN = range(8000, 9500)


def mutated(*changes: tuple[int, str]) -> str:
    """The rCRS with each (position, base) written in."""
    sequence = list(REF)
    for position, base in changes:
        sequence[position - 1] = base
    return "".join(sequence)


def fasta_profile(sequence: str) -> AlleleProfile:
    return FASTAAdapter(reference_path=str(BUNDLED_REFERENCE))._profile("s", sequence)


def hsd_profile(directory: Path, coverage: str, *tokens: str) -> AlleleProfile:
    path = directory / "row.hsd"
    path.write_text("\t".join(["s", coverage, "?", *tokens]) + "\n")
    return HSDAdapter().extract_profile(str(path))


def read(kind: str, directory: Path) -> AlleleProfile:
    """The same sequence as a FASTA record or as an HSD row of the whole range."""
    if kind == "FASTA":
        return fasta_profile(mutated(*VARIANTS))
    return hsd_profile(directory, "1-16569", *(f"{position}{base}" for position, base in VARIANTS))


def _shared(profile: AlleleProfile) -> dict[int, AlleleObservation]:
    found = shared_for(profile.source_format)
    assert found is not None
    return dict(found.observations)


def _as_read(profile: AlleleProfile) -> None:
    pass


def _equal_copy(profile: AlleleProfile) -> None:
    shared = _shared(profile)[7028]
    profile.observations[7028] = AlleleObservation(7028, "C", {"C": 1.0}, source=shared.source)


def _depth(profile: AlleleProfile) -> None:
    profile.observations[7028] = AlleleObservation(7028, "C", {"C": 1.0}, depth=3)


def _mixed(profile: AlleleProfile) -> None:
    profile.observations[2706] = AlleleObservation(2706, "A", {"A": 0.6, "G": 0.4})


def _wrong_key(profile: AlleleProfile) -> None:
    profile.observations[7028] = _shared(profile)[750]


def _other_s_key(profile: AlleleProfile) -> None:
    profile.observations[7028] = AlleleObservation(750, "A", {"G": 1.0})


def _in_place(profile: AlleleProfile) -> None:
    profile.observations[16223] = AlleleObservation(16223, "C", {"T": 1.0})


def _added_last(profile: AlleleProfile) -> None:
    profile.observations[73] = profile.observations.pop(73)


def _dropped_run(profile: AlleleProfile) -> None:
    for position in RUN:
        del profile.observations[position]


CHANGES: dict[str, Callable[[AlleleProfile], None]] = {
    "as read": _as_read,
    "an equal observation that is another object": _equal_copy,
    "the reference's base with a depth": _depth,
    "a mixed site whose major allele is the reference's": _mixed,
    "a shared observation under the wrong key": _wrong_key,
    "an observation of another position": _other_s_key,
    "a base replaced in place": _in_place,
    "a key added again last": _added_last,
    "a run dropped": _dropped_run,
}
EACH = pytest.mark.parametrize("change", CHANGES)
BOTH = pytest.mark.parametrize("kind", KINDS)
EACH_TREE = pytest.mark.parametrize("tree", TREES)


@pytest.fixture(autouse=True)
def _fast_reader(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("EVEHAP_FASTA", raising=False)


def made(kind: str, change: str, directory: Path) -> AlleleProfile:
    profile = read(kind, directory)
    CHANGES[change](profile)
    return profile


@cache
def scorer_of(tree: str) -> KulczynskiScorer:
    return _scorer(tree)


@cache
def classifier_of(tree: str) -> Classifier:
    return Classifier(_tree(tree), reference=REF)


def one_by_one(
    scorer: KulczynskiScorer, profile: AlleleProfile
) -> tuple[list[bool | None], list[bool]]:
    """Every informative state's two answers, each asked of the profile on its own."""
    uses_reference = profile.assumes_full_coverage and scorer.reference is not None
    reference = scorer.reference if uses_reference else None
    carried: list[bool | None] = []
    shows: list[bool] = []
    for pos, key, insertion in scorer._ordered_informative():
        answer = scorer._carries_state(profile, pos, key, insertion, uses_reference)
        carried.append(answer)
        if answer is None:
            shows.append(False)
        elif insertion is not None:
            shows.append(profile.inserted_bases(pos) == "")
        else:
            shows.append(profile.called_allele(pos, reference) == REF[pos - 1])
    return carried, shows


def place(scorer: KulczynskiScorer, position: int) -> int:
    """The place of the first informative state at ``position``."""
    return scorer._states().sites[position][0][0]


# ---------------------------------------------------------------- where a profile differs


@BOTH
@EACH
def test_the_short_reading_is_taken(kind: str, change: str, tmp_path: Path) -> None:
    assert profile_facts(made(kind, change, tmp_path)).apart is not None


@BOTH
@EACH
def test_the_positions_that_differ_are_those_a_loop_finds(
    kind: str, change: str, tmp_path: Path
) -> None:
    profile = made(kind, change, tmp_path)
    shared = _shared(profile)
    by_loop = [p for p, obs in profile.observations.items() if shared.get(p) is not obs]
    found = differences(profile)
    assert found is not None
    assert list(found.own) == by_loop


@BOTH
@EACH
def test_the_positions_not_there_are_those_a_loop_finds(
    kind: str, change: str, tmp_path: Path
) -> None:
    profile = made(kind, change, tmp_path)
    by_loop = [p for p in _shared(profile) if p not in profile.observations]
    found = differences(profile)
    assert found is not None
    assert list(found.absent) == by_loop


@BOTH
def test_a_record_as_read_differs_at_its_variants_alone(kind: str, tmp_path: Path) -> None:
    found = differences(read(kind, tmp_path))
    assert found is not None
    assert found.own == tuple(position for position, _ in VARIANTS)


@BOTH
def test_an_equal_observation_that_is_another_object_differs(kind: str, tmp_path: Path) -> None:
    found = differences(made(kind, "an equal observation that is another object", tmp_path))
    assert found is not None
    assert 7028 in found.own


@BOTH
def test_a_shared_observation_under_the_wrong_key_differs(kind: str, tmp_path: Path) -> None:
    found = differences(made(kind, "a shared observation under the wrong key", tmp_path))
    assert found is not None
    assert 7028 in found.own


@BOTH
def test_a_key_added_again_is_listed_where_the_profile_has_it(kind: str, tmp_path: Path) -> None:
    found = differences(made(kind, "a key added again last", tmp_path))
    assert found is not None
    assert found.own == (263, 750, 1438, 4769, 8860, 73)


@BOTH
def test_a_dropped_run_is_not_there(kind: str, tmp_path: Path) -> None:
    found = differences(made(kind, "a run dropped", tmp_path))
    assert found is not None
    assert found.absent == tuple(RUN)


# ---------------------------------------------------------------- the facts


@BOTH
@EACH
def test_the_variants_are_get_variants(kind: str, change: str, tmp_path: Path) -> None:
    profile = made(kind, change, tmp_path)
    assert list(profile_facts(profile).variants) == profile.get_variants()


@BOTH
@EACH
def test_the_mixed_sites_are_the_heteroplasmic_observations(
    kind: str, change: str, tmp_path: Path
) -> None:
    profile = made(kind, change, tmp_path)
    by_loop = [obs for obs in profile.observations.values() if obs.is_heteroplasmic]
    assert list(profile_facts(profile).mixed) == by_loop


@BOTH
@EACH
def test_the_depths_are_those_of_the_observations_that_have_one(
    kind: str, change: str, tmp_path: Path
) -> None:
    profile = made(kind, change, tmp_path)
    by_loop = [obs.depth for obs in profile.observations.values() if obs.depth is not None]
    assert list(profile_facts(profile).depths) == by_loop


@BOTH
@EACH
def test_the_mean_depth_is_the_profile_s(kind: str, change: str, tmp_path: Path) -> None:
    profile = made(kind, change, tmp_path)
    assert profile_facts(profile).mean_depth == profile.mean_depth()


@BOTH
def test_the_reference_s_base_with_a_depth_has_its_depth_read(kind: str, tmp_path: Path) -> None:
    facts = profile_facts(made(kind, "the reference's base with a depth", tmp_path))
    assert facts.depths == (3,)


@BOTH
def test_a_mixed_site_with_the_reference_s_major_allele_is_mixed(kind: str, tmp_path: Path) -> None:
    facts = profile_facts(
        made(kind, "a mixed site whose major allele is the reference's", tmp_path)
    )
    assert [obs.position for obs in facts.mixed] == [2706]


@BOTH
def test_a_base_replaced_in_place_is_a_variant(kind: str, tmp_path: Path) -> None:
    facts = profile_facts(made(kind, "a base replaced in place", tmp_path))
    assert (16223, "C", "T") in facts.variants


@BOTH
def test_a_variant_is_at_the_key_it_is_held_under(kind: str, tmp_path: Path) -> None:
    facts = profile_facts(made(kind, "an observation of another position", tmp_path))
    assert (7028, "A", "G") in facts.variants


@BOTH
def test_a_variant_added_again_last_is_the_last_variant(kind: str, tmp_path: Path) -> None:
    facts = profile_facts(made(kind, "a key added again last", tmp_path))
    assert facts.variants[-1] == (73, "A", "G")


@BOTH
def test_a_variant_in_a_dropped_run_is_no_variant(kind: str, tmp_path: Path) -> None:
    facts = profile_facts(made(kind, "a run dropped", tmp_path))
    assert [position for position, _, _ in facts.variants] == [73, 263, 750, 1438, 4769]


def test_the_facts_of_another_profile_give_no_positions(tmp_path: Path) -> None:
    facts = profile_facts(read("FASTA", tmp_path))
    with pytest.raises(ValueError, match="of another profile"):
        apart_of(read("FASTA", tmp_path), facts)


def test_positions_found_in_a_dictionary_since_replaced_are_not_used(tmp_path: Path) -> None:
    profile = read("FASTA", tmp_path)
    facts = profile_facts(profile)
    profile.observations = dict(profile.observations)
    assert apart_of(profile, facts) is None


# ---------------------------------------------------------------- the answers


@EACH_TREE
def test_positions_found_in_another_dictionary_are_not_answered_from(
    tree: str, tmp_path: Path
) -> None:
    # the rCRS's own differences (none) given for a sequence with variants
    profile = read("FASTA", tmp_path)
    scorer = scorer_of(tree)
    answers = scorer.state_answers(profile, differences(fasta_profile(REF)))
    assert answers.carried == one_by_one(scorer, profile)[0]


@BOTH
@EACH
@EACH_TREE
def test_each_state_is_carried_as_it_is_state_by_state(
    kind: str, change: str, tree: str, tmp_path: Path
) -> None:
    profile = made(kind, change, tmp_path)
    scorer = scorer_of(tree)
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    assert answers.carried == one_by_one(scorer, profile)[0]


@BOTH
@EACH
@EACH_TREE
def test_each_state_shows_the_reference_as_it_does_state_by_state(
    kind: str, change: str, tree: str, tmp_path: Path
) -> None:
    profile = made(kind, change, tmp_path)
    scorer = scorer_of(tree)
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    assert answers.shows_reference == one_by_one(scorer, profile)[1]


@BOTH
@EACH_TREE
def test_a_shared_observation_under_the_wrong_key_does_not_show_the_reference(
    kind: str, tree: str, tmp_path: Path
) -> None:
    # 750's A at 7028, where the rCRS has C
    profile = made(kind, "a shared observation under the wrong key", tmp_path)
    scorer = scorer_of(tree)
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    assert answers.shows_reference[place(scorer, 7028)] is False


@BOTH
@EACH_TREE
def test_a_base_replaced_in_place_is_carried(kind: str, tree: str, tmp_path: Path) -> None:
    profile = made(kind, "a base replaced in place", tmp_path)
    scorer = scorer_of(tree)
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    assert answers.carried[scorer._states().places[(16223, "T")]] is True


@BOTH
@EACH_TREE
def test_a_state_in_a_dropped_run_has_no_answer(kind: str, tree: str, tmp_path: Path) -> None:
    profile = made(kind, "a run dropped", tmp_path)
    scorer = scorer_of(tree)
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    informative = [position for position in RUN if position in scorer._states().sites]
    assert [answers.carried[place(scorer, position)] for position in informative] == [None] * len(
        informative
    )


@EACH_TREE
def test_a_dropped_run_holds_an_informative_position(tree: str) -> None:
    # 8701: A in the rCRS, G above haplogroup N
    assert 8701 in scorer_of(tree)._states().sites


# The smallest case of a position that is not there: the rCRS with one N


def _one_n() -> AlleleProfile:
    return fasta_profile(mutated((16223, "N")))


def test_the_rcrs_with_one_n_differs_nowhere() -> None:
    found = differences(_one_n())
    assert found is not None
    assert found.own == ()


def test_the_rcrs_with_one_n_lacks_that_position() -> None:
    found = differences(_one_n())
    assert found is not None
    assert found.absent == (16223,)


@EACH_TREE
def test_the_state_at_an_n_has_no_answer(tree: str) -> None:
    profile = _one_n()
    scorer = scorer_of(tree)
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    assert answers.carried[scorer._states().places[(16223, "T")]] is None


@EACH_TREE
def test_the_state_at_an_n_does_not_show_the_reference(tree: str) -> None:
    profile = _one_n()
    scorer = scorer_of(tree)
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    assert answers.shows_reference[scorer._states().places[(16223, "T")]] is False


@EACH_TREE
def test_every_other_state_of_the_rcrs_with_one_n_is_answered(tree: str) -> None:
    profile = _one_n()
    scorer = scorer_of(tree)
    table = scorer._states()
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    unanswered = {
        table.positions[at] for at, answer in enumerate(answers.carried) if answer is None
    }
    # an unaligned record of the rCRS's length shows that nothing is inserted
    assert unanswered == {16223}


# A base where the rCRS has none, and an insertion


def _placeholder_base() -> AlleleProfile:
    return fasta_profile(mutated((3107, "C"), *VARIANTS))


def test_a_base_at_the_placeholder_differs() -> None:
    found = differences(_placeholder_base())
    assert found is not None
    assert 3107 in found.own


def test_a_base_at_the_placeholder_is_a_variant() -> None:
    assert (3107, "N", "C") in profile_facts(_placeholder_base()).variants


def test_a_record_with_a_base_at_the_placeholder_and_one_n_lacks_the_n_s_position() -> None:
    # as many observations as the shared dictionary has, and still one of its positions short
    found = differences(fasta_profile(mutated((3107, "C"), (16223, "N"))))
    assert found is not None
    assert found.absent == (16223,)


def _inserted() -> AlleleProfile:
    """A record with a C inserted after 5899, which the aligner places."""
    sequence = mutated(*VARIANTS)
    return FASTAAdapter(reference_path=str(BUNDLED_REFERENCE), force_alignment=True)._profile(
        "s", sequence[:5899] + "C" + sequence[5899:]
    )


def test_the_record_with_an_insertion_is_read_short() -> None:
    assert profile_facts(_inserted()).apart is not None


@EACH_TREE
def test_an_insertion_is_carried(tree: str) -> None:
    profile = _inserted()
    scorer = scorer_of(tree)
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    assert answers.carried[scorer._states().places[(5899, ".1C")]] is True


@EACH_TREE
def test_the_answers_of_a_record_with_an_insertion_are_those_state_by_state(tree: str) -> None:
    profile = _inserted()
    scorer = scorer_of(tree)
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    assert (answers.carried, answers.shows_reference) == one_by_one(scorer, profile)


# A profile read as the reference where it lists nothing is read in full


def _as_the_reference(directory: Path) -> AlleleProfile:
    profile = read("FASTA", directory)
    profile.assumes_full_coverage = True
    for position in range(1, 400):
        profile.observations.pop(position, None)
    profile.unobserved_positions |= {73}
    return profile


@EACH_TREE
def test_a_profile_read_as_the_reference_is_carried_state_by_state(
    tree: str, tmp_path: Path
) -> None:
    profile = _as_the_reference(tmp_path)
    scorer = scorer_of(tree)
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    assert answers.carried == one_by_one(scorer, profile)[0]


def test_a_profile_read_as_the_reference_is_the_reference_where_it_lists_nothing(
    tmp_path: Path,
) -> None:
    profile = _as_the_reference(tmp_path)
    scorer = scorer_of("rcrs")
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    # 263 is dropped and not marked: the rCRS's A, which the tree's 263G is not
    assert answers.carried[scorer._states().places[(263, "G")]] is False


def test_a_profile_read_as_the_reference_has_no_answer_where_marked_unobserved(
    tmp_path: Path,
) -> None:
    profile = _as_the_reference(tmp_path)
    scorer = scorer_of("rcrs")
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    assert answers.carried[scorer._states().places[(73, "G")]] is None


# ---------------------------------------------------------------- the call


@BOTH
@EACH
@EACH_TREE
def test_the_call_is_the_one_made_reading_everything(
    kind: str, change: str, tree: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    profile = made(kind, change, tmp_path)
    classifier = classifier_of(tree)
    short = classifier.classify(profile)
    monkeypatch.setattr(facts_module, "differences", lambda profile: None)
    assert classifier.classify(profile) == short


@BOTH
def test_one_profile_is_answered_for_two_trees_in_turn(kind: str, tmp_path: Path) -> None:
    profile = made(kind, "a base replaced in place", tmp_path)
    apart = profile_facts(profile).apart
    got = [scorer_of(tree).state_answers(profile, apart).carried for tree in (*TREES, *TREES)]
    assert got == [one_by_one(scorer_of(tree), profile)[0] for tree in (*TREES, *TREES)]


@BOTH
def test_classifying_reads_only_the_observations_that_differ(
    kind: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    profile = read(kind, tmp_path)
    sizes = []
    reading = answers_module._read_observations

    def counted(sites: Any, observations: Any, carried: Any, shows: Any) -> None:
        sizes.append(len(observations))
        reading(sites, observations, carried, shows)

    monkeypatch.setattr(answers_module, "_read_observations", counted)
    classifier_of("rcrs").classify(profile)
    # hotspots are dropped before scoring, so at most the variants written here
    assert sizes == [len(VARIANTS)]
