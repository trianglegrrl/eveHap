"""The node scorer in Rust gives what the Python one gives (TASKS.md R12).

``docs/design/rust-core.md``, "What equal means": for every sample and every node, the
score is equal by the bits of its f64, the evaluated count is equal, and the rank and the
tie group are equal. The Python engine (``EVEHAP_SCORER=python``) is the reference; it is
``KulczynskiScorer._all_node_scores`` and ``rank_scored``, kept until the Rust engine is
proved and reviewed. ``evehap.core.scorer_engines`` compares the two on each profile as the
classifier scores it, so what is compared is what a run scores.

Here: a slice of the golden set on the three bundled trees (the whole set is ``slow``), and
a mitoLeaf tree, which has two scorers. ``scripts/compare_scorer_engines.py`` runs the same
comparison on any input and prints the counts.
"""

from __future__ import annotations

import gzip
import json
import math
import pickle
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest
import yaml

import evehap
from evehap import _core
from evehap.core import scorer as scorer_module
from evehap.core.backoff import TIE_TOLERANCE, _tied_names, best_score
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import READS_FORMAT, AlleleObservation, AlleleProfile
from evehap.core.ranking import Ranking
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import ENGINE_ENV, PYTHON, RUST, default_engine
from evehap.core.scorer_engines import Tally, compare, comparing, rust_answers
from tests.test_core.test_derived_weights import SAMPLE, TREE
from tests.test_scoring_once import _profile, _scorer

GOLDEN = Path(__file__).parent / "fixtures" / "golden" / "1kg_phase3_chrMT_golden.fasta.gz"
TREES = ("rcrs", "rsrs", "rcrs17")
#: The golden set has 129 records (tests/fixtures/golden/README.md)
GOLDEN_RECORDS = 129
#: One record in this many is the fast tier's slice
STEP = 20


CI = Path(__file__).parent.parent / ".github" / "workflows" / "ci.yml"


@pytest.fixture(autouse=True)
def _engine_not_set(monkeypatch: pytest.MonkeyPatch) -> None:
    """Each test here names the engine it needs: CI runs the fast tier once with
    ``EVEHAP_SCORER=python``, and these tests must not take it from there."""
    monkeypatch.delenv(ENGINE_ENV, raising=False)


def _records() -> list[str]:
    with gzip.open(GOLDEN, "rt") as handle:
        return [">" + record for record in handle.read().split(">")[1:]]


def _compared(tmp_path: Path, tree_type: str, step: int) -> Tally:
    """The tally of classifying every ``step``-th golden record on ``tree_type``."""
    path = tmp_path / "slice.fasta"
    path.write_text("".join(_records()[::step]))
    with comparing() as tally:
        rows = evehap.classify(path, tree_type=tree_type)
    assert [row.status for row in rows] == ["ok"] * len(rows)
    return tally


def _mitoleaf(tmp_path: Path) -> Classifier:
    path = tmp_path / "tree.json"
    path.write_text(json.dumps(TREE))
    return Classifier(Phylotree.load(str(path)), reference=rcrs_sequence())


def _reads(depth: float) -> AlleleProfile:
    """``SAMPLE`` of ``tests/test_core/test_derived_weights.py`` at every position, as
    reads of ``depth``."""
    reference = rcrs_sequence()
    carried = {int(poly[:-1]): poly[-1] for poly in SAMPLE}
    profile = AlleleProfile("s1", READS_FORMAT)
    for position in range(1, len(reference) + 1):
        base = carried.get(position, reference[position - 1])
        profile.add_observation(
            AlleleObservation(position, reference[position - 1], {base: 1.0}, depth=depth)
        )
    return profile


# --- the switch -----------------------------------------------------------------------------


def test_the_engine_is_rust_unless_told_otherwise() -> None:
    assert default_engine() == RUST


def test_the_environment_selects_the_python_engine(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv(ENGINE_ENV, "python")
    assert default_engine() == PYTHON


def test_an_empty_engine_variable_is_as_if_unset(monkeypatch: pytest.MonkeyPatch) -> None:
    """``EVEHAP_SCORER= evehap ...`` and a workflow's empty default name no engine."""
    monkeypatch.setenv(ENGINE_ENV, "")
    assert default_engine() == RUST


def test_an_engine_that_does_not_exist_is_refused(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv(ENGINE_ENV, "fortran")
    with pytest.raises(ValueError, match="EVEHAP_SCORER must be rust or python, not 'fortran'"):
        default_engine()


def test_a_scorer_takes_the_engine_named_when_it_is_made(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setenv(ENGINE_ENV, "python")
    assert _mitoleaf(tmp_path)._scorer.engine == PYTHON


def test_the_unweighted_scorer_has_its_weighted_one_s_engine(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setenv(ENGINE_ENV, "python")
    unweighted = _mitoleaf(tmp_path)._low_depth
    assert unweighted is not None and unweighted.engine == PYTHON


@pytest.mark.skipif(not CI.is_file(), reason="needs a source tree")
def test_ci_runs_the_fast_tier_with_the_python_scorer_too() -> None:
    """``docs/design/rust-core.md``, "Two implementations": the fast tier runs on both,
    each in a job of its own (``test`` and ``test-reference``)."""
    jobs = yaml.safe_load(CI.read_text(encoding="utf-8"))["jobs"]
    steps = [*jobs["test"]["steps"], *jobs["test-reference"]["steps"]]
    fast = [step for step in steps if "not slow" in step.get("run", "")]
    assert [step.get("env", {}).get(ENGINE_ENV) for step in fast] == [None, "python"]


# --- equal, node by node --------------------------------------------------------------------


@pytest.mark.parametrize("tree_type", TREES)
def test_no_node_of_a_golden_slice_differs_between_the_engines(
    tmp_path: Path, tree_type: str
) -> None:
    assert _compared(tmp_path, tree_type, STEP).differing == []


def test_the_slice_compares_every_node_of_every_profile_scored(tmp_path: Path) -> None:
    """The comparison is of something: the rCRS tree has 6,381 nodes (TASKS.md R10), one
    of them the root, which is not scored."""
    tally = _compared(tmp_path, "rcrs", STEP)
    assert tally.node_scores == tally.profiles * 6380


def test_the_slice_scores_at_least_each_of_its_records(tmp_path: Path) -> None:
    """129 records, one in 20: 7. A record is scored more than once when its minor
    haplotype is called too."""
    assert _compared(tmp_path, "rcrs", STEP).profiles >= 7


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_no_node_of_the_golden_set_differs_between_the_engines(
    tmp_path: Path, tree_type: str
) -> None:
    assert _compared(tmp_path, tree_type, 1).differing == []


@pytest.mark.slow
def test_the_whole_golden_set_is_compared(tmp_path: Path) -> None:
    assert _compared(tmp_path, "rcrs", 1).profiles >= GOLDEN_RECORDS


def test_a_difference_is_found_when_there_is_one(tmp_path: Path) -> None:
    """The comparison can fail: a Python engine that adds one evaluated state to a node
    is told apart from the Rust one."""
    scorer = _mitoleaf(tmp_path)._scorer
    table_score = scorer._table_score

    def one_more(*args: Any) -> tuple[float, int]:
        score, evaluated = table_score(*args)
        return score, evaluated + 1

    scorer._table_score = one_more  # type: ignore[method-assign,assignment]
    tally = Tally()
    compare(scorer, _reads(30), tally)
    assert len(tally.differing) == len(scorer._tables())


Ranked = list[tuple[str, float]]


def _best_two_swapped(ranked: Ranked) -> Ranked:
    return [ranked[1], ranked[0], *ranked[2:]]


def _emptied(ranked: Ranked) -> Ranked:
    return []


def _best_score_one_ulp_up(ranked: Ranked) -> Ranked:
    name, score = ranked[0]
    return [(name, math.nextafter(score, math.inf)), *ranked[1:]]


def _ranked_altered(tmp_path: Path, alter: Callable[[Ranked], Ranked]) -> tuple[Tally, int]:
    """The tally of a comparison in which only the list the Rust engine hands
    ``score_all`` is altered (``NativeScores.ranked``): every node's score, evaluated
    count, rank and tie group are as they were. With it, how long the list was."""
    scorer = _mitoleaf(tmp_path)._scorer
    native_scores = scorer._native_scores
    lengths = []

    def altered(profile: AlleleProfile, answers: Any = None) -> Any:
        native = native_scores(profile, answers)
        lengths.append(len(native.ranked))
        return native._replace(ranked=alter(list(native.ranked)))

    scorer._native_scores = altered  # type: ignore[method-assign]
    tally = Tally()
    compare(scorer, _reads(30), tally)
    return tally, lengths[0]


def test_the_list_the_rust_engine_returns_has_more_than_two_entries(tmp_path: Path) -> None:
    """The three tests below alter something."""
    assert _ranked_altered(tmp_path, list)[1] > 2


def test_the_returned_list_unaltered_does_not_differ(tmp_path: Path) -> None:
    assert _ranked_altered(tmp_path, list)[0].differing == []


def test_the_returned_list_with_its_best_two_swapped_differs_in_two_entries(
    tmp_path: Path,
) -> None:
    assert _ranked_altered(tmp_path, _best_two_swapped)[0].kinds == {"ranked": 2}


def test_the_returned_list_emptied_differs_in_every_entry(tmp_path: Path) -> None:
    tally, length = _ranked_altered(tmp_path, _emptied)
    assert tally.kinds == {"ranked": length}


def test_the_returned_list_with_one_score_an_ulp_off_differs_in_one_entry(
    tmp_path: Path,
) -> None:
    assert _ranked_altered(tmp_path, _best_score_one_ulp_up)[0].kinds == {"ranked": 1}


def test_a_difference_in_the_returned_list_is_named_in_the_report(tmp_path: Path) -> None:
    differing = _ranked_altered(tmp_path, _best_score_one_ulp_up)[0].differing
    assert [line.split(": ")[:2] for line in differing] == [["s1", "ranked[0]"]]


def test_the_entries_of_the_returned_list_are_counted(tmp_path: Path) -> None:
    tally, length = _ranked_altered(tmp_path, list)
    assert tally.ranked == length


def test_a_difference_in_evaluated_counts_is_counted_as_that_kind(tmp_path: Path) -> None:
    scorer = _mitoleaf(tmp_path)._scorer
    table_score = scorer._table_score

    def one_more(*args: Any) -> tuple[float, int]:
        score, evaluated = table_score(*args)
        return score, evaluated + 1

    scorer._table_score = one_more  # type: ignore[method-assign,assignment]
    tally = Tally()
    compare(scorer, _reads(30), tally)
    assert tally.kinds == {"evaluated": len(scorer._tables())}


# --- the list a run was returned, against the engines' own (R15 review) ----------------------

ENGINES = (RUST, PYTHON)
#: Two samples of ``tests/test_scoring_once.py``: as a VCF, and as a FASTA
F1B, L0A1 = ("F1b", 0, False), ("L0a1", 1, True)


def _returned(monkeypatch: pytest.MonkeyPatch, engine: str, whose: Any) -> tuple[Tally, Ranked]:
    """The tally of one ``score_all`` of an F1b sample, best node only, on the rCRS tree by
    ``engine``, handed the answers of the sample ``whose``; with it, the list returned."""
    monkeypatch.setenv(ENGINE_ENV, engine)
    scorer = _scorer("rcrs")
    answers = scorer.sample_answers(_profile("rcrs", whose))
    with comparing() as tally:
        returned = scorer.score_all(_profile("rcrs", F1B), 1, answers)
    return tally, returned


@pytest.mark.parametrize("engine", ENGINES)
def test_another_sample_s_answers_do_change_the_list_returned(
    monkeypatch: pytest.MonkeyPatch, engine: str
) -> None:
    """The three tests below are of something: an F1b sample scored with an L0a1 sample's
    answers is ranked as L0a1."""
    assert [name for name, _ in _returned(monkeypatch, engine, L0A1)[1]] == ["L0a1"]


@pytest.mark.parametrize("engine", ENGINES)
def test_a_list_returned_from_another_sample_s_answers_differs(
    monkeypatch: pytest.MonkeyPatch, engine: str
) -> None:
    """Both engines given the same wrong answers agree, so the engines' comparison cannot
    see them: the list returned is held to the one made from the profile itself."""
    assert _returned(monkeypatch, engine, L0A1)[0].kinds == {"returned": 1}


@pytest.mark.parametrize("engine", ENGINES)
def test_a_list_returned_from_another_sample_s_answers_is_named_in_the_report(
    monkeypatch: pytest.MonkeyPatch, engine: str
) -> None:
    differing = _returned(monkeypatch, engine, L0A1)[0].differing
    assert [line.split(": ")[:2] for line in differing] == [["s", "returned[0]"]]


@pytest.mark.parametrize("engine", ENGINES)
def test_a_list_returned_from_the_sample_s_own_answers_does_not_differ(
    monkeypatch: pytest.MonkeyPatch, engine: str
) -> None:
    assert _returned(monkeypatch, engine, F1B)[0].differing == []


@pytest.mark.parametrize("engine", ENGINES)
def test_the_entries_of_the_list_a_run_was_returned_are_counted(
    monkeypatch: pytest.MonkeyPatch, engine: str
) -> None:
    """The list is cut to ``top_n``, here 1, and the engines' own is cut to match."""
    assert _returned(monkeypatch, engine, F1B)[0].returned == 1


def test_a_run_of_golden_records_compares_the_lists_it_was_returned(tmp_path: Path) -> None:
    """The slice's 0 differing is of something: every ``score_all`` of a classified record
    has its list compared."""
    assert _compared(tmp_path, "rcrs", STEP).returned > 0


@pytest.mark.parametrize("which", ["_scorer", pytest.param("_low_depth", id="_unweighted")])
def test_both_scorers_of_a_mitoleaf_tree_are_equal_between_the_engines(
    tmp_path: Path, which: str
) -> None:
    scorer = getattr(_mitoleaf(tmp_path), which)
    tally = Tally()
    compare(scorer, _reads(30), tally)
    assert (tally.differing, tally.node_scores) == ([], len(scorer._tables()))


def test_comparing_covers_the_unweighted_twin_of_a_scorer_with_derived_weights(
    tmp_path: Path,
) -> None:
    """A sample that is not shallow reads is scored by the weighted scorer only; the
    comparison scores it with the unweighted one too, so both are proved on it."""
    classifier = _mitoleaf(tmp_path)
    with comparing() as tally:
        classifier.classify(_reads(30))
    assert tally.node_scores == 2 * tally.profiles * len(classifier._scorer._tables())


def test_the_answers_of_the_rust_engine_name_every_node(tmp_path: Path) -> None:
    scorer = _mitoleaf(tmp_path)._scorer
    names = [name for name, _, _ in scorer._tables()]
    assert sorted(rust_answers(scorer, _reads(30))) == sorted(names)


# --- what crosses the boundary --------------------------------------------------------------


def test_the_rust_engine_calls_nothing_per_node_from_python(tmp_path: Path) -> None:
    classifier = _mitoleaf(tmp_path)

    def never(*args: Any) -> tuple[float, int]:
        raise AssertionError("_table_score was called")

    classifier._scorer._table_score = never  # type: ignore[method-assign,assignment]
    assert classifier.classify(_reads(30)).haplogroup == "Ad"


def test_the_python_engine_builds_no_rust_object(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setenv(ENGINE_ENV, "python")
    classifier = _mitoleaf(tmp_path)
    classifier.classify(_reads(30))
    assert classifier._scorer._native is None


def test_the_python_engine_gives_the_same_row(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    by_rust = _mitoleaf(tmp_path).classify(_reads(30))
    monkeypatch.setenv(ENGINE_ENV, "python")
    assert _mitoleaf(tmp_path).classify(_reads(30)) == by_rust


def _tables() -> list[tuple[str, int, tuple[tuple[int, float, bool], ...]]]:
    """Two nodes over three informative states; B expects nothing."""
    return [("A", 2, ((0, 2.0, True), (2, 6.0, True))), ("B", 3, ())]


def test_a_place_outside_the_informative_states_is_a_value_error() -> None:
    with pytest.raises(ValueError, match="node A: a state is at place 2"):
        _core.Scorer(_tables(), 2, TIE_TOLERANCE)


def test_too_few_answers_is_a_value_error() -> None:
    native = _core.Scorer(_tables(), 3, TIE_TOLERANCE)
    with pytest.raises(ValueError, match="carried has 2 entries, and there are 3"):
        native.score([True, None], [None, None, None], 1.0, (0.5, 3))


def test_too_many_sample_weights_is_a_value_error() -> None:
    native = _core.Scorer(_tables(), 3, TIE_TOLERANCE)
    with pytest.raises(ValueError, match="in_sample has 4 entries, and there are 3"):
        native.score([True, None, False], [None, None, None, 1.0], 1.0, (0.5, 3))


def test_an_answer_that_is_not_true_false_or_none_is_a_type_error() -> None:
    native = _core.Scorer(_tables(), 3, TIE_TOLERANCE)
    with pytest.raises(TypeError, match=r"carried\[1\] is neither True, False nor None"):
        native.score([True, 1, False], [None, None, None], 1.0, (0.5, 3))  # type: ignore[list-item]


def test_a_sample_weight_that_is_not_a_float_is_a_type_error() -> None:
    native = _core.Scorer(_tables(), 3, TIE_TOLERANCE)
    with pytest.raises(TypeError, match=r"in_sample\[2\] is neither a float nor None"):
        native.score(
            [True, None, False], [None, None, "heavy"], 1.0, (0.5, 3)  # type: ignore[list-item]
        )


def test_no_reference_evidence_for_a_node_that_expects_nothing_is_a_value_error() -> None:
    native = _core.Scorer(_tables(), 3, TIE_TOLERANCE)
    with pytest.raises(ValueError, match="node B expects nothing and no reference evidence"):
        native.score([True, None, False], [None, None, None], 1.0)


def test_a_tolerance_below_zero_is_a_value_error() -> None:
    with pytest.raises(ValueError, match="tie tolerance must be a finite number"):
        _core.Scorer(_tables(), 3, -1.0)


def test_the_scores_cross_as_one_f64_a_node() -> None:
    """A finds 2 of 8 expected (0.25) and explains 2 of the sample's 4 (0.5): 0.375. B is
    scored by the reference evidence given, 0.5, and explains nothing: 0.25."""
    native = _core.Scorer(_tables(), 3, TIE_TOLERANCE)
    scored = native.score([True, None, False], [2.0, None, None], 4.0, (0.5, 3))
    assert list(memoryview(scored[0]).cast("d")) == [0.375, 0.25]


def test_the_call_hands_back_four_byte_strings_and_no_object_a_node() -> None:
    """R21: the scores, the evaluated counts, the ranked nodes' indices and their tie
    groups; the (name, score) pairs are made in Python as they are read."""
    native = _core.Scorer(_tables(), 3, TIE_TOLERANCE)
    scored = native.score([True, None, False], [2.0, None, None], 4.0, (0.5, 3))
    assert [type(part) for part in scored] == [bytes, bytes, bytes, bytes]


def test_the_ranked_nodes_cross_as_their_indices_best_first() -> None:
    native = _core.Scorer(_tables(), 3, TIE_TOLERANCE)
    scored = native.score([True, None, False], [2.0, None, None], 4.0, (0.5, 3))
    assert list(memoryview(scored[2]).cast("Q")) == [0, 1]


def test_the_ranked_names_are_the_tree_s_own_objects(tmp_path: Path) -> None:
    scorer = _mitoleaf(tmp_path)._scorer
    ranked = scorer._native_scores(_reads(30)).ranked
    own = {name: name for name in scorer.phylotree.nodes}
    assert ranked[0][0] is own[ranked[0][0]]


def test_a_classifier_s_ranking_is_read_as_it_is_needed(tmp_path: Path) -> None:
    """R21: ``ranked`` hands the compiled engine's ranking on, and makes no list of it."""
    assert isinstance(_mitoleaf(tmp_path)._scorer.ranked(_reads(30)), Ranking)


@pytest.mark.parametrize("top_n", [3, 10**6])
def test_score_all_is_a_list_however_many_are_asked_for(tmp_path: Path, top_n: int) -> None:
    assert isinstance(_mitoleaf(tmp_path)._scorer.score_all(_reads(30), top_n=top_n), list)


def test_the_ranking_read_through_is_the_python_engine_s_list(tmp_path: Path) -> None:
    scorer = _mitoleaf(tmp_path)._scorer
    twin = _mitoleaf(tmp_path)._scorer
    twin.engine = PYTHON
    assert list(scorer.ranked(_reads(30))) == twin.score_all(_reads(30), 10**6)


def test_the_python_engine_s_ranking_is_its_list(tmp_path: Path) -> None:
    scorer = _mitoleaf(tmp_path)._scorer
    scorer.engine = PYTHON
    assert scorer.ranked(_reads(30)) == scorer.score_all(_reads(30), 10**6)


def test_a_classifier_s_reading_is_compared_while_comparing(tmp_path: Path) -> None:
    classifier = _mitoleaf(tmp_path)
    with comparing() as tally:
        classifier.classify(_reads(30))
    assert (tally.profiles > 0, tally.returned > 0, tally.differing) == (True, True, [])


def _whole(tmp_path: Path) -> tuple[Ranking, set[str]]:
    """The compiled engine's ranking of a sample on the mitoLeaf tree, and the tree's
    node names."""
    scorer = _mitoleaf(tmp_path)._scorer
    ranking = scorer.ranked(_reads(30))
    if not isinstance(ranking, Ranking):
        raise TypeError("the compiled engine handed back no Ranking")
    return ranking, set(scorer.phylotree.nodes)


def test_the_ranking_s_tied_names_are_the_python_engine_s(tmp_path: Path) -> None:
    ranking, _ = _whole(tmp_path)
    assert _tied_names(ranking) == _tied_names(list(ranking))


def test_the_ranking_s_best_score_is_the_python_engine_s(tmp_path: Path) -> None:
    ranking, _ = _whole(tmp_path)
    assert best_score(ranking) == best_score(list(ranking))


def test_every_ranked_node_s_score_is_read_by_its_name(tmp_path: Path) -> None:
    ranking, _ = _whole(tmp_path)
    assert {name: ranking.score_of(name) for name, _ in ranking} == dict(ranking)


def test_a_node_outside_the_ranking_has_no_score_by_its_name(tmp_path: Path) -> None:
    ranking, nodes = _whole(tmp_path)
    unranked = nodes - {name for name, _ in ranking}
    assert {ranking.score_of(name) for name in unranked} <= {None}


# --- workers --------------------------------------------------------------------------------
#
# ``evehap.workers`` pickles the classifier for its worker processes. A compiled object does
# not travel that way, so the pickled classifier holds none and each process builds its own.
# The classifier here has scored with both its scorers and not classified: one that has
# classified holds its rooting (``Rooting.parents``, a mappingproxy), which could not be
# pickled before R12 either and is not R12's to change.


def _scored(tmp_path: Path) -> Classifier:
    """A mitoLeaf classifier both of whose scorers have scored a sample."""
    classifier = _mitoleaf(tmp_path)
    for scorer in (classifier._scorer, classifier._low_depth):
        assert scorer is not None
        scorer.score_all(_reads(30))
    return classifier


def _copy(classifier: Classifier) -> Classifier:
    copy: Classifier = pickle.loads(pickle.dumps(classifier))  # the test's own bytes
    return copy


def test_a_scorer_that_has_scored_holds_a_rust_object(tmp_path: Path) -> None:
    assert isinstance(_scored(tmp_path)._scorer._native, _core.Scorer)


def test_the_rust_object_itself_cannot_be_pickled(tmp_path: Path) -> None:
    """Why the scorer leaves it out of its state."""
    with pytest.raises(TypeError, match="cannot pickle"):
        pickle.dumps(_scored(tmp_path)._scorer._native)


def test_a_classifier_that_has_scored_can_be_pickled(tmp_path: Path) -> None:
    classifier = _scored(tmp_path)
    assert _copy(classifier).top_n == classifier.top_n


def test_the_pickled_copy_holds_no_rust_object(tmp_path: Path) -> None:
    copy = _copy(_scored(tmp_path))
    assert copy._low_depth is not None
    assert (copy._scorer._native, copy._low_depth._native) == (None, None)


def test_pickling_leaves_the_classifier_its_own_rust_object(tmp_path: Path) -> None:
    classifier = _scored(tmp_path)
    native = classifier._scorer._native
    pickle.dumps(classifier)
    assert classifier._scorer._native is native


@pytest.mark.parametrize("which", ["_scorer", pytest.param("_low_depth", id="_unweighted")])
def test_the_pickled_copy_of_a_classifier_that_has_scored_scores_the_same(
    tmp_path: Path, which: str
) -> None:
    classifier = _scored(tmp_path)
    profile = _reads(30)
    everything = len(classifier.phylotree.nodes)
    assert getattr(_copy(classifier), which).score_all(profile, everything) == getattr(
        classifier, which
    ).score_all(profile, everything)


def test_the_pickled_copy_scores_some_node(tmp_path: Path) -> None:
    """The comparison above is of something."""
    assert _copy(_scored(tmp_path))._scorer.score_all(_reads(30))[0][0] == "Ad"


def test_the_pickled_copy_gives_the_same_row(tmp_path: Path) -> None:
    classifier = _scored(tmp_path)
    copy = _copy(classifier)
    assert copy.classify(_reads(30)) == classifier.classify(_reads(30))


def test_the_unweighted_scorer_builds_its_own_rust_object(tmp_path: Path) -> None:
    """Its tables are not the weighted scorer's, so neither is its Rust object."""
    classifier = _mitoleaf(tmp_path)
    classifier.classify(_reads(30))
    classifier.classify(_reads(2))
    assert classifier._low_depth is not None
    assert classifier._low_depth._native is not classifier._scorer._native


def test_the_module_under_test_is_the_one_the_scorer_uses() -> None:
    assert scorer_module.native_scorer._core is _core
