"""``score_all`` asks whether the sample carries a state once for each distinct state, not
once for each node that expects it, and every score keeps its bits (TASKS.md R5).

The rCRS tree's nodes expect about 200,000 states between them and 5,068 distinct ones.
The scores are compared with ``score_with_evidence``, which scores one node from its own
list of states and is not changed by R5.
"""

from __future__ import annotations

import warnings
from functools import cache
from typing import Any

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.backoff import tie_groups
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from tests.truth.haplotype import haplotype

#: A sample: the node it is made from, the share of positions observed (1 in ``every``; 0 for
#: a variant-only profile read as the reference elsewhere), and whether it shows insertions
Sample = tuple[str, int, bool]

SAMPLES: tuple[Sample, ...] = (
    ("F1b", 0, False),  # as a VCF: variants only
    ("C4a'b'c", 0, True),  # defined by the insertion 2232.1A
    ("H2a2a1", 0, True),  # rCRS itself: no variant, and the node that expects nothing
    ("L0a1", 1, True),  # as a FASTA: every position observed
    ("U5a1", 7, False),  # sparse: one position in seven, no insertion evidence
    ("M7b1a1", 1000, False),  # 16 positions: most nodes are not evaluated at all
)


@cache
def _tree(tree_type: str) -> Phylotree:
    config = TREE_TYPES[tree_type]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return Phylotree.load(str(config["tree"]), str(config["weights"]))


def _scorer(tree_type: str) -> KulczynskiScorer:
    weights = str(TREE_TYPES[tree_type]["weights"])
    return KulczynskiScorer(_tree(tree_type), rcrs_sequence(), weights)


def _profile(tree_type: str, sample: Sample) -> AlleleProfile:
    node, every, insertions = sample
    made = haplotype(tree_type, node)
    rcrs = rcrs_sequence()
    bases = {**dict(made.substitutions), **dict.fromkeys(made.deletions, "-")}
    profile = AlleleProfile("s", "test", assumes_full_coverage=every == 0)
    positions = sorted(bases) if every == 0 else range(every, len(rcrs) + 1, every)
    for pos in positions:
        base = bases.get(pos, rcrs[pos - 1])
        profile.add_observation(AlleleObservation(pos, rcrs[pos - 1], {base: 1.0}))
    if insertions:
        profile.observes_insertions = True
        for anchor, inserted in made.insertions:
            profile.add_insertion(anchor, inserted)
    return profile


def _node_by_node(scorer: KulczynskiScorer, profile: AlleleProfile) -> list[tuple[str, float]]:
    """Every node that scores, each scored from its own states, in ``score_all``'s order:
    by tie group, then more evaluated states, then the shorter path, then name."""
    sample_info = scorer.precompute_sample_info(profile)
    lengths = scorer._node_path_lengths()
    scored = []
    for name, node in scorer.phylotree.nodes.items():
        if name == "root":
            continue
        score, evaluated = scorer.score_with_evidence(profile, node, sample_info)
        if score > 0:
            scored.append((score, evaluated, lengths[name], name))
    scored.sort(key=lambda entry: -entry[0])
    groups = tie_groups([entry[0] for entry in scored])
    ranked = sorted(
        zip(groups, scored, strict=True), key=lambda item: (item[0], -item[1][1], *item[1][2:])
    )
    return [(name, score) for _, (score, _, _, name) in ranked]


def _all(scorer: KulczynskiScorer, profile: AlleleProfile) -> list[tuple[str, float]]:
    return scorer.score_all(profile, top_n=len(scorer.phylotree.nodes))


def test_the_rcrs_tree_has_5068_distinct_scored_states() -> None:
    """Counted from the tree itself, not from the scorer's own table."""
    tree = _tree("rcrs")
    distinct = {
        (m.position, m.state_key)
        for node in tree.nodes.values()
        for m in tree.expected_mutations(node)
    }
    assert len(distinct) == 5068


def _score_all_counted(monkeypatch: pytest.MonkeyPatch) -> tuple[list[str], list[tuple[int, str]]]:
    """``score_all`` of one sample: the samples whose answers were worked out
    (``state_answers``, one pass over the distinct states since R15) and the states asked
    about one at a time (``_carries_state``, which until R15 was that pass)."""
    scorer = _scorer("rcrs")
    profile = _profile("rcrs", ("F1b", 0, False))
    passes: list[str] = []
    asked: list[tuple[int, str]] = []
    state_answers, carries_state = scorer.state_answers, scorer._carries_state

    def counting_pass(sample: AlleleProfile, *apart: Any) -> Any:
        passes.append(sample.sample_id)
        return state_answers(sample, *apart)

    def counting(profile: AlleleProfile, pos: int, key: str, *rest: Any) -> bool | None:
        asked.append((pos, key))
        return carries_state(profile, pos, key, *rest)

    monkeypatch.setattr(scorer, "state_answers", counting_pass)
    monkeypatch.setattr(scorer, "_carries_state", counting)
    scorer.score_all(profile)
    return passes, asked


def test_score_all_works_out_the_sample_s_answers_in_one_pass(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    assert _score_all_counted(monkeypatch)[0] == ["s"]


def test_score_all_asks_about_no_state_once_for_each_node(monkeypatch: pytest.MonkeyPatch) -> None:
    """Not 200,000 questions, one for each node that expects a state: none at all now,
    since the one pass does not ask state by state."""
    assert _score_all_counted(monkeypatch)[1] == []


def test_the_one_pass_answers_for_each_of_the_5068_distinct_states() -> None:
    answers = _scorer("rcrs").state_answers(_profile("rcrs", ("F1b", 0, False)))
    assert len(answers.carried) == 5068


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("sample", SAMPLES, ids=[s[0] for s in SAMPLES])
def test_every_score_and_its_rank_is_the_node_by_node_one(tree_type: str, sample: Sample) -> None:
    """Equal as floats, so equal to the last bit; the order too."""
    scorer = _scorer(tree_type)
    profile = _profile(tree_type, sample)
    assert _all(scorer, profile) == _node_by_node(scorer, profile)


@pytest.mark.parametrize("sample", SAMPLES, ids=[s[0] for s in SAMPLES])
def test_a_sample_scores_some_node(sample: Sample) -> None:
    """The comparison above is of something: no sample here scores nothing."""
    assert _all(_scorer("rcrs"), _profile("rcrs", sample))


def test_a_second_sample_is_not_scored_from_the_first_one_s_answers() -> None:
    scorer = _scorer("rcrs")
    first, second = (_profile("rcrs", s) for s in (("F1b", 0, False), ("L0a1", 1, True)))
    _all(scorer, first)
    assert _all(scorer, second) == _node_by_node(scorer, second)


def _twin_reference_evidence(warmed: bool) -> tuple[float, int]:
    """The reference evidence of an F1b sample by the unweighted twin of the rCRS tree's
    weighted scorer, the twin made after the weighted scorer has worked that sample's
    reference evidence out (``warmed``) or before it has scored anything."""
    scorer = _scorer("rcrs")
    profile = _profile("rcrs", ("F1b", 0, False))
    if warmed:
        scorer._reference_evidence(profile)
    return scorer.unweighted()._reference_evidence(profile)


def test_the_weights_do_move_the_reference_evidence() -> None:
    """The test below is of something: weighted and unweighted, the evidence differs."""
    profile = _profile("rcrs", ("F1b", 0, False))
    assert _scorer("rcrs")._reference_evidence(profile) != _twin_reference_evidence(False)


def test_a_twin_made_from_a_used_scorer_does_not_keep_its_evidence_weights() -> None:
    """``unweighted`` clears the weights of the reference evidence, which the weighted
    scorer builds on its first sample: a twin made later (``scorer_engines.comparing``
    makes its twins so) scores the reference haplogroup as one made first does (R15)."""
    assert _twin_reference_evidence(True) == _twin_reference_evidence(False)
