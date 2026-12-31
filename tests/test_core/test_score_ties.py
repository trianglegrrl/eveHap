"""Nodes whose scores differ by less than the tie tolerance are ordered by evidence, path
length and name, not by float noise (TASKS.md G15)."""

from __future__ import annotations

import pytest

from evehap.core import native_scorer
from evehap.core.backoff import TIE_TOLERANCE, _tied_names
from evehap.core.classifier import KulczynskiScorer
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.profile import AlleleProfile

#: A score in the middle of the range; the tests offset it by parts of the tolerance
BASE = 0.75


def _tree(names: tuple[str, ...]) -> Phylotree:
    """A root with each named node directly under it (all at one path length)."""
    tree = Phylotree()
    root = PhyloNode(haplogroup="root")
    tree.root = root
    tree.nodes["root"] = root
    for name in names:
        node = PhyloNode(haplogroup=name, parent=root)
        root.children.append(node)
        tree.nodes[name] = node
    return tree


#: The engine ``_ranked`` ranks with; every test here runs once with each (TASKS.md R12)
_engine = {"name": "python"}


@pytest.fixture(autouse=True, params=["python", "rust"])
def _each_engine(request: pytest.FixtureRequest) -> None:
    _engine["name"] = request.param


def _ranked(scored: dict[str, tuple[float, int]]):
    """score_all over a tree whose nodes score as ``scored`` gives (name, score), best first."""
    scorer = KulczynskiScorer(_tree(tuple(scored)))
    lengths = scorer._node_path_lengths()
    entries = [
        (score, evaluated, lengths[name], name) for name, (score, evaluated) in scored.items()
    ]
    if _engine["name"] == "rust":
        # The compiled engine scores and ranks in one call, so scores cannot be fed to its
        # score_all; this is the ranking that call uses, given the scores (R12)
        return [(entries[i][3], entries[i][0]) for i, _ in native_scorer.rank(entries)]

    # Where the Python engine's score_all takes its scores from since R5 (it was
    # score_with_evidence, node by node); the order asserted below is score_all's own
    def node_scores(profile, answers=None):
        return entries

    scorer.engine = "python"
    scorer._node_scores = node_scores  # type: ignore[method-assign]
    profile = AlleleProfile(sample_id="s", source_format="test")
    return scorer.score_all(profile, top_n=len(scored))


def test_a_node_higher_by_less_than_the_tolerance_does_not_outrank_more_evidence():
    ranked = _ranked({"A": (BASE + TIE_TOLERANCE / 2, 3), "B": (BASE, 5)})
    assert [name for name, _ in ranked] == ["B", "A"]


def test_tied_nodes_keep_their_own_scores():
    ranked = _ranked({"A": (BASE + TIE_TOLERANCE / 2, 3), "B": (BASE, 5)})
    assert dict(ranked) == {"A": BASE + TIE_TOLERANCE / 2, "B": BASE}


def test_tied_nodes_of_equal_evidence_are_ordered_by_name():
    ranked = _ranked({"B": (BASE + TIE_TOLERANCE / 2, 4), "A": (BASE, 4)})
    assert [name for name, _ in ranked] == ["A", "B"]


def test_scores_straddling_a_rounding_boundary_are_tied():
    """Rounding to a 1e-9 grid would split these two, 2e-11 apart; grouping does not."""
    ranked = _ranked({"A": (BASE + 0.51 * TIE_TOLERANCE, 3), "B": (BASE + 0.49 * TIE_TOLERANCE, 5)})
    assert [name for name, _ in ranked] == ["B", "A"]


def test_a_node_further_than_the_tolerance_from_the_best_is_not_tied_through_a_middle_one():
    """A chain of near-ties is cut where the back-off cuts it: at the tolerance from the best."""
    ranked = _ranked(
        {
            "A": (BASE + 1.2 * TIE_TOLERANCE, 1),
            "B": (BASE + 0.6 * TIE_TOLERANCE, 2),
            "C": (BASE, 9),
        }
    )
    assert [name for name, _ in ranked] == ["B", "A", "C"]


def test_the_first_group_is_what_the_back_off_takes_as_tied():
    ranked = _ranked(
        {
            "A": (BASE + 1.2 * TIE_TOLERANCE, 1),
            "B": (BASE + 0.6 * TIE_TOLERANCE, 2),
            "C": (BASE, 9),
        }
    )
    assert _tied_names(ranked) == ("B", "A")


def test_the_back_off_measures_ties_from_the_highest_score_not_the_first():
    """The first node may score up to the tolerance below the best; a node the tolerance
    below it is not tied with the best."""
    scores = [("B", BASE + 0.6 * TIE_TOLERANCE), ("A", BASE + 1.2 * TIE_TOLERANCE), ("C", BASE)]
    assert _tied_names(scores) == ("B", "A")
