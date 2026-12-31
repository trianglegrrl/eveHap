"""The scoring nodes ranked, read only as far as a reader goes (TASKS.md R21).

``Ranking`` stands where the compiled engine's list of every (name, score) pair stood: the
same pairs in the same order, made when they are read. What ``classify`` reads without
going through them (the first tie group, the highest score, one node's score) is held here
to the readers that do go through them, on hand-made rankings whose answers are worked out
by hand.
"""

from __future__ import annotations

import struct

import pytest

from evehap.core.backoff import TIE_TOLERANCE, _tied_names, best_score
from evehap.core.ranking import Ranking

#: Five nodes in the tables' order, and their scores: C scores nothing
NAMES = ["A", "B", "C", "D", "E"]
SCORES = [0.5, 0.75, 0.0, 0.75 - TIE_TOLERANCE / 2, 0.25]
#: Ranked as ``score_all`` ranks them: D and B are one tie group (D first: say it has more
#: evaluated states, though its score is the lower), then A, then E
ORDER = [3, 1, 0, 4]
GROUPS = [0, 0, 1, 2]
PAIRS = [("D", SCORES[3]), ("B", 0.75), ("A", 0.5), ("E", 0.25)]


def _ranking(order: list[int] = ORDER, groups: list[int] = GROUPS) -> Ranking:
    return Ranking(
        NAMES,
        struct.pack(f"{len(SCORES)}d", *SCORES),
        struct.pack(f"{len(order)}Q", *order),
        struct.pack(f"{len(groups)}Q", *groups),
    )


def test_it_is_as_long_as_the_scoring_nodes() -> None:
    assert len(_ranking()) == 4


def test_its_pairs_are_the_ranked_nodes_in_order() -> None:
    assert list(_ranking()) == PAIRS


def test_a_pair_is_read_by_its_place() -> None:
    assert _ranking()[2] == ("A", 0.5)


def test_a_place_counted_from_the_end_is_read() -> None:
    assert _ranking()[-1] == ("E", 0.25)


def test_a_place_past_the_end_is_an_index_error() -> None:
    with pytest.raises(IndexError):
        _ranking()[4]


def test_a_name_handed_back_is_the_one_given() -> None:
    assert _ranking()[0][0] is NAMES[3]


def test_a_slice_of_part_is_a_list_of_those_pairs() -> None:
    assert _ranking()[1:3] == PAIRS[1:3]


def test_a_slice_of_all_is_the_ranking_itself() -> None:
    ranking = _ranking()
    assert ranking[:10] is ranking


def test_it_equals_the_list_of_its_pairs() -> None:
    assert _ranking() == PAIRS


def test_it_does_not_equal_another_list() -> None:
    assert _ranking() != PAIRS[:3]


def test_an_empty_ranking_is_false() -> None:
    assert not _ranking([], [])


def test_a_ranking_with_a_node_is_true() -> None:
    assert _ranking()


def test_it_is_written_as_the_list_of_its_pairs() -> None:
    assert repr(_ranking()) == repr(PAIRS)


def test_the_tied_names_are_the_first_group_in_order() -> None:
    assert _ranking().tied() == ("D", "B")


def test_the_tied_names_are_those_found_by_going_through_the_pairs() -> None:
    assert _ranking().tied() == _tied_names(PAIRS)


def test_the_best_score_is_the_highest_of_the_first_group_not_the_first() -> None:
    assert _ranking().best() == 0.75


def test_the_best_score_is_that_found_by_going_through_the_pairs() -> None:
    assert _ranking().best() == best_score(PAIRS)


def test_the_best_score_of_an_empty_ranking_is_refused_as_max_refuses_it() -> None:
    with pytest.raises(ValueError):
        _ranking([], []).best()


def test_backoff_reads_the_tied_names_from_a_ranking() -> None:
    assert _tied_names(_ranking()) == ("D", "B")


def test_backoff_reads_the_best_score_from_a_ranking() -> None:
    assert best_score(_ranking()) == 0.75


@pytest.mark.parametrize(("name", "score"), [("A", 0.5), ("D", SCORES[3]), ("E", 0.25)])
def test_a_ranked_node_s_score_is_read_by_its_name(name: str, score: float) -> None:
    assert _ranking().score_of(name) == score


def test_a_node_that_scores_nothing_has_no_score_in_the_ranking() -> None:
    assert _ranking().score_of("C") is None


def test_a_name_that_is_no_node_has_no_score() -> None:
    assert _ranking().score_of("Z") is None


def test_one_group_of_every_node_is_all_tied() -> None:
    assert _ranking(groups=[0, 0, 0, 0]).tied() == ("D", "B", "A", "E")
