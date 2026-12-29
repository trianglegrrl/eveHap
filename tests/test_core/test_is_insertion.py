"""``_is_insertion`` answers as the full parse of the key does, without running it on a key
that cannot be an insertion's (TASKS.md R7)."""

from __future__ import annotations

import pytest

from evehap.core import branch_evidence
from evehap.core.branch_evidence import _is_insertion
from evehap.core.polys import Insertion, state_of
from tests.test_scoring_once import _tree

#: Keys by hand: (key, whether polys.state_of reads it as an insertion). The last four start
#: with the insertion's dot and are not insertions.
HAND_KEYS = [
    ("G", False),
    ("-", False),
    ("", False),
    (".1C", True),
    (".2CC", True),
    (".", False),
    (".C", False),
    (".1", False),
    (".1c", False),
]


@pytest.mark.parametrize("key, insertion", HAND_KEYS)
def test_a_key_is_an_insertion_when_the_parse_says_so(key, insertion):
    assert isinstance(state_of(16189, key), Insertion) is insertion


@pytest.mark.parametrize("key, insertion", HAND_KEYS)
def test_is_insertion_answers_as_the_parse_does(key, insertion):
    assert _is_insertion(16189, key) is insertion


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_is_insertion_agrees_with_the_parse_on_every_state_of_a_tree(tree_type):
    tree = _tree(tree_type)
    states = {
        (m.position, m.state_key)
        for node in tree.nodes.values()
        for m in tree.expected_mutations(node)
    }
    wrong = [
        (p, k) for p, k in states if _is_insertion(p, k) != isinstance(state_of(p, k), Insertion)
    ]
    assert wrong == []


def test_a_key_without_the_dot_is_not_parsed(monkeypatch):
    def refuse(position, key):
        raise AssertionError(f"parsed {key!r}")

    monkeypatch.setattr(branch_evidence, "state_of", refuse)
    assert _is_insertion(73, "G") is False
