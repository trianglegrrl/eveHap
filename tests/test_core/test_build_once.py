"""The tree's tables are built with one replay a node (TASKS.md R10).

A node's expected states and the states that spell its sequence come from the same replay
of its path and differ only in where an insertion is placed, so the path is replayed once
and the reference is copied only for a node with an insertion. ``_base_at`` reads one
position without indexing every state of the node.

Each result is compared with the function it replaces, which is kept: ``replay_path``,
``replay_sequence`` and a lookup in ``_by_position``.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import pytest

from evehap.core import branch_evidence, expected
from evehap.core.branch_evidence import _base_at, _by_position, _is_insertion
from evehap.core.expected import replay_path, replay_sequence
from evehap.core.polys import Insertion
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from tests.test_scoring_once import _scorer, _tree

TREES = ("rcrs", "rsrs")


def _build(scorer: KulczynskiScorer) -> None:
    for node in scorer.phylotree.nodes.values():
        scorer.expected_states(node)
        scorer.sequence_states(node)


def _counted(function: Callable[..., Any], calls: list[int]) -> Callable[..., Any]:
    def counting(*args: Any) -> Any:
        calls.append(1)
        return function(*args)

    return counting


def _keys(mutations: tuple) -> set[tuple[int, str]]:
    return {(m.position, m.state_key) for m in mutations}


@pytest.mark.parametrize("tree_type", TREES)
def test_a_path_is_replayed_once_a_node(tree_type: str, monkeypatch: pytest.MonkeyPatch) -> None:
    scorer = _scorer(tree_type)
    replayed: list[int] = []
    monkeypatch.setattr(expected, "_replay", _counted(expected._replay, replayed))
    _build(scorer)
    assert len(replayed) == len(scorer.phylotree.nodes)


@pytest.mark.parametrize("tree_type", TREES)
def test_the_reference_is_copied_only_for_a_node_with_an_insertion(
    tree_type: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    scorer = _scorer(tree_type)
    tree = scorer.phylotree
    with_insertion = sum(
        1
        for node in tree.nodes.values()
        if any(isinstance(m.state, Insertion) for m in tree.expected_mutations(node))
    )
    copied: list[int] = []
    monkeypatch.setattr(
        expected, "_unchanged_reference", _counted(expected._unchanged_reference, copied)
    )
    _build(scorer)
    assert len(copied) == with_insertion


@pytest.mark.parametrize("tree_type", TREES)
def test_expected_states_equal_replay_path(tree_type: str) -> None:
    scorer, tree = _scorer(tree_type), _tree(tree_type)
    theirs = {
        name: _keys(replay_path(node.get_all_expected_mutations(), tree.polarity))
        for name, node in tree.nodes.items()
    }
    assert {name: scorer.expected_states(node) for name, node in tree.nodes.items()} == theirs


@pytest.mark.parametrize("tree_type", TREES)
def test_sequence_states_equal_replay_sequence(tree_type: str) -> None:
    scorer, tree = _scorer(tree_type), _tree(tree_type)
    assert tree.polarity is not None
    theirs = {
        name: _keys(replay_sequence(node.get_all_expected_mutations(), tree.polarity))
        for name, node in tree.nodes.items()
    }
    assert {name: scorer.sequence_states(node) for name, node in tree.nodes.items()} == theirs


def test_some_node_spells_an_insertion_elsewhere_than_it_keys_it() -> None:
    """Else the two comparisons above could not tell the two kinds of state apart (no
    node of the RSRS tree does)."""
    scorer, tree = _scorer("rcrs"), _tree("rcrs")
    assert any(scorer.sequence_states(n) != scorer.expected_states(n) for n in tree.nodes.values())


def test_sequence_states_asked_first_equal_those_asked_second() -> None:
    first, second = _scorer("rcrs"), _scorer("rcrs")
    node = _tree("rcrs").get_haplogroup("L2b3a")
    assert node is not None
    second.expected_states(node)
    assert first.sequence_states(node) == second.sequence_states(node)


@pytest.mark.parametrize("tree_type", TREES)
def test_no_node_has_two_bases_at_one_position(tree_type: str) -> None:
    """What lets ``_base_at`` stop at the first state it finds at a position."""
    scorer, tree = _scorer(tree_type), _tree(tree_type)
    twice = [
        name
        for name, node in tree.nodes.items()
        if len(_by_position(scorer.expected_states(node)))
        != sum(1 for p, k in scorer.expected_states(node) if not _is_insertion(p, k))
    ]
    assert twice == []


def test_base_at_does_not_index_every_state(monkeypatch: pytest.MonkeyPatch) -> None:
    indexed: list[int] = []
    monkeypatch.setattr(branch_evidence, "_by_position", _counted(_by_position, indexed))
    _base_at({(73, "G"), (263, "G")}, 73)
    assert indexed == []


def test_base_at_gives_the_state_at_the_position() -> None:
    assert _base_at({(73, "G"), (263, "G")}, 73) == "G"


def test_base_at_gives_a_deletion_at_the_position() -> None:
    assert _base_at({(73, "G"), (249, "-")}, 249) == "-"


def test_base_at_gives_the_reference_where_no_state_is() -> None:
    assert _base_at({(73, "G")}, 152) == rcrs_sequence()[151]


def test_base_at_passes_an_insertion_at_the_position() -> None:
    assert _base_at({(315, ".1C")}, 315) == rcrs_sequence()[314]


def test_base_at_finds_the_base_beside_an_insertion_at_the_position() -> None:
    assert _base_at({(315, ".1C"), (315, "T")}, 315) == "T"


@pytest.mark.parametrize("tree_type", TREES)
def test_base_at_equals_the_indexed_lookup_on_every_node(tree_type: str) -> None:
    scorer, tree = _scorer(tree_type), _tree(tree_type)
    rcrs = rcrs_sequence()
    differing = []
    for name, node in tree.nodes.items():
        states = scorer.expected_states(node)
        by_position = _by_position(states)
        for pos in {p for p, _ in states}:
            if _base_at(states, pos) != by_position.get(pos, rcrs[pos - 1]):
                differing.append((name, pos))
    assert differing == []
