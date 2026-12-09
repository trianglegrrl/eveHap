"""The scorer's sums do not depend on the order anything was built or listed in (TASKS.md M5).

A float sum taken in another order can differ in its last digit, and a cache half built
when another thread reads it gives that thread a wrong answer.
"""

from __future__ import annotations

import warnings
from functools import cache
from typing import Any

import pytest

from evehap.cli import TREE_TYPES
from evehap.core.phylotree import Phylotree
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer


@cache
def _tree(tree_type: str) -> Phylotree:
    config = TREE_TYPES[tree_type]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return Phylotree.load(str(config["tree"]), str(config["weights"]))


def _weights(tree_type: str) -> str:
    return str(TREE_TYPES[tree_type]["weights"])


class _ReadMidway(KulczynskiScorer):
    """A scorer that reads its sorted informative states the moment the informative set is
    published, as a second thread could between two statements of ``_informative_states``."""

    def __setattr__(self, name: str, value: Any) -> None:
        super().__setattr__(name, value)
        if name == "_informative" and value is not None:
            super().__setattr__("seen_midway", self._ordered_informative())


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_informative_states_are_whole_when_published(tree_type: str) -> None:
    """Once ``_informative`` is set, a reader gets every sorted state, not ``()``: a thread
    that saw the set before the tuple scored the root's reference evidence as 0."""
    scorer = _ReadMidway(_tree(tree_type), rcrs_sequence(), _weights(tree_type))
    final = scorer._ordered_informative()
    assert final
    assert scorer.seen_midway == final
