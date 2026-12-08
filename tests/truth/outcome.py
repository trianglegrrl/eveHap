"""Where a call sits against the node a sample was built from: the one scorer of the truth
tests and the simulation (``tests.truth.simulation``).

- ``EXACT``: the truth, or a node the tree spells identically; also a descendant of the truth
  whose sequence the (perturbed) sample shows at every position where it differs from the truth.
- ``ANCESTOR``: a phylogenetic ancestor of the truth, or a node spelled identically to one.
- ``NA``: no haplogroup.
- ``WRONG``: anything else: another lineage, a descendant the sample does not show, or a name
  the tree does not hold.

Ancestry is read from ``tests.truth.tree`` (the tree is rooted at the mt-MRCA), never from
eveHap's own parser.
"""

from __future__ import annotations

from collections import defaultdict
from enum import Enum
from functools import cache

from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence
from tests.truth.tree import load_tree

NO_CALL_NAMES = frozenset({"", "NA"})


class Outcome(Enum):
    EXACT = "exact"
    ANCESTOR = "ancestor"
    NA = "NA"
    WRONG = "wrong"


def _signature(hap: Haplotype) -> tuple:
    return (hap.substitutions, hap.deletions, hap.insertions)


@cache
def _same_spelling(tree_type: str) -> dict[str, frozenset[str]]:
    """Node -> every node of the tree with the same haplotype (itself included)."""
    by_signature: dict[tuple, set[str]] = defaultdict(set)
    haps = all_haplotypes(tree_type)
    for name, hap in haps.items():
        by_signature[_signature(hap)].add(name)
    return {name: frozenset(by_signature[_signature(hap)]) for name, hap in haps.items()}


@cache
def _lineage(tree_type: str, name: str) -> tuple[str, ...]:
    return tuple(load_tree(tree_type).phylogenetic_ancestors_or_self(name))


def _spellings(tree_type: str, name: str) -> frozenset[str]:
    return _same_spelling(tree_type).get(name, frozenset({name}))


def _base(subs: dict[int, str], pos: int) -> str:
    return subs.get(pos, rcrs_sequence()[pos - 1])


def sample_shows(sample: Haplotype, truth: Haplotype, node: Haplotype) -> bool:
    """True when the sample has ``node``'s state wherever ``node`` differs from ``truth``
    (same deletions and insertions as ``node``, ``node`` fully resolved)."""
    if not node.is_resolved or (node.deletions, node.insertions) != (
        sample.deletions,
        sample.insertions,
    ):
        return False
    truth_subs, node_subs = dict(truth.substitutions), dict(node.substitutions)
    sample_subs = dict(sample.substitutions)
    differing = {
        p for p in set(truth_subs) | set(node_subs) if _base(truth_subs, p) != _base(node_subs, p)
    }
    return all(_base(sample_subs, p) == _base(node_subs, p) for p in differing)


def score_call(
    tree_type: str, truth: str, call: str | None, sample: Haplotype | None = None
) -> Outcome:
    """Place ``call`` against ``truth`` on the tree. ``sample`` is the haplotype the input
    was written from when it is not the truth's own (a perturbed sample)."""
    if call is None or call.strip() in NO_CALL_NAMES:
        return Outcome.NA
    truths = _spellings(tree_type, truth)
    if call in truths:
        return Outcome.EXACT
    if call not in load_tree(tree_type).nodes:
        return Outcome.WRONG
    if any(
        alias in _lineage(tree_type, t) for t in truths for alias in _spellings(tree_type, call)
    ):
        return Outcome.ANCESTOR
    if any(t in _lineage(tree_type, call) for t in truths):
        haps = all_haplotypes(tree_type)
        shown = sample if sample is not None else haps[truth]
        if call in haps and sample_shows(shown, haps[truth], haps[call]):
            return Outcome.EXACT
    return Outcome.WRONG


def levels_above(tree_type: str, truth: str, ancestor: str) -> int:
    """Phylogenetic levels between ``truth`` and its ancestor ``ancestor``."""
    return len(_lineage(tree_type, truth)) - len(_lineage(tree_type, ancestor))
