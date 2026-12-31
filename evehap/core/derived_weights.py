"""Mutation weights derived from a tree's own branch counts (TASKS.md A35, A37).

A mitoLeaf JSON tree comes without a weights file, and it is downloaded, in any version, so
none can be bundled for it. Scored with every mutation weighing the same, a node that
explains one mutation fewer and misses none beats the node that explains one more and
misses one, however common the missed mutation is. The bundled PhyloTree trees do not have
that fault: Haplogrep's weights files make a mutation found on many branches weigh little.

The weight of a mutation written on ``n`` branches of a tree whose most repeated mutation
is written on ``n_max`` is::

    w = 10 - 9 * ln(n) / ln(n_max)

rounded half up to hundredths and then to tenths: 10 for a mutation on one branch, 1 for
the most repeated one. This is the rule Haplogrep's bundled files follow (they do not state
it): counting each poly of the bundled tree as written, it gives 5,269 of the 5,270 weights
of ``weights-rcrs.txt``, 4,560 of 4,560 of ``weights-rcrs17.txt`` and 4,555 of the 4,588 of
``weights-rsrs.txt`` (``docs/design/mitoleaf-weights.md``,
``tests/test_core/test_derived_weights.py``).

What is counted is the poly as written, as in those files: a mutation and its reversal are
two polys with a count each (``152C`` and ``152C!``, or mitoLeaf's ``T152``), and a poly
that is never scored (``16519Y``) is counted too, so it can be the tree's most repeated.
"""

import hashlib
import math
from collections import Counter
from decimal import ROUND_HALF_UP, Decimal
from typing import TYPE_CHECKING

from evehap.core.mitoleaf_polys import returns_to_base
from evehap.core.polys import Deletion, Mutation

if TYPE_CHECKING:
    from evehap.core.phylotree import Phylotree

#: The weight of a mutation written on one branch: the top of Haplogrep's range
HEAVIEST_WEIGHT = 10.0
#: The weight of the tree's most repeated mutation: the bottom of Haplogrep's range
LIGHTEST_WEIGHT = 1.0
#: The first line of the derived table as text (``weights_text``), hashed with it: a change
#: to the rule changes this line, so ``weights_sha256`` never names two rules alike
RULE = "# evehap derived weights 1: 10 - 9*ln(n)/ln(n_max), half up to 0.01 then to 0.1"

_HUNDREDTH = Decimal("0.01")
_TENTH = Decimal("0.1")


def weight_keys(mutation: Mutation) -> tuple[str, ...]:
    """What a poly is counted under: the weights-file spelling of the state it sets
    (``73G``, ``8281d``, ``573.1C``), which is the key the scorer looks a state's weight up
    by; a deletion of a range counts for each of its positions, as a state is kept for
    each. A back mutation, a mitoLeaf return to the reference base (``A263``) and an
    unscored poly are counted under their own text: none is a state a node expects."""
    state = mutation.state
    if state is None or mutation.is_backmutation or returns_to_base(mutation):
        return (mutation.notation or repr(mutation),)
    if isinstance(state, Deletion):
        return tuple(f"{pos}d" for pos in range(state.position, state.end + 1))
    return (state.poly,)


def branch_counts(phylotree: "Phylotree") -> Counter[str]:
    """How many times each poly is written in the tree, by ``weight_keys``. A poly written
    twice on one branch counts twice, as a line of a weights file would."""
    counts: Counter[str] = Counter()
    for node in phylotree.nodes.values():
        for mutation in node.defining_mutations:
            counts.update(weight_keys(mutation))
    return counts


def weight_of(count: int, most: int) -> float:
    """The weight of a mutation written ``count`` times in a tree whose most repeated one
    is written ``most`` times; ``HEAVIEST_WEIGHT`` for every mutation of a tree that
    repeats none.

    Raises:
        ValueError: If ``count`` is under 1 or over ``most``
    """
    if not 1 <= count <= most:
        raise ValueError(f"a count of {count} is not between 1 and the largest, {most}")
    if most == 1:
        return HEAVIEST_WEIGHT
    span = HEAVIEST_WEIGHT - LIGHTEST_WEIGHT
    exact = HEAVIEST_WEIGHT - span * math.log(count) / math.log(most)
    hundredths = Decimal(repr(exact)).quantize(_HUNDREDTH, rounding=ROUND_HALF_UP)
    return float(hundredths.quantize(_TENTH, rounding=ROUND_HALF_UP))


def derive_weights(phylotree: "Phylotree") -> dict[str, float]:
    """Each counted poly's weight, from the tree's own counts; empty for a tree without a
    poly."""
    counts = branch_counts(phylotree)
    most = max(counts.values(), default=0)
    by_count = {count: weight_of(count, most) for count in set(counts.values())}
    return {key: by_count[count] for key, count in counts.items()}


def weights_text(weights: dict[str, float]) -> str:
    """A derived table as the text of a weights file, the same for the same table: ``RULE``,
    then a line ``MUTATION<tab>WEIGHT`` for each mutation in code-point order, the weight
    with one decimal."""
    lines = [f"{key}\t{weights[key]:.1f}" for key in sorted(weights)]
    return "\n".join([RULE, *lines]) + "\n"


def weights_sha256(weights: dict[str, float]) -> str:
    """The sha256 of ``weights_text(weights)`` in UTF-8, as hex: what a row's
    ``weights_sha256`` records for a tree scored with derived weights."""
    return hashlib.sha256(weights_text(weights).encode("utf-8")).hexdigest()
