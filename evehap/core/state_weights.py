"""What a state weighs, for the Kulczynski scorer (``evehap.core.scorer``; moved from
there, TASKS.md I4): a mutation's weight in a weights table, and the weight of a sample's
variants that a node explains.
"""

from collections.abc import Mapping, Sequence

from evehap.core import either
from evehap.core.polys import Insertion
from evehap.core.state_answers import weight_sum

#: A node's expected state as scored: position, state key, the insertion the key names
#: (None for any other key), the state's weight, and whether it is the first state of its
#: event. The states of an insertion or deletion of several bases share one event's weight
#: and are evaluated as one (``evehap.core.indel_events``, TASKS.md A34)
ScoredState = tuple[int, str, Insertion | None, float, bool]
#: A sample's variants, each with its weight in the sample: a deleted position's is its
#: share of the sample's deletion, an insertion state's its share of the sample's insertion
SampleVariants = dict[tuple[int, str], float]


def mutation_weight(
    weights: Mapping[str, float], default: float, position: int, derived: str
) -> float:
    """The weight of the mutation to the state ``derived`` at ``position`` (1-based) in
    ``weights``, which names a mutation as ``73G``; ``default`` if it is not there."""
    # An either state weighs what the state it adds does; with two, their mean
    # (TASKS.md A43). Asked first: a derived table lists the symbol's own text too
    if derived in either.MEMBERS:
        added = [
            mutation_weight(weights, default, position, state)
            for state in either.added_states(position, derived)
        ]
        return weight_sum(added) / len(added) if added else default

    # Standard format: position + derived allele
    mutation_str = f"{position}{derived}"
    if mutation_str in weights:
        return weights[mutation_str]

    # Some weights file entries have format like "8281-8289d" for deletions
    # For deletions (derived="-"), check for deletion range format
    if derived == "-":
        # Try single position deletion
        del_str = f"{position}d"
        if del_str in weights:
            return weights[del_str]

    return default


def found_sample_weight(expected: Sequence[ScoredState], sample_variants: SampleVariants) -> float:
    """Weight of the sample's variants the node expects: the part of the sample weight
    (what fraction of the sample's variants are explained) it explains. Each variant
    at its weight in the sample, which is the node's unless it is part of an insertion
    or deletion of several bases."""
    weight_found_sample = 0.0
    for pos, derived, _, _, _ in expected:
        in_sample = sample_variants.get((pos, derived))
        if in_sample is None and derived in either.MEMBERS:
            in_sample = _explained_weight(sample_variants, pos, derived)
        if in_sample is not None:
            weight_found_sample += in_sample
    return weight_found_sample


def _explained_weight(sample_variants: SampleVariants, pos: int, key: str) -> float | None:
    """The weight in the sample of the variant the either state ``key`` explains at
    ``pos``; None if the sample has none (a sample has one state at a position)."""
    for state in either.added_states(pos, key):
        in_sample = sample_variants.get((pos, state))
        if in_sample is not None:
            return in_sample
    return None
