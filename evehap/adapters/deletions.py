"""Deletions observed in a sample, moved to the placement the tree's are compared at.

Shared by the adapters whose input writes a deletion's position itself (FASTA, VCF);
the placement rule is in ``evehap.core.indels``.
"""

from dataclasses import replace
from typing import AbstractSet, Dict

from evehap.core.indels import deletion_runs, right_align_deletion, wrap_position
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation


def right_align_deleted(
    observed: Dict[int, AlleleObservation],
    reference: str,
    absent_is_reference: bool = False,
    unobserved: AbstractSet[int] = frozenset(),
) -> Dict[int, AlleleObservation]:
    """A copy of ``observed`` with each run of deleted positions at its 3'-most placement.

    The aligner may open a gap anywhere in a repeat, and a normalising variant caller
    writes its 5' end (8272-8280 for PhyloTree's 8281-8289d), and may pass 16569 into 1
    (``evehap.core.indels.right_align_deletion``). The run moves only across
    positions the sample shows in the reference state, so the shift is checked against
    the sample's own sequence: it stops before a substitution or an unobserved position
    (N9b4's deletion, written at 16184, moves to 16187 and stops beside its 16188T), and
    an unobserved position just before the run, which may be part of the same event,
    keeps it where it is.

    Args:
        observed: Observations by position, deleted positions holding ``-``
        reference: Reference sequence (rCRS)
        absent_is_reference: True if a position without an observation is reference
            (a variant-only VCF); its vacated positions are then left without one
        unobserved: Positions the input says nothing usable about

    Returns:
        New mapping; the positions a run reaches hold ``-``, those it leaves hold the
        reference base (or nothing, with ``absent_is_reference``)
    """

    def plain(position: int) -> bool:
        if position in unobserved:
            return False
        if position in observed:
            return not observed[position].is_variant
        return absent_is_reference

    def wrap(position: int) -> int:
        return wrap_position(position, len(reference))

    result = dict(observed)
    deleted = [p for p, obs in observed.items() if obs.major_allele == DELETED]
    for first, last in deletion_runs(deleted):
        _, furthest = right_align_deletion(first, last, reference)
        # An unobserved position just before the run may belong to the same event
        if wrap(first - 1) in unobserved:
            continue
        end = last
        while end < furthest and plain(wrap(end + 1)):
            end += 1
        start = first + end - last
        if start == first:
            continue
        template = observed[first]
        old = set(range(first, last + 1))
        new = {wrap(p) for p in range(start, end + 1)}
        for p in old - new:
            if absent_is_reference:
                del result[p]
            else:
                result[p] = replace(observed[p], alleles={observed[p].ref_allele: 1.0})
        for p in new - old:
            result[p] = replace(template, position=p, ref_allele=reference[p - 1])
    return result
