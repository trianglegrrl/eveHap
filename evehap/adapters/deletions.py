"""Deletions observed in a sample, moved to the placement the tree's are compared at.

Shared by the adapters whose input writes a deletion's position itself (FASTA, VCF);
the placement rule is in ``evehap.core.indels``.
"""

from collections.abc import Set as AbstractSet
from dataclasses import replace

from evehap.core.indels import deletion_runs, right_align_deletion, wrap_position
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation, DeletionReading


def right_align_deleted(
    observed: dict[int, AlleleObservation],
    reference: str,
    absent_is_reference: bool = False,
    unobserved: AbstractSet[int] = frozenset(),
    mixed: AbstractSet[int] = frozenset(),
) -> dict[int, AlleleObservation]:
    """A copy of ``observed`` with each run of deleted positions at its 3'-most placement.

    The aligner may open a gap anywhere in a repeat, and a normalising variant caller
    writes its 5' end (8272-8280 for PhyloTree's 8281-8289d), and may pass 16569 into 1
    (``evehap.core.indels.right_align_deletion``); a run written on both sides of the
    origin is one run (``evehap.core.indels.deletion_runs``). The run moves only across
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
        mixed: Positions of ``observed`` holding an ambiguity code (a FASTA's), not a
            call. One whose bases include the reference base is crossed, as one of its
            readings is that base, and carried with the shift to where the sample's own
            sequence puts it (``_moved_run``); one without stops the run

    Returns:
        New mapping; the positions a run reaches hold ``-``, those it leaves hold the
        reference base (or nothing, with ``absent_is_reference``), and a crossed code
        is at its carried position
    """

    result = dict(observed)
    deleted = [p for p, obs in observed.items() if obs.major_allele == DELETED]
    for first, last in deletion_runs(deleted, len(reference)):
        end = _shifted_end(first, last, observed, reference, absent_is_reference, unobserved, mixed)
        if end == last:
            continue
        removed, placed = _moved_run(observed, reference, first, last, end, absent_is_reference)
        placed.update(_carried_codes(observed, reference, first, last, end, mixed))
        for p in removed:
            del result[p]
        result.update(placed)
    return result


def _shifted_end(
    first: int,
    last: int,
    observed: dict[int, AlleleObservation],
    reference: str,
    absent_is_reference: bool,
    unobserved: AbstractSet[int],
    mixed: AbstractSet[int],
) -> int:
    """Where the run first..last ends once moved 3' across positions the sample shows in
    the reference state, up to its furthest placement; ``last`` if it does not move (an
    unobserved position just before it may belong to the same event)."""

    def plain(position: int) -> bool:
        if position in unobserved:
            return False
        if position in mixed:
            return reference[position - 1] in observed[position].alleles
        if position in observed:
            return not observed[position].is_variant
        return absent_is_reference

    if wrap_position(first - 1, len(reference)) in unobserved:
        return last
    _, furthest = right_align_deletion(first, last, reference)
    end = last
    while end < furthest and plain(wrap_position(end + 1, len(reference))):
        end += 1
    return end


def _moved_run(
    observed: dict[int, AlleleObservation],
    reference: str,
    first: int,
    last: int,
    end: int,
    absent_is_reference: bool,
) -> tuple[set[int], dict[int, AlleleObservation]]:
    """(positions to drop, observations to set) moving the run first..last to end at
    ``end``: vacated positions take the reference base (or are dropped, with
    ``absent_is_reference``), newly reached ones hold the run's deletion."""
    start = first + end - last
    template = observed[first]
    old = {wrap_position(p, len(reference)) for p in range(first, last + 1)}
    new = {wrap_position(p, len(reference)) for p in range(start, end + 1)}
    placed = {p: replace(template, position=p, ref_allele=reference[p - 1]) for p in new - old}
    if absent_is_reference:
        return old - new, placed
    for p in old - new:
        placed[p] = replace(observed[p], alleles={observed[p].ref_allele: 1.0}, other_states=())
    return set(), placed


def _carried_codes(
    observed: dict[int, AlleleObservation],
    reference: str,
    first: int,
    last: int,
    end: int,
    mixed: AbstractSet[int],
) -> dict[int, AlleleObservation]:
    """The codes the run first..last crossed moving to end at ``end``, each at the
    position the sample's sequence puts it once the run is there: ``length`` (the run's)
    before where it was, as the bases between shift by the run. A crossed position the
    run does not reach takes the reference base, unless a code is carried to it."""
    length = last - first + 1
    crossed = [wrap_position(p, len(reference)) for p in range(last + 1, end + 1)]
    reached = {wrap_position(p, len(reference)) for p in range(first + end - last, end + 1)}
    carried = {
        wrap_position(q - length, len(reference)): replace(
            observed[q],
            position=wrap_position(q - length, len(reference)),
            ref_allele=reference[wrap_position(q - length, len(reference)) - 1],
        )
        for q in crossed
        if q in mixed
    }
    placed: dict[int, AlleleObservation] = {
        q: replace(observed[q], alleles={reference[q - 1]: 1.0}, other_states=())
        for q in crossed
        if q in mixed and q not in reached and q not in carried
    }
    placed.update(carried)
    return placed


def placements_across_codes(
    observed: dict[int, AlleleObservation], reference: str, mixed: AbstractSet[int]
) -> list[tuple[DeletionReading, ...]]:
    """For each deletion run whose 3' move crosses a code (``mixed``), its reading at each
    placement it may take, from where it is (5') to its 3'-most: each the same sequence,
    a crossed code carried as ``right_align_deleted`` carries it. The last is the one
    ``right_align_deleted`` gives. Runs crossing no code have no entry."""
    found: list[tuple[DeletionReading, ...]] = []
    deleted = [p for p, obs in observed.items() if obs.major_allele == DELETED]
    for first, last in deletion_runs(deleted, len(reference)):
        end = _shifted_end(first, last, observed, reference, False, frozenset(), mixed)
        crossed = {wrap_position(p, len(reference)) for p in range(last + 1, end + 1)}
        if not crossed & set(mixed):
            continue
        span = [wrap_position(p, len(reference)) for p in range(first, end + 1)]
        readings = []
        for stop in range(last, end + 1):
            reading: DeletionReading = {p: observed.get(p) for p in span}
            if stop != last:
                _, placed = _moved_run(observed, reference, first, last, stop, False)
                placed.update(_carried_codes(observed, reference, first, last, stop, mixed))
                reading.update({p: obs for p, obs in placed.items() if p in reading})
            readings.append(reading)
        found.append(tuple(readings))
    return found
