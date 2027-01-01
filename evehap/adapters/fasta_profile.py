"""A FASTA record's profile from the columns where it differs from the reference
(TASKS.md R13).

A record is nearly all reference: of a genome's 16,569 positions about 30 differ. The
reader this replaces (``FASTAAdapter._walk_alignment``, kept as the reference reader,
``evehap.adapters.fasta_switch``) made an ``AlleleObservation`` for every position of
every record, then asked each for its alleles to find the deletions and the ambiguity
codes. Here:

- the reference's own observations are made once a process and shared by every profile
  (``_shared``). An ``AlleleObservation`` cannot change: it is frozen and
  its alleles are a read-only mapping. The dictionary that holds them never leaves this
  module: each profile starts from its own copy of it, or of a part of it, so adding to
  or dropping from one profile's observations changes no other's;
- a record's columns are compared and only those that differ are read, by the rule the
  reference reader has for every column (``_observation``);
- a deletion or a code can only be at such a column, so deletions are placed, and mixed
  sites looked for, only in a record that has one.

The result is the reference reader's profile, attribute for attribute and in the same
order; ``evehap.adapters.fasta_engines`` holds any record to that. The character rules
are the reference reader's own: a record is upper-cased a character for a character
(``letter_case.upper_case``: a letter such as the sharp s, whose upper case is two letters,
stays itself and is no base; TASKS.md B22), and an aligned record's columns must pair off.
"""

from functools import lru_cache
from itertools import chain
from typing import NamedTuple

from evehap.adapters.deletions import placements_across_codes, right_align_deleted
from evehap.adapters.fasta_columns import (
    ALIGNMENT_GAPS,
    AMBIGUITY_CODES,
    _add_insertions,
    _aligned_span,
    _alleles,
    _end_margins,
)
from evehap.core.letter_case import upper_case
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.shared_observations import register
from evehap.output.result import AMBIGUOUS_BASE

#: A column that differs from the reference: the 1-based position, the reference's base
#: and the record's character, both upper case
Column = tuple[int, str, str]


class _Shared(NamedTuple):
    """The reference's own observations, made once and never changed."""

    #: By position, in position order. Never handed out or changed: a profile takes a
    #: copy (``_reference_part``)
    observations: dict[int, AlleleObservation]
    #: The same, as (position, observation) in position order
    pairs: tuple[tuple[int, AlleleObservation], ...]
    #: For each 0-based reference index, and for the reference's length, how many of
    #: ``pairs`` lie before it (the reference's placeholder N at 3107 has none)
    before: tuple[int, ...]
    #: Every position of the reference in order, with its observation, or None where the
    #: reference has none (3107): the place a record's base there goes (TASKS.md R26).
    #: Never handed out or changed: a profile takes a copy, and only when the record
    #: fills every empty place (``_whole_reference``)
    slotted: dict[int, AlleleObservation | None]
    #: The positions that are None in ``slotted``
    slots: frozenset[int]


class _Marks(NamedTuple):
    """What the differing columns of a record hold."""

    #: Positions written as an ambiguity code
    mixed: set[int]
    #: Whether any position is deleted
    deleted: bool
    #: Whether a position the reference has no observation for was given one
    absent: bool


@lru_cache(maxsize=4)
def _shared(source: str) -> _Shared:
    """The observation of the reference's own base at each position that has one, as
    ``_observation`` makes it for a record that shows that base."""
    pairs: list[tuple[int, AlleleObservation]] = []
    before: list[int] = []
    for position, base in enumerate(rcrs_sequence().upper(), start=1):
        before.append(len(pairs))
        obs = _observation(position, base, base, source)
        if obs is not None:
            # found now, so that nothing is ever written to a shared observation
            _ = obs.major_allele
            pairs.append((position, obs))
    before.append(len(pairs))
    observations = dict(pairs)
    # classifying reads a profile only where it is not these (TASKS.md R20)
    register(source, observations)
    slotted = {position: observations.get(position) for position in range(1, len(before))}
    slots = frozenset(slotted.keys() - observations.keys())
    return _Shared(observations, tuple(pairs), tuple(before), slotted, slots)


def reads_reference(aligned_ref: str, rotation: int) -> bool:
    """Whether ``aligned_ref`` is the bundled reference started at index ``rotation``,
    with gaps: the reference whose observations are shared."""
    reference = rcrs_sequence()
    if not 0 <= rotation < len(reference):
        return False
    return aligned_ref.replace("-", "").upper() == reference[rotation:] + reference[:rotation]


def differing_bases(ref: str, sample: str) -> int:
    """``FASTAAdapter._count_naive_differences`` for two sequences of ASCII characters,
    whose upper case is then their characters' upper case one by one."""
    columns = zip(ref.upper(), upper_case(sample), strict=False)
    return sum(1 for a, b in columns if a != b and b not in AMBIGUITY_CODES)


def aligned_profile(
    aligned_ref: str,
    aligned_sample: str,
    sample_id: str,
    source: str,
    rotation: int = 0,
    fragment: bool = False,
    unknown: frozenset[int] = frozenset(),
) -> AlleleProfile:
    """The profile ``FASTAAdapter._extract_variants_from_alignment`` gives for a sample
    aligned to the bundled reference (``reads_reference``), with the same arguments."""
    span = _aligned_span(aligned_ref, aligned_sample) if fragment else (0, len(aligned_ref))
    length = len(aligned_ref) - aligned_ref.count("-")
    changed, inserted = _walk(aligned_ref, aligned_sample, span, rotation, length)
    margins = _end_margins(aligned_ref, aligned_sample, span, rotation) if fragment else set()
    profile = AlleleProfile(sample_id=sample_id, source_format=source)
    profile.mixed_site_warning = AMBIGUOUS_BASE
    # The alignment shows every inserted base, so no insertion means none
    profile.observes_insertions = True
    first, last = span
    lo, hi = _bases_before(aligned_ref, first), _bases_before(aligned_ref, last + 1) - 1
    observed, marks = _observed(changed, source, lo, hi, rotation, length)
    _finish(profile, observed, marks, margins)
    _add_insertions(profile, inserted, margins, length, unknown)
    return profile


def naive_profile(
    ref_sequence: str, sample_sequence: str, sample_id: str, source: str
) -> AlleleProfile:
    """The profile ``FASTAAdapter._extract_variants_naive`` gives for a sample read
    position by position against the bundled reference, with the same arguments."""
    profile = AlleleProfile(sample_id=sample_id, source_format=source)
    profile.mixed_site_warning = AMBIGUOUS_BASE
    # An unaligned sequence of rCRS length with few differences has no insertion.
    # A gapped (pre-aligned) one may have had its insertion columns removed.
    profile.observes_insertions = not any(gap in sample_sequence for gap in ALIGNMENT_GAPS)
    columns = zip(ref_sequence.upper(), upper_case(sample_sequence), strict=False)
    changed = [
        (index + 1, ref_base, sample_base)
        for index, (ref_base, sample_base) in enumerate(columns)
        if ref_base != sample_base
    ]
    length = len(ref_sequence)
    hi = min(length, len(sample_sequence)) - 1
    observed, marks = _observed(changed, source, 0, hi, 0, length)
    _finish(profile, observed, marks, set())
    return profile


def _observed(
    changed: list[Column], source: str, lo: int, hi: int, rotation: int, length: int
) -> tuple[dict[int, AlleleObservation], _Marks]:
    """A profile's own dictionary of what the record shows at the indices ``lo`` to
    ``hi`` of the reference started at ``rotation``, in column order, and what its
    ``changed`` columns hold.

    A base where the reference has no observation (3107) is added last, and the dictionary
    is then made again in column order (``_in_column_order``). A record that is the whole
    reference from position 1 and has such a base starts from a copy of the dictionary
    with a place for it (``_whole_reference``), and is in order as it is filled."""
    shared = _shared(source)
    whole = _whole_reference(shared, changed, source, lo, hi, rotation, length)
    if whole is not None:
        return whole, _put(whole, changed, source)
    observed = _reference_part(shared, lo, hi, rotation, length)
    marks = _put(observed, changed, source)
    if marks.absent:
        observed = _in_column_order(observed, lo, hi, rotation, length)
    return observed, marks


def _whole_reference(
    shared: _Shared,
    changed: list[Column],
    source: str,
    lo: int,
    hi: int,
    rotation: int,
    length: int,
) -> dict[int, AlleleObservation] | None:
    """A copy of ``shared.slotted`` for a record that spans the whole reference from
    position 1 and whose ``changed`` columns give an observation at every position the
    reference has none for, so that no place stays empty once they are put; else None
    (an N at 3107, as nearly every record has, is no changed column)."""
    if lo + rotation != 0 or hi + 1 != length or not shared.slots:
        return None
    filled = {
        position
        for position, ref_base, sample_base in changed
        if position in shared.slots
        and _observation(position, ref_base, sample_base, source) is not None
    }
    if filled != shared.slots:
        return None
    return shared.slotted.copy()  # type: ignore[return-value]


def _bases_before(aligned_ref: str, column: int) -> int:
    """How many reference bases lie in the alignment columns before ``column``."""
    return min(column, len(aligned_ref)) - aligned_ref.count("-", 0, column)


def _walk(
    aligned_ref: str, aligned_sample: str, span: tuple[int, int], rotation: int, length: int
) -> tuple[list[Column], dict[int, str]]:
    """The columns in ``span`` where the sample does not show the reference's base, and
    the bases inserted after each reference position (``FASTAAdapter._walk_alignment``
    says which), by 1-based position on the unrotated reference.

    Raises:
        ValueError: If the two sequences in upper case are not of one length
    """
    first, last = span
    changed: list[Column] = []
    inserted: dict[int, str] = {}
    gaps = 0  # columns so far where the reference has a gap
    columns = zip(aligned_ref.upper(), upper_case(aligned_sample), strict=True)
    for i, (ref_base, sample_base) in enumerate(columns):
        if ref_base == sample_base and ref_base != "-":
            continue
        if ref_base != "-":
            if first <= i <= last:
                changed.append(((i - gaps + rotation) % length + 1, ref_base, sample_base))
            continue
        if i > gaps and sample_base != "-" and first <= i <= last:
            anchor = (i - gaps - 1 + rotation) % length + 1
            inserted[anchor] = inserted.get(anchor, "") + sample_base
        gaps += 1
    return changed, inserted


def _reference_part(
    shared: _Shared, lo: int, hi: int, rotation: int, length: int
) -> dict[int, AlleleObservation]:
    """A new dictionary of the reference's observations at the indices ``lo`` to ``hi``
    (0-based, inclusive) of the reference started at index ``rotation``, in that order."""
    if hi < lo:
        return {}
    pairs, before = shared.pairs, shared.before
    start, stop = lo + rotation, hi + rotation + 1
    if start == 0 and stop == length:
        return shared.observations.copy()
    if stop <= length:
        return dict(pairs[before[start] : before[stop]])
    if start >= length:
        return dict(pairs[before[start - length] : before[stop - length]])
    return dict(chain(pairs[before[start] :], pairs[: before[stop - length]]))


def _observation(
    position: int, ref_base: str, sample_base: str, source: str
) -> AlleleObservation | None:
    """What a record's character (upper case) shows at a position: the rule of
    ``FASTAAdapter._walk_alignment`` and of ``_naive_observation``. None where it says
    nothing: an N or an unknown code, or neither it nor the reference a base (a base at
    rCRS's placeholder N, 3107, is kept: core/tree_spellings.py)."""
    if ref_base not in "ACGT" and sample_base not in "ACGT":
        return None
    alleles = _alleles(sample_base)
    if alleles is None:
        return None
    return AlleleObservation(
        position=position,
        ref_allele=ref_base,
        alleles=alleles,
        depth=None,
        quality=None,
        source=source,
    )


def _put(observed: dict[int, AlleleObservation], changed: list[Column], source: str) -> _Marks:
    """Set in ``observed``, a profile's own dictionary, what each of the ``changed``
    columns shows, dropping the positions where it shows nothing."""
    mixed: set[int] = set()
    deleted = absent = False
    for position, ref_base, sample_base in changed:
        obs = _observation(position, ref_base, sample_base, source)
        if obs is None:
            observed.pop(position, None)
            continue
        if position not in observed:
            absent = True
        observed[position] = obs
        if len(obs.alleles) > 1:
            mixed.add(position)
        elif obs.major_allele == DELETED:
            deleted = True
    return _Marks(mixed, deleted, absent)


def _in_column_order(
    observed: dict[int, AlleleObservation], lo: int, hi: int, rotation: int, length: int
) -> dict[int, AlleleObservation]:
    """``observed`` in the order of the alignment's columns: a position the reference
    has no observation for (3107) was added last and belongs between its neighbours."""
    order = ((index + rotation) % length + 1 for index in range(lo, hi + 1))
    return {position: observed[position] for position in order if position in observed}


def _finish(
    profile: AlleleProfile,
    observed: dict[int, AlleleObservation],
    marks: _Marks,
    margins: set[int],
) -> None:
    """Give ``profile`` the observations of ``observed`` outside ``margins`` as
    ``_placed_deletions`` and ``_add_calls`` do: deletions at their 3'-most placement and
    codes as mixed sites. Without a deleted position nothing is placed, and a deletion
    crosses a code only where there is one; the reference's observations hold neither."""
    placed = observed
    if marks.deleted:
        reference = rcrs_sequence()
        if marks.mixed:
            profile.deletion_placements = placements_across_codes(observed, reference, marks.mixed)
        placed = right_align_deleted(observed, reference, mixed=marks.mixed)
    for position in margins:
        placed.pop(position, None)
    if marks.mixed:
        for position in [p for p, obs in placed.items() if len(obs.alleles) > 1]:
            profile.add_heteroplasmic_site(placed.pop(position), [position])
    profile.observations = placed
    profile.covered_positions = set(placed)
