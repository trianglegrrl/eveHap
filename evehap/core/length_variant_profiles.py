"""A profile's length-variant windows read as the published alignment
(``evehap.core.length_variants``; TASKS.md A38, A39, B23 gap 6).

What a profile shows in a window is read out of it (``window_reading``), spelled and
guarded, and written back into a new profile. A window that is the reference's is not
looked at: a profile made of its reader's shared observations
(``evehap.core.shared_observations``) is compared with them by identity. The answer for a
window's bases and spelling is kept, so that the thousands of records that write one
length variant one way are spelled once.
"""

from collections.abc import Mapping

from evehap.core.length_variants import (
    MOST_UNREAD,
    UNREAD,
    WINDOWS,
    Reading,
    Respelling,
    TreeRates,
    Window,
    respelled,
)
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.shared_observations import shared_for
from evehap.core.tree_spellings import Combination, write_combination

#: What a read position of a sequence can be
READ_STATES = frozenset({"A", "C", "G", "T", DELETED})
KNOWN_BASES = frozenset("ACGT")


class LengthVariants:
    """Reads profiles' length-variant windows by one tree's rates; made once a
    classifier."""

    def __init__(self, rates: TreeRates, reference: str) -> None:
        self._rates = rates
        self._reference = reference
        #: The answer for (window, bases, spelling): what it is read as, or None
        self._answers: dict[tuple[int, str, Combination], Respelling | None] = {}

    def read(self, profile: AlleleProfile) -> AlleleProfile:
        """``profile`` with each window read as the published alignment; the same profile
        if none changes. The profile given is not changed."""
        shared = shared_for(profile.source_format)
        theirs = None if shared is None else shared.observations
        changes: list[tuple[Window, Respelling]] = []
        for window in WINDOWS:
            if theirs is not None and _is_reference(profile, window, theirs):
                continue
            reading = window_reading(profile, window, self._reference)
            if reading is None or _is_plain(reading):
                continue
            key = (window.first, reading.bases, reading.spelling)
            if key not in self._answers:
                self._answers[key] = respelled(window, reading, self._rates, self._reference)
            answer = self._answers[key]
            if answer is not None:
                changes.append((window, answer))
        if not changes:
            return profile
        return _written(profile, changes, self._reference)


def _is_plain(reading: Reading) -> bool:
    """Whether a reading is the reference's, read in full."""
    spelling = reading.spelling
    return not (reading.unread or spelling.alleles or spelling.insertions)


def _is_reference(
    profile: AlleleProfile, window: Window, shared: Mapping[int, AlleleObservation]
) -> bool:
    """Whether every position of the window holds its reader's shared observation of
    the reference and nothing is inserted there, known or not."""
    observations = profile.observations
    insertions = profile.insertions
    unknown = profile.unknown_insertions
    for position in range(window.first, window.last + 1):
        if observations.get(position) is not shared.get(position):
            return False
        if position in insertions or position in unknown:
            return False
    return True


def window_reading(profile: AlleleProfile, window: Window, reference: str) -> Reading | None:
    """What ``profile`` shows in ``window``; None if it is not one sequence there (a
    mixed site, two states, a state that is no base), an insertion is not known, or more
    than ``MOST_UNREAD`` bases are unread (a fragment that does not hold the window)."""
    parts: list[str] = []
    alleles: dict[int, str] = {}
    insertions: dict[int, str] = {}
    unread: list[int] = []
    for position in range(window.first, window.last + 1):
        allele = _state(profile, position, reference)
        if allele is None:
            return None
        if allele == UNREAD:
            if len(unread) == MOST_UNREAD or position in profile.insertions:
                return None
            unread.append(position)
            parts.append(UNREAD)
            continue
        inserted = profile.inserted_bases(position)
        if inserted is None or not KNOWN_BASES.issuperset(inserted):
            return None
        if allele != reference[position - 1]:
            alleles[position] = allele
        if inserted:
            insertions[position] = inserted
        parts.append(("" if allele == DELETED else allele) + inserted)
    spelling = Combination(tuple(sorted(alleles.items())), tuple(sorted(insertions.items())))
    return Reading("".join(parts), spelling, tuple(unread))


def _state(profile: AlleleProfile, position: int, reference: str) -> str | None:
    """The state read at ``position``: a base or ``DELETED``; ``UNREAD`` where the
    sequence has a base that is not read (an N); None where it is not one state (an
    ambiguity code, two states an HSD line wrote, a site marked unobserved)."""
    observation = profile.observations.get(position)
    if observation is not None:
        if observation.is_heteroplasmic or observation.other_states:
            return None
        allele = observation.major_allele
        return allele if allele in READ_STATES else None
    if position in profile.heteroplasmic_sites or position in profile.unobserved_positions:
        return None
    called = profile.called_allele(position, reference)
    return UNREAD if called is None else called


def _written(
    profile: AlleleProfile, changes: list[tuple[Window, Respelling]], reference: str
) -> AlleleProfile:
    """A copy of ``profile`` with each changed window written as its respelling, and the
    positions nothing is claimed of left without an observation and not covered, as the
    reader leaves an N."""
    observations = dict(profile.observations)
    insertions = dict(profile.insertions)
    unread: set[int] = set()
    for window, answer in changes:
        write_combination(
            observations,
            insertions,
            profile,
            window.first,
            window.last,
            answer.spelling,
            reference,
        )
        for position in answer.unread:
            observations.pop(position, None)
            unread.add(position)
    return profile.copy_with(
        observations=observations,
        covered_positions=(profile.covered_positions | set(observations)) - unread,
        insertions=insertions,
    )
