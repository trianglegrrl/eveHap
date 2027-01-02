"""A sample's answers for every informative state of a tree, from one pass (TASKS.md R15).

A tree's informative states (the states some node expects) are the same for every sample,
and nearly all of a sample's answers are the reference's. So what depends only on the tree
is worked out once (``StateTable``), and a sample is then read where it has something to
say: its observations, the positions it marks unobserved and its insertions. The scorer
asked about every state three times a sample, for the scores, for the count of informative
sites and for the evidence of the node that expects nothing; each is now read from the one
set of answers.

Every answer is the one ``AlleleProfile.called_allele`` and ``AlleleProfile.has_insertion``
give, state by state (``KulczynskiScorer._carries_state``, which the back-off still asks
for a state at a time), and every sum adds the weights in the informative states' order,
one addition at a time (TASKS.md G13).

A profile that is mostly its reader's shared observations of the rCRS is read where it is
not (``evehap.core.shared_observations``, TASKS.md R20): its answers start as the table's
own for the rCRS and only the positions where it differs are written.
"""

from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from functools import reduce
from itertools import compress, repeat
from operator import add, is_not

from evehap.core import either
from evehap.core.polys import Insertion
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.shared_observations import BASES, Apart

#: An informative state: position, state key, and the insertion the key names or None
InformativeState = tuple[int, str, Insertion | None]
#: The base and deletion states at one position, each as (place, state key)
_States = tuple[tuple[int, str], ...]
#: An either state: its place, the states it adds, its answer for any other state shown
_Either = tuple[int, frozenset[str], bool | None]


@dataclass(frozen=True)
class StateTable:
    """What the informative states of a tree say whatever the sample.

    Attributes:
        size: How many informative states there are; a state's place is its index
        positions: Each state's position, by place
        site_count: How many distinct positions the states have
        places: Each state's place, by (position, state key)
        sites: For each position with a base or deletion state, each such state's place
            and key
        insertions: Each insertion state's place, position and insertion
        assumed: Whether a profile read as the reference carries each state at a position
            it has no observation for and does not mark unobserved; None where the
            reference does not reach the position, and for an insertion state
        assumed_shows: Whether such a position is then in its rCRS state; False where
            ``assumed`` is None
        rcrs_read: Whether ``assumed`` and ``assumed_shows`` are also the answers of a
            profile that observes the rCRS's own base at every position that has one and
            nothing else (a reader's shared observations): the reference is the rCRS and
            no base or deletion state is at a position where the rCRS has no base (3107)
        firm: How many states are firm ones; they come first. The either states
            (``evehap.core.either``, TASKS.md A43) follow them, and are in none of
            ``positions``, ``site_count`` and ``sites``: a position is an informative site,
            and the reference's own haplogroup is tested, by its firm states
        either: For each position with an either state, each such state's place, the
            states it adds (``evehap.core.either.added_states``), and its answer for a
            sample that shows none of them: None if it contains the rCRS's base, else
            False. ``assumed`` holds its answer for the reference's base
        added: The places of the either states that explain a variant, by the variant's
            (position, state key)
        reference: The sequence a profile's positions without an observation are read
            from, if any are
    """

    size: int
    positions: tuple[int, ...]
    site_count: int
    places: Mapping[tuple[int, str], int]
    sites: Mapping[int, tuple[tuple[int, str], ...]]
    insertions: tuple[tuple[int, int, Insertion], ...]
    assumed: tuple[bool | None, ...]
    assumed_shows: tuple[bool, ...]
    rcrs_read: bool = False
    firm: int = 0
    either: Mapping[int, tuple[_Either, ...]] = field(default_factory=dict)
    added: Mapping[tuple[int, str], tuple[int, ...]] = field(default_factory=dict)
    reference: str | None = None


@dataclass(frozen=True)
class StateAnswers:
    """One sample's answers, by the informative states' place.

    Attributes:
        carried: Whether the sample carries each state; None if it cannot tell
        shows_reference: Whether the sample shows the state's position in its rCRS state
            (for an insertion state: shows that nothing is inserted there); False where
            ``carried`` is None
    """

    carried: list[bool | None]
    shows_reference: list[bool]


@dataclass(frozen=True)
class SampleAnswers:
    """One sample as a scorer reads it (``KulczynskiScorer.sample_answers``).

    Attributes:
        states: Its answers for every informative state
        in_sample: Each informative state's weight in the sample, by place; None where
            the state is no variant of the sample's
        weight: The sample's whole informative weight
    """

    states: StateAnswers
    in_sample: list[float | None]
    weight: float


def state_table(states: Sequence[InformativeState], reference: str | None) -> StateTable:
    """The table of ``states`` (``KulczynskiScorer._ordered_informative``: the firm
    states, then the either states) for profiles whose positions without an observation
    are read from ``reference``, if any are."""
    rcrs = rcrs_sequence()
    sites: dict[int, list[tuple[int, str]]] = {}
    insertions = []
    assumed: list[bool | None] = []
    shows = []
    firm = sum(1 for _, key, _ in states if not either.is_either(key))
    added, either_sites, either_assumed = _either_table(states, firm, reference)
    for place, (pos, key, insertion) in enumerate(states[:firm]):
        reached = insertion is None and reference is not None and pos <= len(reference)
        assumed.append(reference[pos - 1].upper() == key if reference and reached else None)
        shows.append(reached and pos <= len(rcrs) and rcrs[pos - 1].upper() == rcrs[pos - 1])
        if insertion is None:
            sites.setdefault(pos, []).append((place, key))
        else:
            insertions.append((place, pos, insertion))
    positions = tuple(pos for pos, _, _ in states[:firm])
    # An either state never shows the reference: the reference's own haplogroup is not
    # tested there (TASKS.md A43)
    assumed.extend(either_assumed)
    shows.extend([False] * (len(states) - firm))
    return StateTable(
        size=len(states),
        positions=positions,
        site_count=len(set(positions)),
        places={(pos, key): place for place, (pos, key, _) in enumerate(states)},
        sites={pos: tuple(found) for pos, found in sites.items()},
        insertions=tuple(insertions),
        assumed=tuple(assumed),
        assumed_shows=tuple(shows),
        rcrs_read=reference == rcrs
        and all(pos <= len(rcrs) and rcrs[pos - 1] in BASES for pos in sites),
        firm=firm,
        either=either_sites,
        added=added,
        reference=reference,
    )


def _either_table(
    states: Sequence[InformativeState], firm: int, reference: str | None
) -> tuple[
    dict[tuple[int, str], tuple[int, ...]], dict[int, tuple[_Either, ...]], list[bool | None]
]:
    """``StateTable.added`` and ``StateTable.either`` of the either states, which follow
    the ``firm`` first of ``states``, and each one's answer for the reference's base
    (``StateTable.assumed``), in their order."""
    added: dict[tuple[int, str], tuple[int, ...]] = {}
    either_sites: dict[int, tuple[_Either, ...]] = {}
    either_assumed: list[bool | None] = []
    for place, (pos, key, _) in enumerate(states[firm:], firm):
        adds = either.added_states(pos, key)
        otherwise = None if either.contains_reference(pos, key) else False
        for state in adds:
            added[pos, state] = (*added.get((pos, state), ()), place)
        either_sites[pos] = (*either_sites.get(pos, ()), (place, frozenset(adds), otherwise))
        # Read as the reference's base where the reference reaches the position
        shown = reference[pos - 1].upper() if reference and pos <= len(reference) else None
        either_assumed.append(None if shown is None else True if shown in adds else otherwise)
    return added, either_sites, either_assumed


def state_answers(
    table: StateTable, profile: AlleleProfile, uses_reference: bool, apart: Apart | None = None
) -> StateAnswers:
    """``profile``'s answers for every state of ``table``. ``uses_reference``: whether a
    position the profile does not list is read as the table's reference
    (``KulczynskiScorer._uses_reference``). ``apart``: where the profile, as it is now, is
    not its reader's shared observations (``shared_observations.differences``), if the
    caller has it; the answers are the same with or without. It is used only if it was
    found in the dictionary of observations the profile has now."""
    if (
        apart is not None
        and apart.observations is profile.observations
        and table.rcrs_read
        and not uses_reference
    ):
        carried, shows = _read_apart(table, profile.observations, apart)
        if table.either:
            _read_either(table.either, apart.own, profile.observations, apart.absent, carried)
    elif uses_reference:
        carried = list(table.assumed)
        shows = list(table.assumed_shows)
        # A position marked unobserved is not read as the reference; an observation
        # there, read next, is a call all the same (``AlleleProfile.called_allele``)
        for pos in _present(profile.unobserved_positions, table.sites):
            for place, _ in table.sites[pos]:
                carried[place] = None
                shows[place] = False
        _read_observations(table.sites, profile.observations, carried, shows)
        if table.either:
            unread = profile.unobserved_positions
            _read_either(table.either, profile.observations, profile.observations, unread, carried)
    else:
        carried = [None] * table.size
        shows = [False] * table.size
        _read_observations(table.sites, profile.observations, carried, shows)
        if table.either:
            _read_either(table.either, profile.observations, profile.observations, (), carried)
    if profile.observes_insertions:
        for place, pos, insertion in table.insertions:
            has = profile.has_insertion(insertion.position, insertion.index, insertion.bases)
            carried[place] = has
            shows[place] = has is not None and profile.inserted_bases(pos) == ""
    return StateAnswers(carried, shows)


def _read_either(
    sites: Mapping[int, tuple[_Either, ...]],
    read: Iterable[int],
    observations: Mapping[int, AlleleObservation],
    unread: Iterable[int],
    carried: list[bool | None],
) -> None:
    """Write the answers of the either states (``StateTable.either``) into ``carried``,
    which holds their answers for a position read as the reference, or none: no answer at
    each position of ``unread``, then, at each position of ``read``, which has an
    observation, ``evehap.core.either.carried_of`` of the states shown there: carried if
    one is a state the either state adds, else its answer for any other state. The smaller of
    positions and sites is walked."""
    for pos in _present(unread, sites):
        for place, _, _ in sites[pos]:
            carried[place] = None
    for pos in _present(read, sites):
        found = observations[pos]
        called = found.major_allele
        # a state written beside the called one is shown too (``other_states``, B23)
        beside = found.other_states
        for place, added, otherwise in sites[pos]:
            shows = called in added or (bool(beside) and not added.isdisjoint(beside))
            carried[place] = True if shows else otherwise


def _read_apart(
    table: StateTable, observations: Mapping[int, AlleleObservation], apart: Apart
) -> tuple[list[bool | None], list[bool]]:
    """The answers of a profile that is the shared observations of the rCRS but at the
    positions of ``apart``: the table's own answers for the rCRS (``StateTable.rcrs_read``),
    with no answer at each position the profile lacks and its own observation read at
    each position where it has one."""
    carried = list(table.assumed)
    shows = list(table.assumed_shows)
    sites = table.sites
    for pos in apart.absent:
        for place, _ in sites.get(pos, ()):
            carried[place] = None
            shows[place] = False
    own = {pos: observations[pos] for pos in apart.own}
    _read_observations(sites, own, carried, shows)
    return carried, shows


def _read_observations(
    sites: Mapping[int, _States],
    observations: Mapping[int, AlleleObservation],
    carried: list[bool | None],
    shows: list[bool],
) -> None:
    """Write the answers of each position of ``sites`` that has an observation into
    ``carried`` and ``shows``: the allele called there against each state's key, and
    against the rCRS's base. A state is carried too where the line wrote it beside another
    (``AlleleObservation.other_states``, TASKS.md B23). The smaller of the two is walked."""
    rcrs = rcrs_sequence()
    if len(observations) < len(sites):
        for pos, obs in observations.items():
            states = sites.get(pos)
            if states is not None:
                called = obs.major_allele
                is_reference = called == rcrs[pos - 1]
                for place, key in states:
                    carried[place] = called == key or key in obs.other_states
                    shows[place] = is_reference
        return
    get = observations.get
    for pos, states in sites.items():
        found = get(pos)
        if found is not None:
            called = found.major_allele
            is_reference = called == rcrs[pos - 1]
            for place, key in states:
                carried[place] = called == key or key in found.other_states
                shows[place] = is_reference


def _present(positions: Iterable[int], sites: Mapping[int, object]) -> list[int]:
    """The ``positions`` (a set, or a dictionary's keys) that ``sites`` holds, found by
    walking the smaller of the two."""
    held: Mapping[int, object] | set[int] = positions  # type: ignore[assignment]
    if len(held) < len(sites):
        return [pos for pos in held if pos in sites]
    return [pos for pos in sites if pos in held]


def informative_sites(table: StateTable, answers: StateAnswers) -> int:
    """Number of positions where some node expects a firm state and the sample shows the
    position (for an insertion, shows whether there is one)."""
    carried = answers.carried
    if table.firm != table.size:
        carried = carried[: table.firm]
    if None not in carried:
        return table.site_count
    return len(set(compress(table.positions, _answered(carried))))


def _answered(carried: Sequence[bool | None]) -> Iterator[bool]:
    """For each answer, whether it is one: not None."""
    return map(is_not, carried, repeat(None))


def weight_sum(weights: Iterable[float]) -> float:
    """``weights`` added to 0.0 in order, one addition at a time: what a loop of ``+=``
    gives, bit for bit. Not ``sum()``, which compensates for rounding on some of the
    supported Pythons and so can differ in the last bit."""
    return reduce(add, weights, 0.0)


def reference_evidence(
    weights: Sequence[float], whole: float, answers: StateAnswers
) -> tuple[float, int]:
    """Weight of the informative states the sample shows in the reference state, as a
    fraction of those it covers, and the number it covers. ``weights`` is each state's
    weight by place and ``whole`` their ``weight_sum``, which is the covered weight of a
    sample that answers for every state."""
    carried = answers.carried
    if None in carried:
        covered = len(carried) - carried.count(None)
        total = weight_sum(compress(weights, _answered(carried)))
    else:
        covered = len(carried)
        total = whole
    seen = weight_sum(compress(weights, answers.shows_reference))
    return (seen / total if total else 0.0), covered


def sample_weights(
    table: StateTable, sample_variants: Mapping[tuple[int, str], float]
) -> list[float | None]:
    """Each informative state's weight in the sample, by place; None where the state is
    no variant of the sample's. An either state's is the weight of the variant it
    explains."""
    in_sample: list[float | None] = [None] * table.size
    places = table.places
    added = table.added
    for state, weight in sample_variants.items():
        place = places.get(state)
        if place is not None:
            in_sample[place] = weight
        if added:
            for explained in added.get(state, ()):
                in_sample[explained] = weight
    return in_sample
