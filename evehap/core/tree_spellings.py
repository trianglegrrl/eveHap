"""A sample's indels read in the tree's notation where it writes the same sequence another way.

PhyloTree writes some molecules as an indel beside a substitution in a repeat: T2f's
``8270T`` with ``8281-8289d`` is the same sequence as ``8270-8278d`` with no substitution,
and R0a's ``58C`` with ``60.1T`` is ``57.1C``. An aligner, a normalising variant caller or
another HSD writer may give either spelling. Moving each event to its 3'-most placement
(``evehap.core.indels``) cannot turn one into the other: they are different sets of events
for one sequence, so the comparison has to be between sequences (TASKS.md A21).

The tree's events cluster: an insertion or deletion, written anywhere between its 5'-most
and 3'-most placement, and every tree state within CLUSTER_REACH bases of it, chained. At
each cluster the sample's own local sequence is compared with the local sequence of each
combination of states some tree node carries there. When it equals exactly one
combination, the sample is read as that combination; otherwise it keeps the adapter's
reading. A sample whose cluster is not fully shown (a position not called as the scorer
reads it, ``AlleleProfile.called_allele``, or heteroplasmic; or an input that cannot show
insertions or deletions, such as a microarray) keeps its reading too. A called position
is read as its call, whatever minor alleles below the heteroplasmy threshold it lists. Nothing is invented: the sequence read is the same.
"""

from bisect import bisect_left, bisect_right
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, replace
from functools import lru_cache
from types import MappingProxyType

from evehap.core.indels import (
    deletion_runs,
    deletion_span,
    insertion_footprint,
    right_align_insertion,
)
from evehap.core.polys import DELETED, Insertion, state_of
from evehap.core.profile import AlleleObservation, AlleleProfile

# Bases from an indel's footprint within which another tree state joins its cluster.
# Round trip of every resolved node of both trees (6,110 + 5,207) through the FASTA
# adapter, nodes read differently at a tree site: none 98 + 80; reach 0 36 + 25; 1 and 2
# 2 + 2; 3 to 20 1 + 1 (nodes whose sequence the tree's states give two ways, A21). A wider
# cluster is more often broken by a private variant: with one substitution 1-30 bases
# outside the corrected cluster (9,443 trials), 7,686 are still read in the tree's
# notation at 3, 7,341 at 5, 4,986 at 10, 1,419 at 20
CLUSTER_REACH = 3
#: A reference position no molecule has a base at (rCRS 3107)
PLACEHOLDER = "N"
#: Bases a sample may show at a placeholder
PLACEHOLDER_BASES = frozenset("ACGT")

StateKey = tuple[int, str]


@dataclass(frozen=True)
class Combination:
    """What a node carries in a cluster: non-reference alleles (a base, or ``-`` for a
    deleted position) and inserted bases by anchor, each sorted by position."""

    alleles: tuple[tuple[int, str], ...]
    insertions: tuple[tuple[int, str], ...]


@dataclass(frozen=True)
class Cluster:
    """Reference positions ``first..last``, the tree's combinations there (in its keys),
    and each by the local sequence it gives; a sequence two combinations give is left out
    (ambiguous)."""

    first: int
    last: int
    spellings: Mapping[str, Combination]
    combinations: frozenset[Combination] = frozenset()


def tree_clusters(
    node_states: Iterable[Iterable[StateKey]],
    reference: str,
    reach: int = CLUSTER_REACH,
    sequence_states: Iterable[Iterable[StateKey]] | None = None,
) -> tuple[Cluster, ...]:
    """The clusters of the tree's events and the combinations its nodes carry in each.

    Args:
        node_states: Each node's expected (position, state key) pairs against ``reference``
        reference: The sequence samples are read against (rCRS)
        reach: CLUSTER_REACH
        sequence_states: Each node's states that spell its sequence, in the order of
            ``node_states`` (``Phylotree.sequence_mutations``). They differ from the keys
            only where the tree keys an insertion past the node's own state (L2b3a*2,
            TASKS.md A21); a combination's sequence is read from them. Default: the keys.
    """
    nodes = [frozenset(states) for states in node_states]
    spelled = nodes if sequence_states is None else [frozenset(s) for s in sequence_states]
    both = nodes + spelled
    positions = sorted({position for states in both for position, _ in states})
    events = frozenset().union(*(_indels(states, len(reference)) for states in both))
    footprints = sorted({piece for event in events for piece in _footprint(event, reference)})
    windows = _cluster_windows(positions, footprints, reach)
    combinations = _combinations(list(zip(nodes, spelled, strict=True)), windows)
    return tuple(
        Cluster(
            first,
            last,
            _spellings(first, last, combinations[(first, last)], reference),
            frozenset(keyed for keyed, _ in combinations[(first, last)]),
        )
        for first, last in windows
    )


def _indels(states: frozenset[StateKey], length: int) -> frozenset[tuple[str, int, int, str]]:
    """A node's insertions and deletions: ("del", first, last, "") for each run of
    deleted positions (one across the origin ends past ``length``, ``deletion_runs``),
    ("ins", anchor, anchor, bases) for the bases inserted after an anchor, in index
    order."""
    runs = deletion_runs((position for position, key in states if key == DELETED), length)
    inserted: dict[int, dict[int, str]] = {}
    for position, key in states:
        insertion = state_of(position, key)
        if isinstance(insertion, Insertion):
            inserted.setdefault(position, {})[insertion.index] = insertion.bases
    insertions = (
        ("ins", anchor, anchor, "".join(by_index[i] for i in sorted(by_index)))
        for anchor, by_index in inserted.items()
    )
    return frozenset([*(("del", first, last, "") for first, last in runs), *insertions])


def _footprint(event: tuple[str, int, int, str], reference: str) -> tuple[tuple[int, int], ...]:
    """The reference positions an indel may be written at: from the first position of
    its 5'-most placement to the last of its 3'-most (an insertion: its anchor and the
    position after it). A deletion that may be written across the origin has two pieces:
    from the first position of its 5'-most placement to the end, and from 1 to the last of
    its 3'-most (``deletion_span``)."""
    kind, first, last, bases = event
    if kind == "ins":
        return (insertion_footprint(first, bases, reference),)
    low, high = deletion_span(first, last, reference)
    if high <= len(reference):
        return ((low, high),)
    return (low, len(reference)), (1, high - len(reference))


def _cluster_windows(
    positions: list[int], footprints: list[tuple[int, int]], reach: int
) -> list[tuple[int, int]]:
    """(first, last) of each cluster: an indel's footprint and the tree positions within
    ``reach`` of it, chained through overlapping clusters."""
    spans: list[tuple[int, int]] = []
    for low, high in footprints:
        near = positions[
            bisect_left(positions, low - reach) : bisect_right(positions, high + reach)
        ]
        first, last = min([low, *near]), max([high, *near])
        while spans and first <= spans[-1][1]:
            first, last = min(first, spans[-1][0]), max(last, spans[-1][1])
            spans = spans[:-1]
        spans.append((first, last))
    return spans


def _combinations(
    nodes: list[tuple[frozenset[StateKey], frozenset[StateKey]]], windows: list[tuple[int, int]]
) -> dict[tuple[int, int], set[tuple[Combination, Combination]]]:
    """The distinct (keyed, spelled) combination pairs the nodes carry in each window (one
    with nothing included: the reference), from each node's keys and the states that
    spell its sequence. A node whose states there cannot be read as one sequence (two
    alleles at a position, insertion indices with a gap) adds none."""
    window_of = {p: w for w in windows for p in range(w[0], w[1] + 1)}
    empty = Combination((), ())
    found: dict[tuple[int, int], set[tuple[Combination, Combination]]] = {
        w: {(empty, empty)} for w in windows
    }
    for keys, spelled in nodes:
        local_keys = _by_window(keys, window_of)
        local_spelled = _by_window(spelled, window_of)
        for window in local_keys.keys() | local_spelled.keys():
            keyed = _combination(local_keys.get(window, []))
            spelling = _combination(local_spelled.get(window, []))
            if keyed is not None and spelling is not None:
                found[window].add((keyed, spelling))
    return found


def _by_window(
    states: frozenset[StateKey], window_of: Mapping[int, tuple[int, int]]
) -> dict[tuple[int, int], list[StateKey]]:
    """``states`` grouped by the window each falls in; states outside every window left out."""
    local: dict[tuple[int, int], list[StateKey]] = {}
    for position, key in states:
        if position in window_of:
            local.setdefault(window_of[position], []).append((position, key))
    return local


def _combination(states: list[StateKey]) -> Combination | None:
    """The states as one Combination, or None if they cannot be one sequence."""
    alleles: dict[int, str] = {}
    inserted: dict[int, dict[int, str]] = {}
    for position, key in states:
        insertion = state_of(position, key)
        if not isinstance(insertion, Insertion):
            if position in alleles:
                return None
            alleles[position] = key
            continue
        index, bases = insertion.index, insertion.bases
        slots = inserted.setdefault(position, {})
        for offset, base in enumerate(bases):
            if slots.get(index + offset, base) != base:
                return None
            slots[index + offset] = base
    insertions = {}
    for anchor, slots in inserted.items():
        if sorted(slots) != list(range(1, len(slots) + 1)):
            return None
        insertions[anchor] = "".join(slots[i] for i in sorted(slots))
    return Combination(tuple(sorted(alleles.items())), tuple(sorted(insertions.items())))


def combination_of(states: Iterable[StateKey]) -> Combination | None:
    """The states as one Combination, or None if they cannot be one sequence."""
    return _combination(list(states))


def indels_of(states: frozenset[StateKey], length: int) -> frozenset[tuple[str, int, int, str]]:
    """A node's insertions and deletions: ("del", first, last, "") for each run of
    deleted positions, ("ins", anchor, anchor, bases) for the bases inserted after an
    anchor."""
    return _indels(states, length)


def write_combination(
    observations: dict[int, AlleleObservation],
    insertions: dict[int, str],
    profile: AlleleProfile,
    first: int,
    last: int,
    combination: Combination,
    reference: str,
) -> None:
    """Write ``combination`` over ``first..last`` into ``observations`` and
    ``insertions``, which are a new profile's and not ``profile``'s own."""
    cluster = Cluster(first, last, MappingProxyType({}))
    _apply(observations, insertions, profile, cluster, combination, reference)


def local_sequence(
    first: int,
    last: int,
    alleles: Mapping[int, str],
    insertions: Mapping[int, str],
    reference: str,
) -> str:
    """The sequence over reference positions ``first..last`` with the bases inserted
    after each of them."""
    return _local_sequence(first, last, alleles, insertions, reference)


def shown_in(profile: AlleleProfile, first: int, last: int, reference: str) -> Combination | None:
    """What ``profile`` reads in ``first..last`` as a Combination; None if any position
    there is not called as one state, any insertion there is not known, or the reference
    holds a placeholder there."""
    if PLACEHOLDER in reference[first - 1 : last]:
        return None
    shown = _shown_combination(profile, Cluster(first, last, MappingProxyType({})), reference)
    return None if shown is None else shown[1]


def _spellings(
    first: int, last: int, combinations: set[tuple[Combination, Combination]], reference: str
) -> Mapping[str, Combination]:
    """Each keyed combination by the local sequence its spelled twin gives, without the
    ambiguous ones (a sequence two keyed combinations give)."""
    by_sequence: dict[str, set[Combination]] = {}
    for keyed, spelled in combinations:
        sequence = _local_sequence(
            first, last, dict(spelled.alleles), dict(spelled.insertions), reference
        )
        by_sequence.setdefault(sequence, set()).add(keyed)
    return MappingProxyType({s: next(iter(c)) for s, c in by_sequence.items() if len(c) == 1})


def _local_sequence(
    first: int,
    last: int,
    alleles: Mapping[int, str],
    insertions: Mapping[int, str],
    reference: str,
) -> str:
    """The sequence over reference positions ``first..last`` with the bases inserted
    after each of them."""
    parts = []
    for position in range(first, last + 1):
        allele = alleles.get(position, reference[position - 1])
        parts.append(("" if allele == DELETED else allele) + insertions.get(position, ""))
    return "".join(parts)


def read_in_tree_notation(
    profile: AlleleProfile, clusters: Iterable[Cluster], reference: str
) -> AlleleProfile:
    """``profile`` with each cluster whose local sequence equals exactly one tree
    combination read as that combination; the same profile if none changes. The profile
    given is not changed."""
    profile = read_placeholder_base(profile, reference)
    # Copied only once a cluster is to be read another way: most samples change nothing
    observations = profile.observations
    insertions = profile.insertions
    changed = False
    for cluster in clusters:
        shown = _shown_combination(profile, cluster, reference)
        if shown is None:
            continue
        sequence, current = shown
        # A sample already in one of the tree's keyed combinations keeps it: a key may
        # spell another node's sequence (L2b3a*2's 15945T + 15946.1C spells L2b3a's)
        if current in cluster.combinations:
            continue
        combination = cluster.spellings.get(sequence)
        if combination is None or combination == current:
            continue
        if not changed:
            observations, insertions = dict(observations), dict(insertions)
        _apply(observations, insertions, profile, cluster, combination, reference)
        changed = True
    if not changed:
        return profile
    return profile.copy_with(
        observations=observations,
        covered_positions=profile.covered_positions | set(observations),
        insertions=insertions,
    )


def read_placeholder_base(profile: AlleleProfile, reference: str) -> AlleleProfile:
    """``profile`` with a base called at a placeholder of ``reference`` (rCRS's ``N`` at
    3107, which no molecule has) left unobserved and not covered, and the insertion where the base
    would be stored if it were one (its 3'-most placement in the reference without the
    placeholder: 3109.1T for a T, 3106.1C for a C) unknown. The same profile if there
    is none, or the site is heteroplasmic (unobserved already).

    Such a base cannot be read either way. A molecule one base longer than rCRS without
    the ``N`` aligns base to base, its extra base against the ``N`` (L3*'s 3109.1T shows
    as 3107T); but a base there also comes from the aligner or the reference used (the
    CRS had a C there; data lifted from it, or aligned to a sequence with a base there,
    shows one). Read as an insertion, every sample with a T there was read as carrying
    L3*'s 3109.1T: H2a2a1, rCRS without the ``N``, was called L3 from all four input
    formats and every sample warned of a hotspot at 3107."""
    called = [
        (position, observation.major_allele)
        for position in _placeholders(reference)
        if (observation := profile.observations.get(position)) is not None
        and not observation.is_heteroplasmic
        and observation.major_allele in PLACEHOLDER_BASES
    ]
    # Nothing is copied for the sample that calls no base there, which is most (R15)
    if not called:
        return profile
    observations = dict(profile.observations)
    covered = set(profile.covered_positions)
    unobserved = set(profile.unobserved_positions)
    unknown = set(profile.unknown_insertions)
    for position, base in called:
        without = reference[: position - 1] + reference[position:]
        anchor, _ = right_align_insertion(position - 1, base, without)
        anchor += anchor >= position
        del observations[position]
        covered.discard(position)
        unobserved.add(position)
        if anchor not in profile.insertions:
            unknown.add(anchor)
    return profile.copy_with(
        observations=observations,
        covered_positions=covered,
        unobserved_positions=unobserved,
        unknown_insertions=unknown,
    )


@lru_cache(maxsize=4)
def _placeholders(reference: str) -> tuple[int, ...]:
    """The positions of ``reference`` that hold the placeholder."""
    return tuple(p for p, base in enumerate(reference, 1) if base == PLACEHOLDER)


def _shown_combination(
    profile: AlleleProfile, cluster: Cluster, reference: str
) -> tuple[str, Combination] | None:
    """The sample's local sequence in the cluster and what it reads there as a
    Combination; None if any position there is not called (``_allele``) or any
    insertion there is not known."""
    alleles: dict[int, str] = {}
    insertions: dict[int, str] = {}
    for position in range(cluster.first, cluster.last + 1):
        allele = _allele(profile, position, reference)
        inserted = profile.inserted_bases(position)
        if allele is None or inserted is None or "N" in inserted:
            return None
        if allele != reference[position - 1]:
            alleles[position] = allele
        if inserted:
            insertions[position] = inserted
    sequence = _local_sequence(cluster.first, cluster.last, alleles, insertions, reference)
    return sequence, Combination(tuple(sorted(alleles.items())), tuple(sorted(insertions.items())))


def _allele(profile: AlleleProfile, position: int, reference: str) -> str | None:
    """The allele the scorer reads at ``position`` (``AlleleProfile.called_allele``);
    None where it reads none, or the observation is heteroplasmic (an ambiguity code in
    FASTA input) or holds two states an HSD line wrote (TASKS.md B23): such a site is not
    one sequence, so no other spelling is read over it."""
    observation = profile.observations.get(position)
    if observation is not None and (observation.is_heteroplasmic or observation.other_states):
        return None
    return profile.called_allele(position, reference)


def _apply(
    observations: dict[int, AlleleObservation],
    insertions: dict[int, str],
    profile: AlleleProfile,
    cluster: Cluster,
    combination: Combination,
    reference: str,
) -> None:
    """Write ``combination`` over the cluster's positions into the new profile's
    ``observations`` and ``insertions`` (built by read_in_tree_notation)."""
    alleles = dict(combination.alleles)
    for position in range(cluster.first, cluster.last + 1):
        insertions.pop(position, None)
        ref = reference[position - 1]
        allele = alleles.get(position, ref)
        old = observations.get(position)
        if old is not None:
            observations[position] = replace(old, alleles={allele: 1.0}, other_states=())
        elif allele != ref:
            observations[position] = AlleleObservation(
                position, ref, {allele: 1.0}, source=profile.source_format
            )
    insertions.update(combination.insertions)
