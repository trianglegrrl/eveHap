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
from dataclasses import dataclass, replace
from types import MappingProxyType
from typing import Dict, FrozenSet, Iterable, List, Mapping, Optional, Set, Tuple

from evehap.core.indels import (
    deletion_footprint,
    deletion_runs,
    insertion_footprint,
    right_align_insertion,
)
from evehap.core.polys import DELETED, split_insertion_key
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

State = Tuple[int, str]


@dataclass(frozen=True)
class Combination:
    """What a node carries in a cluster: non-reference alleles (a base, or ``-`` for a
    deleted position) and inserted bases by anchor, each sorted by position."""

    alleles: Tuple[Tuple[int, str], ...]
    insertions: Tuple[Tuple[int, str], ...]


@dataclass(frozen=True)
class Cluster:
    """Reference positions ``first..last`` and the tree's combinations there, by the local
    sequence each gives; a sequence two combinations give is left out (ambiguous)."""

    first: int
    last: int
    spellings: Mapping[str, Combination]


def tree_clusters(
    node_states: Iterable[Iterable[State]], reference: str, reach: int = CLUSTER_REACH
) -> Tuple[Cluster, ...]:
    """The clusters of the tree's events and the combinations its nodes carry in each.

    Args:
        node_states: Each node's expected (position, state key) pairs against ``reference``
        reference: The sequence samples are read against (rCRS)
        reach: CLUSTER_REACH
    """
    nodes = [frozenset(states) for states in node_states]
    positions = sorted({position for states in nodes for position, _ in states})
    events = frozenset().union(*(_indels(states) for states in nodes))
    footprints = sorted({_footprint(event, reference) for event in events})
    windows = _cluster_windows(positions, footprints, reach)
    combinations = _combinations(nodes, windows)
    return tuple(
        Cluster(first, last, _spellings(first, last, combinations[(first, last)], reference))
        for first, last in windows
    )


def _indels(states: FrozenSet[State]) -> FrozenSet[Tuple[str, int, int, str]]:
    """A node's insertions and deletions: ("del", first, last, "") for each run of
    deleted positions, ("ins", anchor, anchor, bases) for the bases inserted after an
    anchor, in index order."""
    runs = deletion_runs(position for position, key in states if key == DELETED)
    inserted: Dict[int, Dict[int, str]] = {}
    for position, key in states:
        insertion = split_insertion_key(key)
        if insertion is not None:
            inserted.setdefault(position, {})[insertion[0]] = insertion[1]
    insertions = (
        ("ins", anchor, anchor, "".join(by_index[i] for i in sorted(by_index)))
        for anchor, by_index in inserted.items()
    )
    return frozenset([*(("del", first, last, "") for first, last in runs), *insertions])


def _footprint(event: Tuple[str, int, int, str], reference: str) -> Tuple[int, int]:
    """The reference positions an indel may be written at: from the first position of
    its 5'-most placement to the last of its 3'-most (an insertion: its anchor and the
    position after it)."""
    kind, first, last, bases = event
    if kind == "del":
        return deletion_footprint(first, last, reference)
    return insertion_footprint(first, bases, reference)


def _cluster_windows(
    positions: List[int], footprints: List[Tuple[int, int]], reach: int
) -> List[Tuple[int, int]]:
    """(first, last) of each cluster: an indel's footprint and the tree positions within
    ``reach`` of it, chained through overlapping clusters."""
    spans: List[Tuple[int, int]] = []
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
    nodes: List[FrozenSet[State]], windows: List[Tuple[int, int]]
) -> Dict[Tuple[int, int], Set[Combination]]:
    """The distinct combinations the nodes carry in each window (one with nothing
    included: the reference). A node whose states there cannot be read as one sequence
    (two alleles at a position, insertion indices with a gap) adds none."""
    window_of = {p: w for w in windows for p in range(w[0], w[1] + 1)}
    found: Dict[Tuple[int, int], Set[Combination]] = {w: {Combination((), ())} for w in windows}
    for states in nodes:
        local: Dict[Tuple[int, int], List[State]] = {}
        for position, key in states:
            if position in window_of:
                local.setdefault(window_of[position], []).append((position, key))
        for window, window_states in local.items():
            combination = _combination(window_states)
            if combination is not None:
                found[window].add(combination)
    return found


def _combination(states: List[State]) -> Optional[Combination]:
    """The states as one Combination, or None if they cannot be one sequence."""
    alleles: Dict[int, str] = {}
    inserted: Dict[int, Dict[int, str]] = {}
    for position, key in states:
        insertion = split_insertion_key(key)
        if insertion is None:
            if position in alleles:
                return None
            alleles[position] = key
            continue
        index, bases = insertion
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


def _spellings(
    first: int, last: int, combinations: Set[Combination], reference: str
) -> Mapping[str, Combination]:
    """Each combination by the local sequence it gives, without the ambiguous ones."""
    by_sequence: Dict[str, List[Combination]] = {}
    for combination in combinations:
        sequence = _local_sequence(
            first, last, dict(combination.alleles), dict(combination.insertions), reference
        )
        by_sequence.setdefault(sequence, []).append(combination)
    return MappingProxyType({s: c[0] for s, c in by_sequence.items() if len(c) == 1})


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
    observations = dict(profile.observations)
    insertions = dict(profile.insertions)
    changed = False
    for cluster in clusters:
        shown = _shown_combination(profile, cluster, reference)
        if shown is None:
            continue
        sequence, current = shown
        combination = cluster.spellings.get(sequence)
        if combination is None or combination == current:
            continue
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
    observations = dict(profile.observations)
    covered = set(profile.covered_positions)
    unobserved = set(profile.unobserved_positions)
    unknown = set(profile.unknown_insertions)
    for position in [p for p, base in enumerate(reference, 1) if base == PLACEHOLDER]:
        observation = observations.get(position)
        if observation is None or observation.is_heteroplasmic:
            continue
        if observation.major_allele not in PLACEHOLDER_BASES:
            continue
        without = reference[: position - 1] + reference[position:]
        anchor, _ = right_align_insertion(position - 1, observation.major_allele, without)
        anchor += anchor >= position
        del observations[position]
        covered.discard(position)
        unobserved.add(position)
        if anchor not in profile.insertions:
            unknown.add(anchor)
    if observations == profile.observations:
        return profile
    return profile.copy_with(
        observations=observations,
        covered_positions=covered,
        unobserved_positions=unobserved,
        unknown_insertions=unknown,
    )


def _shown_combination(
    profile: AlleleProfile, cluster: Cluster, reference: str
) -> Optional[Tuple[str, Combination]]:
    """The sample's local sequence in the cluster and what it reads there as a
    Combination; None if any position there is not called (``_allele``) or any
    insertion there is not known."""
    alleles: Dict[int, str] = {}
    insertions: Dict[int, str] = {}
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


def _allele(profile: AlleleProfile, position: int, reference: str) -> Optional[str]:
    """The allele the scorer reads at ``position`` (``AlleleProfile.called_allele``);
    None where it reads none, or the observation is heteroplasmic (an ambiguity code in
    FASTA input): such a site is not one sequence."""
    observation = profile.observations.get(position)
    if observation is not None and observation.is_heteroplasmic:
        return None
    return profile.called_allele(position, reference)


def _apply(
    observations: Dict[int, AlleleObservation],
    insertions: Dict[int, str],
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
            observations[position] = replace(old, alleles={allele: 1.0})
        elif allele != ref:
            observations[position] = AlleleObservation(
                position, ref, {allele: 1.0}, source=profile.source_format
            )
    insertions.update(combination.insertions)
