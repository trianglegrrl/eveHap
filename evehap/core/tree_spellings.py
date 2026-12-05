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
reading. A sample whose cluster is not fully shown (a position not observed, ambiguous or
heteroplasmic, or an input that cannot show insertions or deletions, such as BAM) keeps
its reading too. Nothing is invented: the sequence read is the same.
"""

from bisect import bisect_left, bisect_right
from dataclasses import dataclass, replace
from types import MappingProxyType
from typing import Dict, FrozenSet, Iterable, List, Mapping, Optional, Set, Tuple

from evehap.core.indels import deletion_runs, right_align_deletion, right_align_insertion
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
    length = len(reference)
    if kind == "del":
        left_first, _ = _left_aligned_deletion(first, last, reference)
        _, right_last = right_align_deletion(first, last, reference)
        return left_first, min(right_last, length)
    left_anchor = _left_aligned_anchor(first, bases, reference)
    right_anchor, _ = right_align_insertion(first, bases, reference)
    return max(left_anchor, 1), min(right_anchor + 1, length)


def _left_aligned_deletion(first: int, last: int, reference: str) -> Tuple[int, int]:
    """The deletion of ``first..last`` at its 5'-most placement (not across position 1)."""
    while first > 1 and reference[first - 2] == reference[last - 1]:
        first, last = first - 1, last - 1
    return first, last


def _left_aligned_anchor(anchor: int, bases: str, reference: str) -> int:
    """The anchor of bases inserted after ``anchor`` at their 5'-most placement."""
    while anchor > 0 and reference[anchor - 1] == bases[-1]:
        bases, anchor = bases[-1] + bases[:-1], anchor - 1
    return anchor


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


def _shown_combination(
    profile: AlleleProfile, cluster: Cluster, reference: str
) -> Optional[Tuple[str, Combination]]:
    """The sample's local sequence in the cluster and what it reads there as a
    Combination; None if any position or insertion there is not shown as one base."""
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
    """The one allele the profile shows at ``position`` (the reference's where it is
    assumed); None if it is not shown, or shows more than one."""
    if position in profile.unobserved_positions:
        return None
    observation = profile.observations.get(position)
    if observation is None:
        return reference[position - 1] if profile.assumes_full_coverage else None
    if len(observation.alleles) != 1:
        return None
    return observation.major_allele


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
