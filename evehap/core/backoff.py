"""Which node to report: the back-off rule of TASKS.md A1.

The scorer ranks every node. The call starts from the best node, or from the common ancestor
of all nodes tied with it, and backs off towards the root until it reaches a node whose own
branch the sample supports: at least one of the states that branch changes was observed in
the node's state, and none was observed against it (or one against, if at least three were
observed as expected: ``BranchEvidence.is_supported``). A node whose branch states were all
unobserved is never reported. The root's branch is its difference from rCRS; if not even the
root is supported there is no call.

In read input (BAM or CRAM), a node whose parent's branch changes something and was not
observed at all also needs MIN_SUPPORT_BELOW_UNOBSERVED strong states of its own
(TASKS.md A25): at low depth one erroneous or deaminated base is otherwise enough.

Nothing is reported below an ancestor whose branch the sample is off (TASKS.md A30): no
state of it observed as expected, other than weakly, and one observed against at a state
the tree changes on fewer than STABLE_CONFLICT_BRANCHES branches, which the node keeps (no
later branch on its path changes the position again). The back-off goes on above it.

The root is every sample's ancestor, so a sample with no evidence below it reached it.
It is reported only when positively supported (TASKS.md A26, owner decision): each branch
just below it has at least MIN_ROOT_ANCESTRAL_SITES sites observed in the root's state and
none observed (other than weakly) in the branch's own. Only sites the branch's descendants
keep count (``kept_root_child_states``): a site most of them carry back in the root's state
(182C below L1'2'3'4'5'6) does not show the sample is off the branch. Otherwise there is no
call, and the placement records that the back-off stopped at the root
(``Placement.stopped_at``).

"Ancestor" is meant phylogenetically: the tree is rooted at the most recent common ancestor
even where the file is written rooted at rCRS (see ``phylogenetic_parents``).

A branch's states are the differences between the node's expected state and its parent's:
states the node adds must be carried, and states of the parent it drops (a back mutation to
the reference) must not be.
"""

import math
from dataclasses import dataclass, replace
from types import MappingProxyType
from typing import Callable, Dict, FrozenSet, List, Mapping, Optional, Sequence, Set, Tuple

from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.polys import DELETED, Insertion, state_of
from evehap.core.profile import DAMAGE_FILTERED, AlleleProfile
from evehap.core.roots import rcrs_sequence, rsrs_root_sequence

StateKey = Tuple[int, str]
#: Whether the sample carries a (position, state key): True, False, or None if unobserved
Carries = Callable[[int, str], Optional[bool]]
#: Sites at which the sample, as observed, differs from a node's expected states
Differences = Callable[[Set[StateKey]], int]
#: Whether the sample is too far from a node's expected states to be at that node
TooDistant = Callable[[Set[StateKey]], bool]
ExpectedStates = Callable[[PhyloNode], Set[StateKey]]
#: Whether what the sample shows at a position, read as a change from the given base, is too
#: weak an observation to count for or against a branch on its own
Weak = Callable[[int, str], bool]

#: Scores closer than this are equal. Scores of equally supported nodes can differ only by
#: the order of float summation (about 1e-16); any real difference in evidence is far
#: larger, so full-coverage calls do not tie with their neighbours.
TIE_TOLERANCE = 1e-9

#: Observed branch states in the node's state needed to report a node. One is the least
#: evidence that places a sample on a branch (TASKS.md A1: conservative, prefer an ancestor).
MIN_BRANCH_SUPPORT = 1

#: States observed against a branch that are tolerated, and the support that must outweigh
#: them. One contradiction (a sequencing error, private back mutation or recurrent site)
#: should not cost a level when the branch is otherwise well supported. Chosen on
#: simulated inputs (400 tree nodes per tree, 25 input sets): against the strict
#: rule it recovers 15-19 exact calls on perturbed full VCF and 10x BAM, 6-11 on hotspot-
#: flipped VCF and BAM, and no sample on any set, on either tree, becomes a wrong call.
#: Not derived from real data.
TOLERATED_CONFLICTS = 1
MIN_SUPPORT_WITH_CONFLICT = 3

#: Base changes that post-mortem deamination produces: C>T, and G>A on the other strand
DAMAGE_CHANGES = frozenset({("C", "T"), ("G", "A")})

#: Reads below which a damage-like change cannot be a branch's only support, in input the
#: damage filter ran on. At about 1x a single deaminated read decides the consensus base.
#: On simulated damaged BAMs read with --damage-filter (400 nodes per tree;
#: ~1x and ~0.1x, C>T/G>A at p=0.3 in each read's last 5 bases) this takes wrong calls from
#: 5 and 97 to 1 and 3 (rCRS tree; RSRS 12 and 106 to 0 and 1), at the cost of 50 and 37
#: exact calls becoming ancestors (RSRS 41 and 22). Applied to every BAM it would also cost
#: 51 and 42 exact calls on undamaged 1x and 0.1x BAMs, so it is limited to input the user
#: marks as ancient. Not counting damage-like changes at any depth costs 91 exact calls at
#: 10x; requiring two supporting states on every branch costs 167 exact calls on full VCFs
#: (measured on simulated sets), since many branches have one state. Not derived from real data.
MIN_READS_FOR_DAMAGE_LIKE_SUPPORT = 2

#: Bases from a read end within which a damage-like change on too few reads is weak. The
#: read-end filter has already masked the last DEFAULT_END_POSITIONS (3) bases, so the rule
#: discounted only changes further in, down to read interiors where deamination is rarest
#: (ERR1341839's 4104A, 42 bases from either end, was discounted). With --damage-filter
#: and the matching --library-type, on simulated flat-damage sets (dmg1x, dmg01x;
#: 400 nodes per tree) and decaying-rate sets (double-stranded ~1x and ~0.3x,
#: single-stranded ~1x; 300 per tree), totals over both trees: the rule anywhere, 12 wrong
#: and 1,545 exact; no rule, 243 and 1,890; within 5 bases, 20 and 1,850; within 10, 18 and
#: 1,775; within 20, 16 and 1,606. Those simulators damage only the last 5 bases; on
#: simulated sets whose damage decays over 20 bases (0.30 x 0.78^d, double-stranded ~1x
#: and ~0.3x, single-stranded ~1x; 250 per tree) 10 gave 28 wrong and 861 exact, 20 gave
#: 12 and 783. 20 by owner decision (TASKS.md A31). Counting only the read end where the
#: library's damage makes the base (C>T at the left end, G>A at the right, double-stranded)
#: gave more exact calls but more wrong ones on 7 of 16 set/tree pairs, so it is not used.
#: Not derived from real data.
MAX_DAMAGE_LIKE_END_DISTANCE = 20

#: Kept sites of each branch just below the root that must be observed in the root's
#: state (and no site in the branch's) before the root is reported (TASKS.md A26). With
#: one, a single site that a few of the branch's descendants carry back in the root's
#: state (9347A, 10915T, 16230A) still confirms the root for every sample of those few;
#: two need two independent reversions. Tree nodes that carry the root's state at one or
#: more / two or more kept sites of their own top branch, so that a sparse sample showing
#: just those could be confirmed as the root: 54 / 0 (rCRS tree), 44 / 0 (RSRS tree). On
#: random probes (8,000 per tree and size, 30-1000 tree positions of a random
#: node) no non-root sample is called the root with either; with the rule before (any
#: site, one) 26 were (10 rCRS tree, 16 RSRS tree). The cost is on the RSRS N-masked at
#: random (40 seeds, both trees alike): root kept 32 / 6 / 1 of 40 at 50 / 20 / 10% shown,
#: against 40 / 22 / 8 with one kept site. Not derived from real data.
MIN_ROOT_ANCESTRAL_SITES = 2

#: Share of a branch's descendants (tree nodes below it) that must carry a state of the
#: branch for that site, seen in the root's state, to count towards confirming the root.
#: The shares on the two bundled trees, for the branches just below the root, are 1.0 at
#: most sites, then 0.999 (16230), 0.994 (10915), 0.97 (9347), and below a gap 0.94
#: (12720), 0.93 (11914), 0.86-0.87 (146), 0.69 (263) and 0.03-0.04 (182); the
#: false roots found then rested on 182, 146 and 11914. With two sites required, 0.90, 0.95 and 0.99
#: all leave no node exposed (see MIN_ROOT_ANCESTRAL_SITES); one reversion short of it are
#: 504 / 54 / 48 nodes (rCRS tree; RSRS tree 384 / 44 / 39), so one sequencing error away
#: from a false root. 0.95, in the gap between 0.94 and 0.97, costs 4 of 40 RSRS kept at
#: 50% shown against 0.90 (32 against 36) for a tenth of the nodes one error away. The
#: shares come from the trees: tests/test_core/test_kept_sites.py pins every count behind
#: them and fails, saying to re-derive this value, when a tree update changes one.
MIN_KEPT_SHARE = 0.95

#: Most sites at which a sample confirmed at the root may differ from it, in a sample that
#: shows the whole genome: root states it is seen not to carry, and substitutions it shows
#: where the root has rCRS's base. The longest branch of either bundled tree changes 31
#: (rCRS tree) or 33 (RSRS tree) states; 99.5% change 17 or fewer. A sample further from
#: the root than that is unlike any step the tree records between a haplogroup and its
#: parent: an outgroup or archaic sequence, another species, or a mixture, not the human
#: root (TASKS.md A26). The RSRS plus k random transitions is the root up to k = 33 and NA
#: from k = 34. Not derived from real data.
#:
#: A sample showing a share f of the genome can show only the differences that fall in
#: it, about f of them, so the limit is on differences per base shown (TASKS.md A32,
#: owner decision): MAX_ROOT_DIFFERENCES * f, rounded to the nearest whole site (half
#: up), is the most it may show (``root_difference_limit``). f is the profile's
#: ``coverage_fraction`` (positions with a call, over 16,569; every position for a VCF,
#: less its no-calls): the positions where a difference could have been seen. Rounding
#: to the nearest site, not down, because no input calls 3107 (rCRS's placeholder N): a
#: full sequence shows 16,568 positions and 33 * f is 32.998, which must still allow 33.
#: There is no floor: below f = 1/66 the limit is 0, but confirming the root needs two
#: kept sites of each branch below it shown (13 sites in all), which a sample showing a
#: few per cent of the genome almost never does; on the RSRS + k probes (40 seeds, both
#: trees) a floor of one or two differences changed no call at any share shown. With the
#: limit fixed at 33, RSRS + 50 at 50% shown was the root 30 of 40 times; scaled, 1.
MAX_ROOT_DIFFERENCES = 33

#: Strong (not weak) states a node's own branch needs, in read input (BAM or CRAM), when its
#: parent's branch changes something and none of it was observed (TASKS.md A25, owner
#: decision). At low depth most branches are unobserved, and a node whose branch is one
#: state seen with a sequencing error or a deaminated base was reported with nothing
#: between it and the sample's true lineage to contradict it. On the simulated sets (400
#: nodes per tree, both trees; BAM at 0.1-5x, 150- and 50-base reads, clean, 0.5% and 2%
#: errors, damage with and without --damage-filter) two took wrong calls from 1,290 to 183
#: for 3,902 exact calls (1,766 more NA, all at 0.1x), nearly all below 2x: about one exact
#: call per wrong one at 0.1x, 11 to 38 at 0.5-1x. It changes no call on complete data. On
#: sparse FASTA, HSD and VCF it would cost 79-103 exact calls per 800 for no wrong one, so
#: it is limited to reads. Not derived from real data.
MIN_SUPPORT_BELOW_UNOBSERVED = 2

#: Branches of the tree on which a state must change fewer times than this for a conflict
#: there to show the sample is off a branch (TASKS.md A30, owner decision). A node is not
#: reported below an ancestor whose branch has no strong support and such a conflict; the
#: back-off goes on above that ancestor. A state changed on many branches (3010A on 20,
#: 16311C on 182) is often lost again by a private back mutation, so a conflict there says
#: little; so does one a later branch on the node's path undoes. On the simulated sets
#: (400 nodes per tree, both trees; complete, perturbed, sparse and read input), with
#: MIN_SUPPORT_BELOW_UNOBSERVED in place, it took wrong calls from 201 to 156 (34 of the 45
#: in BAM at 0.1x) for 122 exact calls, none on complete data. Counting every conflict,
#: undone ones included, cost 34 exact calls per 800 on complete data (mostly descendants
#: of A2 backed off to A); counting only those at states on fewer than 10 branches, 6.
#: Not derived from real data.
STABLE_CONFLICT_BRANCHES = 10
#: Warning of a sample at the root that differs from it at more than MAX_ROOT_DIFFERENCES
ROOT_TOO_DISTANT = "ROOT_TOO_DISTANT"

_BASES = frozenset("ACGT")
#: Marks a change that drops an insertion (``~.1A``: the insertion ``.1A`` lost), so that
#: it is keyed apart from substitutions at the insertion's anchor
LOST_INSERTION = "~"
#: Observed alleles that are a base or a deletion (not N or another ambiguity code)
_SHOWN = _BASES | {DELETED}


@dataclass(frozen=True)
class BranchEvidence:
    """Counts of a node's own branch states: observed as expected, observed against, not
    observed; and how many of those observed as expected were weak observations. A weak
    observation against the branch is counted as not observed."""

    support: int
    conflict: int
    unobserved: int
    #: Of ``support``, states whose observation is too weak to be the only support
    weak_support: int = 0

    @property
    def is_supported(self) -> bool:
        """At least one state observed as expected and none against; or, with up to
        TOLERATED_CONFLICTS against, at least MIN_SUPPORT_WITH_CONFLICT as expected that are
        not weak. Weak support (a damage-like change on one read) never supports a branch on
        its own, and does not count towards outweighing a conflict."""
        if self.support <= self.weak_support:
            return False
        if self.conflict == 0:
            return self.support >= MIN_BRANCH_SUPPORT
        strong = self.support - self.weak_support
        return self.conflict <= TOLERATED_CONFLICTS and strong >= MIN_SUPPORT_WITH_CONFLICT


@dataclass(frozen=True)
class Placement:
    """Where the sample was placed.

    Attributes:
        node: The node to report; None if no node from the start up to the root is
            supported, or the back-off reached a root that is not confirmed
        start: Name of the best node, or of the common ancestor of the nodes tied with it
        best: Name of the best-scoring node (the first in the scorer's order)
        tied: Names of the nodes tied for the best score, in the scorer's order
        stopped_at: Name of the root when the back-off reached it and it is not
            confirmed (``root_is_confirmed``) or the sample is too far from it; None
            otherwise
        refusal: ROOT_TOO_DISTANT when the root was confirmed but the sample is too far
            from it; None otherwise
        root_sites: For a call at the root, (kept sites of the branches just below it
            observed in the root's state, kept sites); None otherwise
    """

    node: Optional[PhyloNode]
    start: str
    best: str
    tied: Tuple[str, ...]
    stopped_at: Optional[str] = None
    refusal: Optional[str] = None
    root_sites: Optional[Tuple[int, int]] = None


def best_score(scores: Sequence[Tuple[str, float]]) -> float:
    """The highest score. Not always the first: ``score_all`` orders scores within
    TIE_TOLERANCE of the highest by evidence, so the first may be up to that much lower."""
    return max(score for _, score in scores)


def _tied_names(scores: Sequence[Tuple[str, float]]) -> Tuple[str, ...]:
    """The nodes within TIE_TOLERANCE of the highest score, in the order given."""
    best = best_score(scores)
    return tuple(name for name, score in scores if best - score <= TIE_TOLERANCE)


def tie_groups(scores: Sequence[float]) -> List[int]:
    """For scores sorted highest first, the number of each one's tie group (TASKS.md G15).

    A group is every score within TIE_TOLERANCE of the group's highest, measured as
    ``_tied_names`` measures the tied best, so the first group is exactly what the back-off
    takes as tied; the first score further down starts the next group. Rounding to a grid
    would split two scores 1e-12 apart on either side of a grid line, and chaining each
    score to its neighbour would tie a run of small steps that together exceed the
    tolerance. The boundary itself is exact only to float error: a difference within about
    1e-16 of TIE_TOLERANCE may fall either side, as it does in ``_tied_names``.
    """
    groups: List[int] = []
    group = -1
    top = math.inf
    for score in scores:
        if top - score > TIE_TOLERANCE:
            top = score
            group += 1
        groups.append(group)
    return groups


def _rsrs_states() -> FrozenSet[StateKey]:
    """The RSRS root's substitutions against rCRS."""
    rcrs, rsrs = rcrs_sequence(), rsrs_root_sequence()
    return frozenset(
        (i + 1, base)
        for i, (ref, base) in enumerate(zip(rcrs, rsrs, strict=True))
        if ref != base and ref in _BASES and base in _BASES
    )


def rsrs_nodes(tree: Phylotree, expected: ExpectedStates) -> List[PhyloNode]:
    """The nodes whose substitutions are exactly the RSRS root's. A tree without one (a
    custom or exported subtree) is rooted at its own top node (TASKS.md E8)."""
    rsrs = _rsrs_states()
    return [
        node
        for node in tree.nodes.values()
        if {(p, k) for p, k in expected(node) if k in _BASES} == rsrs
    ]


def _phylogenetic_root(tree: Phylotree, expected: ExpectedStates) -> PhyloNode:
    """The node whose substitutions are exactly the RSRS root's (the deepest if several),
    or the tree's own top node if none is."""
    matches = rsrs_nodes(tree, expected)
    top = tree.get_root()
    if not matches:
        if top is None:
            raise ValueError("the tree has no root")
        return top
    return max(matches, key=lambda n: len(n.get_path_from_root()))


def phylogenetic_parents(tree: Phylotree, expected: ExpectedStates) -> Mapping[str, Optional[str]]:
    """Each node's parent when the tree is rooted at the most recent common ancestor.

    The rCRS tree is written rooted at rCRS (H2a2a1): its path from the top down to
    mt-MRCA runs against the direction of descent, so on that path each node's parent is
    the node below it. A tree already rooted at the RSRS is returned as written.
    """
    parents: Dict[str, Optional[str]] = {
        name: node.parent.haplogroup if node.parent is not None else None
        for name, node in tree.nodes.items()
    }
    root = _phylogenetic_root(tree, expected)
    spine = [node.haplogroup for node in root.get_path_from_root()]
    # Consecutive pairs: spine[1:] is one shorter by design
    for upper, lower in zip(spine, spine[1:], strict=False):
        parents[upper] = lower
    parents[root.haplogroup] = None
    return MappingProxyType(parents)


def _lineage(name: str, parents: Mapping[str, Optional[str]]) -> List[str]:
    """``name`` and its ancestors, root first."""
    chain: List[str] = []
    current: Optional[str] = name
    while current is not None:
        chain.append(current)
        current = parents[current]
    return chain[::-1]


def common_ancestor(names: Sequence[str], parents: Mapping[str, Optional[str]]) -> str:
    """The deepest node that is an ancestor of (or is) every node named.

    Raises:
        ValueError: If no names are given, or they share no ancestor
    """
    if not names:
        raise ValueError("no nodes to find a common ancestor of")
    shared = _lineage(names[0], parents)
    for name in names[1:]:
        lineage = set(_lineage(name, parents))
        shared = [n for n in shared if n in lineage]
    if not shared:
        raise ValueError("the nodes share no ancestor")
    return shared[-1]


def _by_position(states: Set[StateKey]) -> Dict[int, str]:
    """Substitution and deletion states by position (insertions have their own slots)."""
    return {pos: key for pos, key in states if not _is_insertion(pos, key)}


def branch_states(
    own: Set[StateKey], parent: Set[StateKey]
) -> Tuple[FrozenSet[StateKey], FrozenSet[StateKey]]:
    """(states a node adds to its parent's, parent states it drops without replacing at
    that position)."""
    added = frozenset(own - parent)
    own_positions = _by_position(own)
    dropped = frozenset(
        (pos, key)
        for pos, key in parent - own
        if _is_insertion(pos, key) or pos not in own_positions
    )
    return added, dropped


def _base_at(states: Set[StateKey], pos: int) -> str:
    """The base ``states`` give at ``pos``: their substitution there, else rCRS's base."""
    key = _by_position(states).get(pos)
    return key if key is not None else rcrs_sequence()[pos - 1]


def branch_evidence(
    own: Set[StateKey], parent: Set[StateKey], carries: Carries, weak: Optional[Weak] = None
) -> BranchEvidence:
    """How the sample's observations bear on the branch from ``parent`` to ``own``.

    ``weak`` is asked about each substitution observed: as a change from the parent's
    state when it supports the branch, from the node's state when it is against it (a
    dropped state takes the node back to rCRS's base at its position). A weak observation
    against the branch counts as unobserved, as a weak one for it counts only beside others.
    """
    flags = [
        (outcome, is_weak) for outcome, is_weak, _ in branch_outcomes(own, parent, carries, weak)
    ]
    return BranchEvidence(
        support=sum(1 for o, _ in flags if o is True),
        conflict=sum(1 for o, w in flags if o is False and not w),
        unobserved=sum(1 for o, w in flags if o is None or (o is False and w)),
        weak_support=sum(1 for o, w in flags if o is True and w),
    )


def branch_outcomes(
    own: Set[StateKey], parent: Set[StateKey], carries: Carries, weak: Optional[Weak]
) -> List[Tuple[Optional[bool], bool, StateKey]]:
    """Each state the branch from ``parent`` to ``own`` changes: (whether the sample is on
    the branch there, True, False or None if unobserved; whether that observation is weak;
    the change, as (position, the node's state there), or for a dropped insertion
    (position, LOST_INSERTION + its key))."""
    added, dropped = branch_states(own, parent)
    # (outcome, position, parent's state, node's state); a dropped state supports the node
    # when the sample does not carry it
    outcomes = [(carries(p, k), p, _base_at(parent, p), k) for p, k in sorted(added)]
    for p, k in sorted(dropped):
        carried = carries(p, k)
        lost = _is_insertion(p, k)
        after = LOST_INSERTION + k if lost else _base_at(own, p)
        outcomes.append((None if carried is None else not carried, p, k, after))

    def is_weak(outcome: Optional[bool], pos: int, before: str, after: str) -> bool:
        if weak is None or outcome is None or not {before, after} <= _BASES:
            return False
        return weak(pos, before if outcome else after)

    return [(o[0], is_weak(*o), (o[1], o[3])) for o in outcomes]


def branch_recurrence(
    tree: Phylotree, parents: Mapping[str, Optional[str]], expected: ExpectedStates
) -> Mapping[StateKey, int]:
    """How many branches of the tree change to each state: (position, the node's state
    there) for every state a branch adds or drops, as ``branch_outcomes`` names the change."""
    counts: Dict[StateKey, int] = {}
    for name in parents:
        own, before = branch_of(tree, parents, expected, name)
        for _, _, change in branch_outcomes(own, before, lambda pos, key: None, None):
            counts[change] = counts.get(change, 0) + 1
    return MappingProxyType(counts)


def stable_conflicts(
    own: Set[StateKey],
    parent: Set[StateKey],
    observed: Tuple[Carries, Optional[Weak]],
    recurrence: Mapping[StateKey, int],
) -> FrozenSet[StateKey]:
    """The changes of the branch from ``parent`` to ``own`` observed against (not weakly)
    at states the tree changes on fewer than STABLE_CONFLICT_BRANCHES branches, when no
    state of the branch is observed as expected other than weakly; none otherwise."""
    carries, weak = observed
    outcomes = branch_outcomes(own, parent, carries, weak)
    if any(outcome is True and not is_weak for outcome, is_weak, _ in outcomes):
        return frozenset()
    return frozenset(
        change
        for outcome, is_weak, change in outcomes
        if outcome is False and not is_weak and recurrence.get(change, 0) < STABLE_CONFLICT_BRANCHES
    )


def keeps_change(states: Set[StateKey], change: StateKey) -> bool:
    """Whether a node with ``states`` still has a branch's ``change`` (as
    ``branch_outcomes`` names it): no later branch on its path changed the position
    again."""
    pos, key = change
    if key.startswith(LOST_INSERTION):
        return (pos, key[len(LOST_INSERTION) :]) not in states
    if _is_insertion(pos, key):
        return change in states
    return _base_at(states, pos) == key


def damage_like_on_few_reads(profile: AlleleProfile) -> Weak:
    """The ``weak`` test for a profile: the base observed is a C>T or G>A change from the
    given state, seen on fewer than MIN_READS_FOR_DAMAGE_LIKE_SUPPORT reads, within
    MAX_DAMAGE_LIKE_END_DISTANCE bases of a read end, in input the read-level damage
    filter ran on (``--damage-filter``: the user says the DNA is ancient). A site whose
    distance from the read ends was not recorded counts as near one. Modern input, and
    input without read depth, has no weak observation."""
    ancient = bool(profile.metadata.get(DAMAGE_FILTERED, False))

    def weak(pos: int, state: str) -> bool:
        obs = profile.get_observation(pos) if ancient else None
        if obs is None or (state, obs.major_allele) not in DAMAGE_CHANGES:
            return False
        if obs.depth is None or obs.depth >= MIN_READS_FOR_DAMAGE_LIKE_SUPPORT:
            return False
        distance = obs.read_end_distance
        return distance is None or distance < MAX_DAMAGE_LIKE_END_DISTANCE

    return weak


def _below(name: str, parents: Mapping[str, Optional[str]]) -> List[str]:
    """Every node below ``name``."""
    children: Dict[str, List[str]] = {}
    for child, parent in parents.items():
        if parent is not None:
            children.setdefault(parent, []).append(child)
    found: List[str] = []
    stack = list(children.get(name, ()))
    while stack:
        node = stack.pop()
        found.append(node)
        stack.extend(children.get(node, ()))
    return found


def _poly(pos: int, key: str) -> str:
    """A state written as a poly (``16519C``, ``523d``, ``315.1C``)."""
    return state_of(pos, key).poly


def _is_insertion(pos: int, key: str) -> bool:
    """Whether a state key names an insertion (its slots are not the position's base)."""
    return isinstance(state_of(pos, key), Insertion)


def _keeps(states: Set[StateKey], state: StateKey, dropped: bool, base: str) -> bool:
    """Whether a node with ``states`` keeps a branch's state: carries an added state (for a
    substitution, has ``base`` at its position), or still lacks a dropped insertion."""
    pos, key = state
    if _is_insertion(pos, key):
        return (state in states) != dropped
    return _base_at(states, pos) == base


def branch_keeping(
    tree: Phylotree,
    parents: Mapping[str, Optional[str]],
    name: str,
    expected: ExpectedStates,
) -> Mapping[StateKey, Optional[Tuple[int, int]]]:
    """For each state of the branch from ``name``'s parent to ``name`` (as
    ``branch_states`` gives them): (nodes below ``name`` that keep it, nodes below
    ``name``), or None for a state at a hotspot poly (in the branch's or the parent's
    state), which can never confirm anything: those polys are left out of every sample
    (TASKS.md A20)."""
    own, before = branch_of(tree, parents, expected, name)
    added, dropped = branch_states(own, before)
    hotspots = frozenset(tree.hotspot_polys)
    below = [expected(tree.nodes[n]) for n in _below(name, parents)]
    counts: Dict[StateKey, Optional[Tuple[int, int]]] = {}
    for state in sorted(added | dropped):
        pos, key = state
        base = _base_at(own, pos)
        if {_poly(pos, key), _poly(pos, base), _poly(pos, _base_at(before, pos))} & hotspots:
            counts[state] = None
            continue
        keeping = sum(1 for states in below if _keeps(states, state, state in dropped, base))
        counts[state] = (keeping, len(below))
    return MappingProxyType(counts)


def kept_branch_states(
    tree: Phylotree,
    parents: Mapping[str, Optional[str]],
    name: str,
    expected: ExpectedStates,
) -> FrozenSet[StateKey]:
    """The states of the branch from ``name``'s parent to ``name`` that at least
    MIN_KEPT_SHARE of the nodes below ``name`` keep (``branch_keeping``); never a state
    at a hotspot poly. A node with nothing below it keeps all."""
    return frozenset(
        state
        for state, counts in branch_keeping(tree, parents, name, expected).items()
        if counts is not None and (not counts[1] or counts[0] >= MIN_KEPT_SHARE * counts[1])
    )


def kept_root_child_states(
    tree: Phylotree,
    parents: Mapping[str, Optional[str]],
    root: str,
    expected: ExpectedStates,
) -> Mapping[str, FrozenSet[StateKey]]:
    """``kept_branch_states`` of each branch just below ``root``."""
    return MappingProxyType(
        {
            name: kept_branch_states(tree, parents, name, expected)
            for name, parent in parents.items()
            if parent == root
        }
    )


@dataclass(frozen=True)
class Rooting:
    """A tree rooted at its most recent common ancestor, as the back-off reads it: built
    whole by ``root_tree``, so parents never come without the kept sites that confirm
    the root.

    Attributes:
        parents: ``phylogenetic_parents``
        kept: ``kept_root_child_states`` of the root
        root_assumed: True if no node equals the RSRS and the tree was rooted at its top
            node (TASKS.md E8)
        recurrence: ``branch_recurrence``
    """

    parents: Mapping[str, Optional[str]]
    kept: Mapping[str, FrozenSet[StateKey]]
    root_assumed: bool
    recurrence: Mapping[StateKey, int]


def root_tree(tree: Phylotree, expected: ExpectedStates) -> Rooting:
    """The ``Rooting`` of ``tree``."""
    parents = phylogenetic_parents(tree, expected)
    root = next(name for name, parent in parents.items() if parent is None)
    return Rooting(
        parents=parents,
        kept=kept_root_child_states(tree, parents, root, expected),
        root_assumed=not rsrs_nodes(tree, expected),
        recurrence=branch_recurrence(tree, parents, expected),
    )


def _only_at(carries: Carries, states: FrozenSet[StateKey]) -> Carries:
    """``carries``, with every state not in ``states`` read as unobserved."""
    return lambda pos, key: carries(pos, key) if (pos, key) in states else None


def root_support(
    tree: Phylotree,
    parents: Mapping[str, Optional[str]],
    root: str,
    expected: ExpectedStates,
    carries: Carries,
    weak: Optional[Weak] = None,
    kept: Optional[Mapping[str, FrozenSet[StateKey]]] = None,
) -> Optional[Tuple[int, int]]:
    """(kept sites observed in the root's state, kept sites), over the branches just below
    the root, if the sample is shown to be at the root, not merely not shown below it:
    every branch just below the root that changes something has at least
    MIN_ROOT_ANCESTRAL_SITES of its kept sites observed in the root's state, and no site
    at all (other than weak observations) in its own (TASKS.md A26). None otherwise.

    ``kept`` is ``kept_root_child_states`` for this root, computed here if not given.
    """
    if kept is None:
        kept = kept_root_child_states(tree, parents, root, expected)
    own = expected(tree.nodes[root])
    shown = total = 0
    for name, states in kept.items():
        child = expected(tree.nodes[name])
        every = branch_evidence(child, own, carries, weak)
        # A child with no state of its own (the RSRS tree's written top node) shows nothing
        if not every.support + every.conflict + every.unobserved:
            continue
        counted = branch_evidence(child, own, _only_at(carries, states), weak)
        if every.support != every.weak_support or counted.conflict < MIN_ROOT_ANCESTRAL_SITES:
            return None
        shown, total = shown + counted.conflict, total + len(states)
    return (shown, total) if total else None


def root_is_confirmed(
    tree: Phylotree,
    parents: Mapping[str, Optional[str]],
    root: str,
    expected: ExpectedStates,
    carries: Carries,
    weak: Optional[Weak] = None,
    kept: Optional[Mapping[str, FrozenSet[StateKey]]] = None,
) -> bool:
    """Whether ``root_support`` confirms the root."""
    return root_support(tree, parents, root, expected, carries, weak, kept) is not None


def differences_from(profile: AlleleProfile, carries: Carries) -> Differences:
    """The ``differences`` test for a profile: of a node's substitutions (and deletions),
    those the sample is seen not to carry, plus the positions where the sample shows a base
    other than rCRS's and the node expects rCRS's."""
    rcrs = rcrs_sequence()

    def differences(states: Set[StateKey]) -> int:
        expects = _by_position(states)
        missing = sum(1 for pos, key in expects.items() if carries(pos, key) is False)
        extra = sum(
            1
            for pos, obs in profile.observations.items()
            if pos not in expects
            and obs.major_allele in _SHOWN
            and obs.major_allele != rcrs[pos - 1]
        )
        return missing + extra

    return differences


def root_difference_limit(shown: float) -> int:
    """The most differences from the root a sample showing the share ``shown`` of the
    genome may have: MAX_ROOT_DIFFERENCES * shown, to the nearest whole site, half up."""
    return math.floor(MAX_ROOT_DIFFERENCES * shown + 0.5)


def too_distant_from(profile: AlleleProfile, carries: Carries) -> TooDistant:
    """The ``too_distant`` test for a profile: it differs from the states
    (``differences_from``) at more than ``root_difference_limit`` of the share of the
    genome it shows (TASKS.md A32)."""
    differences = differences_from(profile, carries)
    limit = root_difference_limit(profile.coverage_fraction())
    return lambda states: differences(states) > limit


def _at_root(
    tree: Phylotree,
    parents: Mapping[str, Optional[str]],
    placement: Placement,
    checks: Tuple[ExpectedStates, Carries, Optional[Weak], Optional[TooDistant]],
    kept: Optional[Mapping[str, FrozenSet[StateKey]]],
) -> Placement:
    """``placement``, whose node is the root, kept only if the root is confirmed and the
    sample is not too far from it (``too_distant_from``); else no node, stopped at the
    root."""
    assert placement.node is not None
    root = placement.node.haplogroup
    expected, carries, weak, too_distant = checks
    support = root_support(tree, parents, root, expected, carries, weak, kept)
    if support is None:
        return replace(placement, node=None, stopped_at=root)
    if too_distant is not None and too_distant(expected(placement.node)):
        return replace(placement, node=None, stopped_at=root, refusal=ROOT_TOO_DISTANT)
    return replace(placement, root_sites=support)


def branch_of(
    tree: Phylotree, parents: Mapping[str, Optional[str]], expected: ExpectedStates, name: str
) -> Tuple[Set[StateKey], Set[StateKey]]:
    """(``name``'s expected states, its parent's). The root's branch is its difference
    from the reference (rCRS)."""
    parent = parents[name]
    before = expected(tree.nodes[parent]) if parent is not None else set()
    return expected(tree.nodes[name]), before


def _below_unobserved_branch(
    tree: Phylotree,
    parents: Mapping[str, Optional[str]],
    expected: ExpectedStates,
    name: str,
    evidence: BranchEvidence,
    observed: Tuple[Carries, Optional[Weak]],
) -> bool:
    """Whether ``name``'s branch, with ``evidence``, has fewer than
    MIN_SUPPORT_BELOW_UNOBSERVED strong states while the branch above it was not observed
    at all (a weak observation against it counts as unobserved). The branch above is the
    nearest ancestor's that changes something: a parent whose branch changes nothing
    (U5a2b1) is looked through."""
    if evidence.support - evidence.weak_support >= MIN_SUPPORT_BELOW_UNOBSERVED:
        return False
    carries, weak = observed
    ancestor = parents[name]
    while ancestor is not None:
        above = branch_evidence(*branch_of(tree, parents, expected, ancestor), carries, weak)
        if above.support + above.conflict + above.unobserved:
            return above.support + above.conflict == 0
        ancestor = parents[ancestor]
    return False


def _below_contradicted_branch(
    parents: Mapping[str, Optional[str]],
    name: str,
    states: Set[StateKey],
    conflicts_of: Callable[[str], FrozenSet[StateKey]],
) -> bool:
    """Whether the sample is off the branch of an ancestor of ``name`` (whose expected
    states are ``states``): the ancestor's ``stable_conflicts`` include a change ``name``
    keeps (``keeps_change``). A change a later branch undoes says nothing against
    ``name``: its samples show the later state. The root has no parent branch: its branch
    is its difference from rCRS, which an rCRS sample contradicts at every state, so it is
    not asked."""
    ancestor = parents[name]
    while ancestor is not None and parents[ancestor] is not None:
        if any(keeps_change(states, change) for change in conflicts_of(ancestor)):
            return True
        ancestor = parents[ancestor]
    return False


def place(
    tree: Phylotree,
    parents: Mapping[str, Optional[str]],
    scores: Sequence[Tuple[str, float]],
    expected: ExpectedStates,
    carries: Carries,
    weak: Optional[Weak] = None,
    kept: Optional[Mapping[str, FrozenSet[StateKey]]] = None,
    too_distant: Optional[TooDistant] = None,
    reads: bool = False,
    recurrence: Optional[Mapping[StateKey, int]] = None,
) -> Placement:
    """Apply the back-off rule to the scorer's ranking.

    Args:
        tree: The tree the scores are for
        parents: ``phylogenetic_parents(tree, expected)``
        scores: (node name, score), best first; must not be empty
        expected: A node's expected (position, state key) set
        carries: Whether the sample carries a (position, state key)
        weak: Whether an observed change is too weak to count on its own
        kept: ``kept_root_child_states`` of the phylogenetic root, if already computed
        too_distant: Whether the sample is too far from a node's states (a root call it
            holds for is refused, ``too_distant_from``); no limit if None
        reads: Whether the input is reads (BAM or CRAM): a node whose parent's branch was
            not observed then needs MIN_SUPPORT_BELOW_UNOBSERVED strong states
        recurrence: ``branch_recurrence`` of the tree, if already computed

    Returns:
        The placement; its node is None when not even the root is supported, or the walk
        reached the root and it is not confirmed or the sample is too far from it
        (``stopped_at`` names it)

    Raises:
        ValueError: If ``scores`` is empty
    """
    if not scores:
        raise ValueError("no scores to place")
    tied = _tied_names(scores)
    start = common_ancestor(tied, parents)
    if recurrence is None:
        recurrence = branch_recurrence(tree, parents, expected)
    conflicts: Dict[str, FrozenSet[StateKey]] = {}

    def conflicts_of(name: str) -> FrozenSet[StateKey]:
        if name not in conflicts:
            own, before = branch_of(tree, parents, expected, name)
            conflicts[name] = stable_conflicts(own, before, (carries, weak), recurrence)
        return conflicts[name]

    current: Optional[str] = start
    while current is not None:
        evidence = branch_evidence(*branch_of(tree, parents, expected, current), carries, weak)
        if (
            evidence.is_supported
            and not (
                reads
                and _below_unobserved_branch(
                    tree, parents, expected, current, evidence, (carries, weak)
                )
            )
            # Nothing below an ancestor the sample is off is reported (TASKS.md A30)
            and not _below_contradicted_branch(
                parents, current, expected(tree.nodes[current]), conflicts_of
            )
        ):
            break
        current = parents[current]
    node = tree.nodes[current] if current is not None else None
    placement = Placement(node=node, start=start, best=scores[0][0], tied=tied)
    if current is not None and parents[current] is None:
        checks = (expected, carries, weak, too_distant)
        return _at_root(tree, parents, placement, checks, kept)
    return placement
