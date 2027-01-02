"""Which node to report: the back-off rule of TASKS.md A1.

The scorer ranks every node. The call starts from the best node, or from the common ancestor
of all nodes tied with it, and backs off towards the root until it reaches a node whose own
branch the sample supports: at least one of the states that branch changes was observed in
the node's state, and none was observed against it (or one against, if at least three were
observed as expected: ``BranchEvidence.is_supported``). A node whose branch states were all
unobserved is never reported. The root's branch is its difference from rCRS; if not even the
root is supported there is no call.

On complete input (``evehap.core.complete_input``: at least 0.99 of the genome shown, and
reads at a mean depth of 15 or more) a branch with states against it is supported when more
are observed as expected than against (``BranchEvidence.is_supported_when_complete``,
TASKS.md A42, owner decision): there a state against a branch is the sample's own, not a
gap or a misread base. And on complete input the rule of TASKS.md A30 below is applied
only to a sample no nearer the node the walk starts from than the reference
(``nearer_reference``, TASKS.md A42): any other is given the node whose own branch it
supports, whatever it shows at an ancestor's branch, unless both of these hold
(TASKS.md A42, owner decision of 2026-12-31, coord ruling R-247; candidate ``EHCAW`` of
the depth harness): no state for a branch below the contradicted ancestor is at a state the tree
changes on fewer than STABLE_CONFLICT_BRANCHES branches
(``_unsupported_below_contradicted_branch``), and below the node the walk would have
stopped at with A30 applied the states observed as expected are no more than those
against, summed over every branch down to the node's own (``_outnumbered_below``). One
recurrent state for a node below one stable state against its parent is not enough: H
with 182T and without 6776C is H, not H3am. Every other rule here applies to complete
input as to any other.

In read input (BAM or CRAM), a node whose parent's branch changes something and was not
observed at all also needs MIN_SUPPORT_BELOW_UNOBSERVED strong states of its own
(TASKS.md A25): at low depth one erroneous or deaminated base is otherwise enough.

Nothing is reported below an ancestor whose branch the sample is off (TASKS.md A30): no
state of it observed as expected, other than weakly, and one observed against at a state
the tree changes on fewer than STABLE_CONFLICT_BRANCHES branches, which the node keeps (no
later branch on its path changes the position again). The back-off goes on above it.
On complete input that holds only for a sample with no more variants than it has
differences from the node the walk starts from: the reference's own haplogroup expects
nothing and so scores at most a half beside the one node that carries a private variant
of the sample (the rCRS with 5459T would be D4a1g, from which it differs at 34 sites).

The root is every sample's ancestor, so a sample with no evidence below it reached it.
It is reported only when positively supported (TASKS.md A26, owner decision): each branch
just below it has at least MIN_ROOT_ANCESTRAL_SITES sites observed in the root's state and
none observed (other than weakly) in the branch's own. Only sites the branch's descendants
keep count (``kept_root_child_states``): a site most of them carry back in the root's state
(182C below L1'2'3'4'5'6) does not show the sample is off the branch. Otherwise there is no
call, and the placement records that the back-off stopped at the root
(``Placement.stopped_at``).

A sample the walk places nowhere is tested once more, as the reference's own haplogroup
(TASKS.md A36): the scored node that expects nothing (H2a2a1, the rCRS; read from the tree,
``reference_haplogroups``). It can explain none of a sample's variants, so it scores at
most a half beside any node that carries one of them, and a sample a few private
variants from the reference started its walk on that node's lineage and found nothing. The
reference's haplogroup is reported if it passes the tests above as it stands (its own
branch supported, by the test for input that is not complete whatever the input; the read
rule; no ancestor's branch the sample is off) and the sample
differs from it by at most REFERENCE_FALLBACK_MAX_PRIVATE variants, marked
``Placement.reference_fallback``. A sample with more is not beside the reference: a
partial sequence filled in with rCRS, or a variant-only VCF of a few regions, shows
another lineage's variants on what looks like the reference, and stays without a call. A
sample refused as too far from the root is not tested: that refusal says it is unlike any
lineage of the tree.

"Ancestor" is meant phylogenetically: the tree is rooted at the most recent common ancestor
even where the file is written rooted at rCRS (see ``phylogenetic_parents``).

A branch's states are the differences between the node's expected state and its parent's:
states the node adds must be carried, and states of the parent it drops (a back mutation to
the reference) must not be.
"""

import math
from collections.abc import Callable, Mapping, Sequence, Set
from dataclasses import dataclass, replace
from functools import cache, partial
from operator import itemgetter
from types import MappingProxyType

# A tree's ancestry moved to ancestry (TASKS.md I4, A42); re-exported here, as before
from evehap.core import either
from evehap.core.ancestry import (  # noqa: F401
    _below,
    _lineage,
    _phylogenetic_root,
    _rsrs_states,
    common_ancestor,
    phylogenetic_parents,
    rsrs_nodes,
)

# A branch's evidence moved to branch_evidence (TASKS.md I4); its names are re-exported
# here, as before the move
from evehap.core.branch_evidence import (  # noqa: F401
    _BASES,
    DAMAGE_CHANGES,
    LOST_INSERTION,
    MAX_DAMAGE_LIKE_END_DISTANCE,
    MIN_BRANCH_SUPPORT,
    MIN_READS_FOR_DAMAGE_LIKE_SUPPORT,
    MIN_SUPPORT_WITH_CONFLICT,
    STABLE_CONFLICT_BRANCHES,
    TOLERATED_CONFLICTS,
    BranchEvidence,
    Carries,
    ExpectedStates,
    StateKey,
    Weak,
    _base_at,
    _by_position,
    _is_insertion,
    branch_evidence,
    branch_of,
    branch_outcomes,
    branch_recurrence,
    branch_states,
    damage_like_on_few_reads,
    keeps_change,
    stable_conflicts,
    stable_support,
)
from evehap.core.contradicted import (
    _below_contradicted_branch,
    _unsupported_below_contradicted_branch,
)
from evehap.core.indel_events import event_count, missing_positions, run_starts
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.polys import DELETED, state_of
from evehap.core.profile import AlleleProfile, other_states_apart
from evehap.core.ranking import Ranking
from evehap.core.roots import rcrs_sequence

#: Sites at which the sample, as observed, differs from a node's expected states
Differences = Callable[[set[StateKey]], int]
#: Whether the sample is too far from a node's expected states to be at that node
TooDistant = Callable[[set[StateKey]], bool]
#: How many private variants the sample's row would list at a node
#: (``evehap.core.reported.private_count``)
PrivateCount = Callable[[PhyloNode], int]

#: Scores closer than this are equal. Scores of equally supported nodes can differ only by
#: the order of float summation (about 1e-16); any real difference in evidence is far
#: larger, so full-coverage calls do not tie with their neighbours.
TIE_TOLERANCE = 1e-9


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

#: Most private variants a sample may have against the reference's own haplogroup for the
#: fallback to report it (TASKS.md A36, ``_as_reference``): the ``extra_mutations`` its row
#: would list there, every one counted, whether the tree knows the variant or not. Without
#: a limit, rCRS carrying only the HVS-I variants of each of the rcrs tree's 189 L0 nodes
#: was H2a2a1 for 75 (8 to 14 listed; 74 had no call at the last release), and with a
#: random tenth of each node's variants for 109 (2 to 15 listed; all no call at that
#: release). 3 stops 75 of the 75 and 104 of the 109 (2 would stop 107, 5 only 89). The
#: four GenBank records the fallback was written for list 1 or 2. rCRS plus 1, 2, 3, 4, 5
#: random variants of the tree, 500 each, took the fallback 8, 2, 0, 0, 0 times, so a
#: limit of 3 leaves what it was measured to reach. Not derived from real data.
REFERENCE_FALLBACK_MAX_PRIVATE = 3

#: Whether a rule applies to the sample, asked only when it would change the walk
Applies = Callable[[], bool]

#: The walk's rules that depend on the input, as ``_backed_off`` takes them: (whether a
#: branch is tested by count, whether TASKS.md A30 is applied, whether a node A30 would
#: refuse is refused where it is not applied, if nothing stable speaks for it and it is
#: outnumbered: ``_refusal``)
Rules = tuple[bool, Applies, bool]
#: The rules for input that is not complete, and for the test of the reference's own
#: haplogroup
STANDING_RULES: Rules = (False, lambda: True, False)
#: The count test with A30 applied to every sample: where a walk on complete input would
#: stop were A30 not dropped
A30_KEPT_RULES: Rules = (True, lambda: True, False)

#: Warning of a sample at the root that differs from it at more than MAX_ROOT_DIFFERENCES
ROOT_TOO_DISTANT = "ROOT_TOO_DISTANT"

#: Observed alleles that are a base or a deletion (not N or another ambiguity code)
_SHOWN = _BASES | {DELETED}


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
        reference_fallback: True when the walk from ``start`` placed nothing and ``node``
            is the reference's own haplogroup, which passed the back-off's tests as it
            stands (TASKS.md A36); ``start``, ``best`` and ``tied`` still tell of the
            walk that failed
    """

    node: PhyloNode | None
    start: str
    best: str
    tied: tuple[str, ...]
    stopped_at: str | None = None
    refusal: str | None = None
    root_sites: tuple[int, int] | None = None
    reference_fallback: bool = False


_SCORE = itemgetter(1)


def best_score(scores: Sequence[tuple[str, float]]) -> float:
    """The highest score. Not always the first: ``score_all`` orders scores within
    TIE_TOLERANCE of the highest by evidence, so the first may be up to that much lower."""
    if isinstance(scores, Ranking):
        return scores.best()
    return max(scores, key=_SCORE)[1]


def _tied_names(scores: Sequence[tuple[str, float]]) -> tuple[str, ...]:
    """The nodes within TIE_TOLERANCE of the highest score, in the order given."""
    if isinstance(scores, Ranking):
        return scores.tied()
    best = best_score(scores)
    return tuple(name for name, score in scores if best - score <= TIE_TOLERANCE)


def tie_groups(scores: Sequence[float]) -> list[int]:
    """For scores sorted highest first, the number of each one's tie group (TASKS.md G15).

    A group is every score within TIE_TOLERANCE of the group's highest, measured as
    ``_tied_names`` measures the tied best, so the first group is exactly what the back-off
    takes as tied; the first score further down starts the next group. Rounding to a grid
    would split two scores 1e-12 apart on either side of a grid line, and chaining each
    score to its neighbour would tie a run of small steps that together exceed the
    tolerance. The boundary itself is exact only to float error: a difference within about
    1e-16 of TIE_TOLERANCE may fall either side, as it does in ``_tied_names``.
    """
    groups: list[int] = []
    group = -1
    top = math.inf
    for score in scores:
        if top - score > TIE_TOLERANCE:
            top = score
            group += 1
        groups.append(group)
    return groups


def _poly(pos: int, key: str) -> str:
    """A state written as a poly (``16519C``, ``523d``, ``315.1C``)."""
    return state_of(pos, key).poly


def _keeps(states: set[StateKey], state: StateKey, dropped: bool, base: str) -> bool:
    """Whether a node with ``states`` keeps a branch's state: carries an added state (for a
    substitution, has ``base`` at its position), or still lacks a dropped insertion."""
    pos, key = state
    if _is_insertion(pos, key):
        return (state in states) != dropped
    return _base_at(states, pos) == base


def branch_keeping(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    name: str,
    expected: ExpectedStates,
) -> Mapping[StateKey, tuple[int, int] | None]:
    """For each state of the branch from ``name``'s parent to ``name`` (as
    ``branch_states`` gives them): (nodes below ``name`` that keep it, nodes below
    ``name``), or None for a state at a hotspot poly (in the branch's or the parent's
    state), which can never confirm anything: those polys are left out of every sample
    (TASKS.md A20)."""
    own, before = branch_of(tree, parents, expected, name)
    added, dropped = branch_states(own, before)
    hotspots = frozenset(tree.hotspot_polys)
    below = [expected(tree.nodes[n]) for n in _below(name, parents)]
    counts: dict[StateKey, tuple[int, int] | None] = {}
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
    parents: Mapping[str, str | None],
    name: str,
    expected: ExpectedStates,
) -> frozenset[StateKey]:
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
    parents: Mapping[str, str | None],
    root: str,
    expected: ExpectedStates,
) -> Mapping[str, frozenset[StateKey]]:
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
        reference: ``reference_haplogroups``
    """

    parents: Mapping[str, str | None]
    kept: Mapping[str, frozenset[StateKey]]
    root_assumed: bool
    recurrence: Mapping[StateKey, int]
    reference: tuple[str, ...]


def root_tree(tree: Phylotree, expected: ExpectedStates) -> Rooting:
    """The ``Rooting`` of ``tree``."""
    parents = phylogenetic_parents(tree, expected)
    root = next(name for name, parent in parents.items() if parent is None)
    return Rooting(
        parents=parents,
        kept=kept_root_child_states(tree, parents, root, expected),
        root_assumed=not rsrs_nodes(tree, expected),
        recurrence=branch_recurrence(tree, parents, expected),
        reference=reference_haplogroups(tree, expected),
    )


def reference_haplogroups(tree: Phylotree, expected: ExpectedStates) -> tuple[str, ...]:
    """The nodes that expect nothing, in the tree's order: the haplogroup of the reference
    every sample is read against (H2a2a1, the rCRS), and the top node of a tree file
    written rooted at it, which holds no sample and is never scored. None in a tree
    without the reference's haplogroup. An either state that contains the rCRS's base
    (``evehap.core.either.is_open``, TASKS.md A43) is nothing expected of the reference."""
    return tuple(
        name
        for name, node in tree.nodes.items()
        if all(either.is_open(pos, key) for pos, key in expected(node))
    )


def _only_at(carries: Carries, states: frozenset[StateKey]) -> Carries:
    """``carries``, with every state not in ``states`` read as unobserved."""
    return lambda pos, key: carries(pos, key) if (pos, key) in states else None


def root_support(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    root: str,
    expected: ExpectedStates,
    carries: Carries,
    weak: Weak | None = None,
    kept: Mapping[str, frozenset[StateKey]] | None = None,
) -> tuple[int, int] | None:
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
        # Sites as branch_evidence counts them: an indel of several bases is one (A34)
        shown, total = shown + counted.conflict, total + event_count(states)
    return (shown, total) if total else None


def root_is_confirmed(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    root: str,
    expected: ExpectedStates,
    carries: Carries,
    weak: Weak | None = None,
    kept: Mapping[str, frozenset[StateKey]] | None = None,
) -> bool:
    """Whether ``root_support`` confirms the root."""
    return root_support(tree, parents, root, expected, carries, weak, kept) is not None


def differences_from(profile: AlleleProfile, carries: Carries) -> Differences:
    """The ``differences`` test for a profile: of a node's substitutions (and deletions),
    those the sample is seen not to carry, plus the positions where the sample shows a base
    other than rCRS's and the node expects rCRS's. A deletion of several bases is one
    difference, the node's or the sample's (``evehap.core.indel_events``, TASKS.md A34)."""
    rcrs = rcrs_sequence()
    # read once, if a count is asked (TASKS.md B23 on A42)
    beside = cache(partial(other_states_apart, profile.observations, rcrs, _SHOWN))

    def differences(states: set[StateKey]) -> int:
        expects = _by_position(states)
        extra = [
            (pos, obs.major_allele)
            for pos, obs in profile.observations.items()
            if pos not in expects
            and obs.major_allele in _SHOWN
            and obs.major_allele != rcrs[pos - 1]
        ]
        extra += [(pos, state) for pos, state in beside() if pos not in expects]
        starts = run_starts(pos for pos, allele in extra if allele == DELETED)
        counted = sum(1 for pos, allele in extra if allele != DELETED or pos in starts)
        return len(missing_positions(expects, carries)) + counted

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
    parents: Mapping[str, str | None],
    placement: Placement,
    checks: tuple[ExpectedStates, Carries, Weak | None, TooDistant | None],
    kept: Mapping[str, frozenset[StateKey]] | None,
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


def _below_unobserved_branch(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    expected: ExpectedStates,
    name: str,
    evidence: BranchEvidence,
    observed: tuple[Carries, Weak | None],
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


def nearer_reference(differences: Differences | None, states: Set[StateKey]) -> bool:
    """Whether the sample is no nearer a node (its expected ``states``) than the reference
    sequence: it differs from the node at as many sites as from the states that expect
    nothing, the reference's own (``differences``: ``differences_from``), or at more.
    Its differences from the reference are its variants. Such a sample carries at most
    half of what the node expects: the rCRS with a few private variants, one of which
    some distant node has (TASKS.md A42). Without a count (None) every sample is taken as
    nearer the reference."""
    if differences is None:
        return True
    return differences(set()) <= differences(set(states))


def walk_rules(complete: bool, differences: Differences | None, states: set[StateKey]) -> Rules:
    """The rules of the walk that depend on the input, as ``_backed_off`` takes them
    (TASKS.md A42): STANDING_RULES for input that is not ``complete``; for complete input
    a branch is tested by count, and TASKS.md A30 is applied only to a sample that is
    ``nearer_reference`` than the node the walk starts from, whose expected states are
    ``states``. That is worked out once, when the walk first meets a node A30 would
    refuse. Such a node, where A30 is not applied, is still refused if nothing stable
    speaks for it and it is outnumbered (``_refusal``)."""
    if not complete:
        return STANDING_RULES
    return (True, cache(partial(nearer_reference, differences, frozenset(states))), True)


def place(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    scores: Sequence[tuple[str, float]],
    expected: ExpectedStates,
    carries: Carries,
    weak: Weak | None = None,
    kept: Mapping[str, frozenset[StateKey]] | None = None,
    too_distant: TooDistant | None = None,
    reads: bool = False,
    recurrence: Mapping[StateKey, int] | None = None,
    reference: Sequence[str] | None = None,
    private: PrivateCount | None = None,
    complete: bool = False,
    differences: Differences | None = None,
) -> Placement:
    """Apply the back-off rule to the scorer's ranking.

    Args:
        tree, parents: The tree the scores are for; ``phylogenetic_parents(tree, expected)``
        scores: (node name, score), best first; ValueError if empty
        expected, carries: A node's expected (position, state key) set; whether the
            sample carries one. weak: whether an observed change is too weak to count
        too_distant: ``too_distant_from``: a root call it holds for is refused; None, no limit
        reads: Whether the input is reads (BAM or CRAM), for MIN_SUPPORT_BELOW_UNOBSERVED
        kept, recurrence, reference: ``kept_root_child_states`` of the phylogenetic root,
            ``branch_recurrence`` and ``reference_haplogroups``, if already computed
        private: ``PrivateCount``, for REFERENCE_FALLBACK_MAX_PRIVATE; None, no limit
        complete, differences: ``profile_is_complete`` and ``differences_from``, for
            ``walk_rules`` (TASKS.md A42); without ``differences``, A30 on every sample

    Returns: the placement; its node is None when no node up to the root is supported, or
        the root (``stopped_at``) is not confirmed or too far, and ``_as_reference`` places none
    """
    if not scores:
        raise ValueError("no scores to place")
    tied = _tied_names(scores)
    start = common_ancestor(tied, parents)
    if recurrence is None:
        recurrence = branch_recurrence(tree, parents, expected)
    observed = (carries, weak)
    rules = walk_rules(complete, differences, expected(tree.nodes[start]))
    current = _backed_off(tree, parents, expected, start, observed, reads, recurrence, rules)
    node = tree.nodes[current] if current is not None else None
    placement = Placement(node=node, start=start, best=scores[0][0], tied=tied)
    if current is not None and parents[current] is None:
        checks = (expected, carries, weak, too_distant)
        placement = _at_root(tree, parents, placement, checks, kept)
    walk = (tree, parents, expected, observed, reads, recurrence)
    return _as_reference(placement, scores, reference, walk, private)


def _as_reference(
    placement: Placement,
    scores: Sequence[tuple[str, float]],
    reference: Sequence[str] | None,
    walk: tuple,
    private: PrivateCount | None = None,
) -> Placement:
    """``placement`` as it is if it placed a node or refused the sample as too far from
    the root; else at the reference's own haplogroup if the back-off's tests accept that
    node as it stands: ``_backed_off`` with the arguments ``walk`` (but its start),
    started there, stays there (TASKS.md A36). Of ``reference``
    (``reference_haplogroups``, computed here if None) the first scored node that passes;
    the phylogenetic root is left to its own rule. A node at which the sample's row would
    list more than REFERENCE_FALLBACK_MAX_PRIVATE private variants (``private``; None,
    no limit) is not reported: the placement stays as the walk left it. The node is
    tested as on input that is not complete, whatever the input (TASKS.md A42 changed the
    walk only; the reference's branch on the bundled trees is one site, which the two
    tests read alike)."""
    if placement.node is not None or placement.refusal is not None:
        return placement
    tree, parents, expected, observed, reads, recurrence = walk
    if reference is None:
        reference = reference_haplogroups(tree, expected)
    scored = {name for name, _ in scores}
    for name in reference:
        if name not in scored or parents.get(name) is None:
            continue
        if _backed_off(tree, parents, expected, name, observed, reads, recurrence) != name:
            continue
        if private is None or private(tree.nodes[name]) <= REFERENCE_FALLBACK_MAX_PRIVATE:
            return replace(
                placement, node=tree.nodes[name], stopped_at=None, reference_fallback=True
            )
    return placement


def _outnumbered_below(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    expected: ExpectedStates,
    name: str,
    observed: tuple[Carries, Weak | None],
    reads: bool,
    recurrence: Mapping[StateKey, int],
) -> bool:
    """Whether the states observed as expected, weak ones not counted, are no more than
    the states observed against, summed over the branches from ``name``'s own up to but
    not including that of the node at which the walk from ``name``'s parent stops with
    A30 applied (``A30_KEPT_RULES``): the stretch A30 would have backed off over. The
    root's branch is its difference from rCRS and is never summed. Asked of a node A30
    would refuse on complete input (TASKS.md A42)."""
    carries, weak = observed
    parent = parents[name]
    top = None
    if parent is not None:
        walk = (tree, parents, expected, parent, observed, reads, recurrence)
        top = _backed_off(*walk, A30_KEPT_RULES)
    held = against = 0
    current: str | None = name
    while current is not None and current != top and parents[current] is not None:
        evidence = branch_evidence(*branch_of(tree, parents, expected, current), carries, weak)
        held += evidence.support - evidence.weak_support
        against += evidence.conflict
        current = parents[current]
    return held <= against


def _refusal(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    expected: ExpectedStates,
    observed: tuple[Carries, Weak | None],
    reads: bool,
    recurrence: Mapping[StateKey, int],
    rules: Rules,
) -> Callable[[str], bool]:
    """Whether a node is refused as below an ancestor whose branch the sample is off
    (TASKS.md A30), as ``rules`` apply it: where A30 is applied, every such node; where
    it is not, such a node if the rules ask it, no stable state speaks for it
    (``_unsupported_below_contradicted_branch``) and it is ``_outnumbered_below``."""
    _, off_ancestors, cumulative = rules
    conflicts: dict[str, frozenset[StateKey]] = {}

    def support_of(name: str) -> int:
        return stable_support(*branch_of(tree, parents, expected, name), observed, recurrence)

    def conflicts_of(name: str) -> frozenset[StateKey]:
        if name not in conflicts:
            own, before = branch_of(tree, parents, expected, name)
            conflicts[name] = stable_conflicts(own, before, observed, recurrence)
        return conflicts[name]

    def refused(name: str) -> bool:
        states = expected(tree.nodes[name])
        if not _below_contradicted_branch(parents, name, states, conflicts_of):
            return False
        if off_ancestors():
            return True
        if not cumulative or not _unsupported_below_contradicted_branch(
            parents, name, states, conflicts_of, support_of
        ):
            return False
        return _outnumbered_below(tree, parents, expected, name, observed, reads, recurrence)

    return refused


def _backed_off(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    expected: ExpectedStates,
    start: str,
    observed: tuple[Carries, Weak | None],
    reads: bool,
    recurrence: Mapping[StateKey, int],
    rules: Rules = STANDING_RULES,
) -> str | None:
    """The first node from ``start`` towards the root whose branch the sample supports
    (``BranchEvidence.supported``), which for reads is not below an unobserved branch
    without enough support of its own, and which is below no branch the sample is off
    (TASKS.md A30); None if none is. ``rules`` is (whether a branch is tested by count,
    as on complete input; whether TASKS.md A30 is applied; whether a node it would refuse
    is refused where it is not applied: ``_refusal``): TASKS.md A42."""
    carries, weak = observed
    by_count = rules[0]
    refused = _refusal(tree, parents, expected, observed, reads, recurrence, rules)
    current: str | None = start
    while current is not None:
        evidence = branch_evidence(*branch_of(tree, parents, expected, current), carries, weak)
        if (
            evidence.supported(by_count)
            and not (
                reads
                and _below_unobserved_branch(
                    tree, parents, expected, current, evidence, (carries, weak)
                )
            )
            # Nothing below an ancestor the sample is off is reported (TASKS.md A30)
            and not refused(current)
        ):
            break
        current = parents[current]
    return current
