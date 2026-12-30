"""Candidate back-off rules for call depth, for measurement only: none is eveHap's rule.

The owner's goal for 2.0 (2026-12-30) is a call at least as deep as Haplogrep 3's on the
same tree, unless Haplogrep 3's deeper call is plainly wrong. On complete sequences eveHap
is less specific only where the back-off (``evehap.core.backoff``) steps up from the
best-scoring node, for one of two recorded reasons:

- the node's own branch has a site against it. ``BranchEvidence.is_supported`` tolerates
  one (TOLERATED_CONFLICTS) beside three for (MIN_SUPPORT_WITH_CONFLICT). The values were
  chosen on simulated input, perturbed complete VCF and 10x BAM, against the strict rule
  (no site against): TASKS.md A1, ``docs/thresholds.md``;
- the node lies below an ancestor whose branch the sample is off (TASKS.md A30,
  STABLE_CONFLICT_BRANCHES): no strong support and a site against at a state the tree
  changes on fewer than 10 branches. Measured to take wrong calls from 201 to 156, 34 of
  the 45 in BAM at 0.1x, "none on complete data".

Both were measured mostly where input is sparse, shallow or damaged. The candidates here
relax them, each a pair of a branch test and a reading of A30 (``RULES``):

- ``current``: eveHap's rule, walked by this module. The control: it must give eveHap's
  own node for every sample.
- ``A``: no back-off. The best-scoring node, or the common ancestor of the nodes tied with
  it, is reported.
- ``B``: a branch is supported when its supporting sites weigh more than those against
  (the scorer's mutation weights); A30 not applied.
- ``C``: the weight test; A30 waived when at least WAIVER_SUPPORT supporting sites at
  states the tree changes on fewer than STABLE_CONFLICT_BRANCHES branches lie below the
  contradicted ancestor (on the node's own branch or between the two).
- ``D``: the weight test; A30 as now.
- ``E``: more sites for the branch than against; A30 as now.
- ``H``: the current branch test; A30 not applied.
- ``EH``: the count test; A30 not applied. ``E`` and ``H`` together, the rule the owner
  chose on 2026-12-30 (TASKS.md A42).
- ``EHN``: the count test; A30 applied only to a sample beside the reference: one whose row
  at the reference's own haplogroup would list at most REFERENCE_FALLBACK_MAX_PRIVATE
  private variants (``evehap.core.backoff``, TASKS.md A36). The reference's haplogroup
  expects nothing, so it scores at most a half beside a node that carries one of the
  sample's variants (TASKS.md A40), and without A30 the rCRS with 5459T is D4a1g. A guard
  proposed for ``EH``, measured here, not built.

In every candidate a weak observation counts as it does now (never a branch's only support,
never against it), a branch with nothing against it needs one strong site for, the read
rule of TASKS.md A25 stands (but under ``A``, which tests nothing), a root is confirmed as
now, and a sample the walk places nowhere is tested as the reference's own haplogroup by
eveHap's own rule (TASKS.md A36).

A candidate is meant only for complete input (``is_complete``); every other sample stays
on eveHap's rule. That is applied by the callers (``depth_candidate``), not here.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from functools import partial
from types import MappingProxyType
from typing import Any

from evehap.core import backoff
from evehap.core.backoff import REFERENCE_FALLBACK_MAX_PRIVATE, Placement, Rooting
from evehap.core.branch_evidence import (
    LOST_INSERTION,
    STABLE_CONFLICT_BRANCHES,
    BranchEvidence,
    Carries,
    StateKey,
    Weak,
    branch_of,
    damage_like_on_few_reads,
    event_outcomes,
    keeps_change,
    stable_conflicts,
)
from evehap.core.profile import READS_FORMAT, AlleleProfile
from evehap.core.reported import private_count

#: One site of a branch: (whether the sample is on the branch there, None if unobserved;
#: whether that observation is weak; the change), as ``event_outcomes`` gives it
Outcome = tuple[bool | None, bool, StateKey]
Weight = Callable[[StateKey], float]

#: Share of the 16,569 positions a sample must show to count as complete. On the fast
#: slice of the simulation (680 samples) the complete cells show 0.9977 to 1.0 (FASTA and
#: HSD 16,568 positions, 3107 never being called; a 30x BAM a few fewer) and no other
#: cell more than 0.88 (BAM at 2x; ``c_array`` 0.24 at most). The coding region alone is
#: 0.93. Not derived from real data.
MIN_COMPLETE_COVERAGE = 0.99
#: Mean read depth (over the positions shown) from which read input counts as complete.
#: Between the simulation's nominal depths, so that no cell straddles it: 20x and 30x
#: cells are at or above it, 10x and below are not. The classifier cannot see damage or
#: a mixture, so the 20x cells with either count as complete. Not derived from real data.
MIN_COMPLETE_READ_DEPTH = 15.0
#: Supporting sites at stable states below a contradicted ancestor that waive A30 (``C``)
WAIVER_SUPPORT = 2


def is_complete(reads: bool, coverage: float, depth: float | None) -> bool:
    """Whether a sample is complete input, from what the classifier knows of it.

    Args:
        reads: Whether the input is reads (BAM or CRAM)
        coverage: ``AlleleProfile.coverage_fraction`` of the profile as scored. A plain
            VCF states no coverage and is taken as showing every position, as the
            classifier takes it everywhere else
        depth: ``AlleleProfile.mean_depth``; only asked of reads

    Returns:
        True when at least MIN_COMPLETE_COVERAGE of the genome is shown and, for reads,
        the mean depth is at least MIN_COMPLETE_READ_DEPTH
    """
    if coverage < MIN_COMPLETE_COVERAGE:
        return False
    return not reads or (depth is not None and depth >= MIN_COMPLETE_READ_DEPTH)


def profile_is_complete(profile: AlleleProfile) -> bool:
    """``is_complete`` of a profile as the classifier scores it."""
    return is_complete(
        profile.source_format == READS_FORMAT, profile.coverage_fraction(), profile.mean_depth()
    )


@dataclass(frozen=True)
class Rule:
    """A candidate: ``branch`` is ``any`` (no test), ``current``, ``weight`` or ``count``;
    ``a30`` is ``now``, ``off``, ``waived`` or ``beside_reference``."""

    name: str
    branch: str
    a30: str
    summary: str


RULES: Mapping[str, Rule] = MappingProxyType(
    {
        rule.name: rule
        for rule in (
            Rule("current", "current", "now", "eveHap's rule (the control)"),
            Rule("A", "any", "off", "no back-off: the best-scoring node"),
            Rule("B", "weight", "off", "support outweighs conflict; A30 not applied"),
            Rule("C", "weight", "waived", "support outweighs conflict; A30 waived by 2 sites"),
            Rule("D", "weight", "now", "support outweighs conflict; A30 as now"),
            Rule("E", "count", "now", "more sites for than against; A30 as now"),
            Rule("H", "current", "off", "the current branch test; A30 not applied"),
            Rule("EH", "count", "off", "more sites for than against; A30 not applied"),
            Rule(
                "EHN",
                "count",
                "beside_reference",
                "more sites for than against; A30 only beside the reference",
            ),
        )
    }
)


def strong_support(outcomes: Sequence[Outcome]) -> list[StateKey]:
    """The changes observed as the branch has them, not weakly."""
    return [change for outcome, weak, change in outcomes if outcome is True and not weak]


def conflicts(outcomes: Sequence[Outcome]) -> list[StateKey]:
    """The changes observed against the branch, not weakly."""
    return [change for outcome, weak, change in outcomes if outcome is False and not weak]


def evidence_of(outcomes: Sequence[Outcome]) -> BranchEvidence:
    """The outcomes summed as ``evehap.core.branch_evidence.branch_evidence`` sums them."""
    return BranchEvidence(
        support=sum(1 for o, _, _ in outcomes if o is True),
        conflict=sum(1 for o, w, _ in outcomes if o is False and not w),
        unobserved=sum(1 for o, w, _ in outcomes if o is None or (o is False and w)),
        weak_support=sum(1 for o, w, _ in outcomes if o is True and w),
    )


def current_supported(outcomes: Sequence[Outcome]) -> bool:
    """eveHap's branch test: ``BranchEvidence.is_supported``."""
    return evidence_of(outcomes).is_supported


def weight_supported(outcomes: Sequence[Outcome], weight: Weight) -> bool:
    """At least one strong site for the branch, and none against or the strong sites for
    weighing more than the sites against."""
    held, against = strong_support(outcomes), conflicts(outcomes)
    if not held:
        return False
    return not against or sum(map(weight, held)) > sum(map(weight, against))


def count_supported(outcomes: Sequence[Outcome]) -> bool:
    """More strong sites for the branch than sites against, and at least one."""
    held = strong_support(outcomes)
    return bool(held) and len(held) > len(conflicts(outcomes))


def branch_supported(branch: str, outcomes: Sequence[Outcome], weight: Weight) -> bool:
    """The branch test named ``branch`` (``Rule.branch``).

    Raises:
        ValueError: For a name that is none of the four
    """
    if branch == "any":
        return True
    if branch == "current":
        return current_supported(outcomes)
    if branch == "weight":
        return weight_supported(outcomes, weight)
    if branch == "count":
        return count_supported(outcomes)
    raise ValueError(f"unknown branch test {branch!r}")


def change_weight(scorer: Any, change: StateKey) -> float:
    """The scorer's weight of a branch's change: of the state the node has there (a back
    mutation is looked up as the base it returns to, a lost insertion as the insertion),
    the scorer's default for a state the weights file does not list."""
    pos, key = change
    return float(scorer._get_mutation_weight(pos, key.removeprefix(LOST_INSERTION)))


@dataclass
class Shown:
    """What one sample shows of the tree's branches, read once and shared by every rule's
    walk: the arguments of ``evehap.core.backoff.place`` and each branch's outcomes."""

    tree: Any
    rooting: Rooting
    expected: Any
    observed: tuple[Carries, Weak | None]
    reads: bool
    weight: Weight
    #: Whether the sample's row at the reference's own haplogroup would list at most
    #: REFERENCE_FALLBACK_MAX_PRIVATE private variants (``beside_reference``)
    beside_reference: bool = False
    _outcomes: dict[str, list[Outcome]] = field(default_factory=dict)
    _conflicts: dict[str, frozenset[StateKey]] = field(default_factory=dict)

    @classmethod
    def of(cls, classifier: Any, profile: AlleleProfile, rooting: Rooting, scorer: Any) -> Shown:
        """What ``profile`` shows, as ``Classifier._place`` reads it; ``scorer`` is the one
        that scored it, whose weights the weight test uses."""
        carries = partial(classifier._scorer.carries, profile)
        return cls(
            tree=classifier.phylotree,
            rooting=rooting,
            expected=classifier._scorer.expected_states,
            observed=(carries, damage_like_on_few_reads(profile)),
            reads=profile.source_format == READS_FORMAT,
            weight=partial(change_weight, scorer),
            beside_reference=_beside_reference(classifier.phylotree, rooting, profile, carries),
        )

    @property
    def parents(self) -> Mapping[str, str | None]:
        return self.rooting.parents

    def outcomes(self, name: str) -> list[Outcome]:
        """The sites of ``name``'s own branch."""
        if name not in self._outcomes:
            own, before = branch_of(self.tree, self.parents, self.expected, name)
            self._outcomes[name] = event_outcomes(own, before, *self.observed)
        return self._outcomes[name]

    def stable_conflicts(self, name: str) -> frozenset[StateKey]:
        """``evehap.core.branch_evidence.stable_conflicts`` of ``name``'s branch."""
        if name not in self._conflicts:
            own, before = branch_of(self.tree, self.parents, self.expected, name)
            self._conflicts[name] = stable_conflicts(
                own, before, self.observed, self.rooting.recurrence
            )
        return self._conflicts[name]

    def stable_support(self, name: str) -> int:
        """Strong sites for ``name``'s branch at states the tree changes on fewer than
        STABLE_CONFLICT_BRANCHES branches."""
        recurrence = self.rooting.recurrence
        return sum(
            1
            for change in strong_support(self.outcomes(name))
            if recurrence.get(change, 0) < STABLE_CONFLICT_BRANCHES
        )

    def refused_by_a30(self, name: str, a30: str) -> bool:
        """Whether ``name`` is refused as below an ancestor whose branch the sample is off:
        never (``off``); as eveHap refuses it (``now``); as eveHap refuses it if the
        sample is beside the reference, else never (``beside_reference``); or only when
        fewer than WAIVER_SUPPORT stable supporting sites lie below that ancestor, on
        ``name``'s branch or between the two (``waived``).

        Raises:
            ValueError: For a reading that is none of the four
        """
        if a30 == "beside_reference":
            a30 = "now" if self.beside_reference else "off"
        if a30 == "off":
            return False
        states = self.expected(self.tree.nodes[name])
        if a30 == "now":
            return backoff._below_contradicted_branch(
                self.parents, name, states, self.stable_conflicts
            )
        if a30 != "waived":
            raise ValueError(f"unknown reading of A30 {a30!r}")
        below = self.stable_support(name)
        ancestor = self.parents[name]
        # As _below_contradicted_branch: the root's own branch is not asked
        while ancestor is not None and self.parents[ancestor] is not None:
            off = any(keeps_change(states, change) for change in self.stable_conflicts(ancestor))
            if off and below < WAIVER_SUPPORT:
                return True
            below += self.stable_support(ancestor)
            ancestor = self.parents[ancestor]
        return False

    def walk(self, start: str, rule: Rule) -> str | None:
        """The first node from ``start`` towards the root that ``rule`` reports; None if
        none: ``evehap.core.backoff._backed_off`` with the rule's two tests."""
        if rule.branch == "any":
            return start
        current: str | None = start
        while current is not None:
            outcomes = self.outcomes(current)
            if (
                branch_supported(rule.branch, outcomes, self.weight)
                and not (self.reads and self._below_unobserved(current, outcomes))
                and not self.refused_by_a30(current, rule.a30)
            ):
                return current
            current = self.parents[current]
        return None

    def _below_unobserved(self, name: str, outcomes: Sequence[Outcome]) -> bool:
        """The read rule of TASKS.md A25, as eveHap applies it."""
        return backoff._below_unobserved_branch(
            self.tree, self.parents, self.expected, name, evidence_of(outcomes), self.observed
        )


def _beside_reference(tree: Any, rooting: Rooting, profile: AlleleProfile, carries: Any) -> bool:
    """Whether the sample is within REFERENCE_FALLBACK_MAX_PRIVATE private variants of the
    reference's own haplogroup: the count ``evehap.core.backoff._as_reference`` limits,
    at the nodes it would test (but that here they need not have been scored)."""
    return any(
        private_count(tree, tree.nodes[name], profile, carries) <= REFERENCE_FALLBACK_MAX_PRIVATE
        for name in rooting.reference
        if rooting.parents.get(name) is not None
    )


def place_with(
    rule: Rule, shown: Shown, scores: Sequence[tuple[str, float]], profile: AlleleProfile
) -> Placement:
    """``evehap.core.backoff.place`` with ``rule``'s walk: the same start (the best node,
    or the common ancestor of those tied with it), the same root rule, and the same test
    of the reference's own haplogroup when the walk places nothing."""
    tree, rooting = shown.tree, shown.rooting
    carries, weak = shown.observed
    tied = backoff._tied_names(scores)
    start = backoff.common_ancestor(tied, rooting.parents)
    reached = shown.walk(start, rule)
    node = tree.nodes[reached] if reached is not None else None
    placement = Placement(node=node, start=start, best=scores[0][0], tied=tied)
    if reached is not None and rooting.parents[reached] is None:
        checks = (shown.expected, carries, weak, backoff.too_distant_from(profile, carries))
        placement = backoff._at_root(tree, rooting.parents, placement, checks, rooting.kept)
    walk = (tree, rooting.parents, shown.expected, shown.observed, shown.reads, rooting.recurrence)
    private = partial(private_count, tree, profile=profile, carries=carries)
    return backoff._as_reference(placement, scores, rooting.reference, walk, private)
