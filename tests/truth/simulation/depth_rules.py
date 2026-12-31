"""Candidate back-off rules for call depth, for measurement only: ``current`` is eveHap's
rule and the others are not.

The owner's goal for 2.0 (2026-12-30) is a call at least as deep as Haplogrep 3's on the
same tree, unless Haplogrep 3's deeper call is plainly wrong. On complete sequences eveHap
is less specific only where the back-off (``evehap.core.backoff``) steps up from the
best-scoring node, for one of two recorded reasons:

- the node's own branch has a site against it. ``BranchEvidence.is_supported`` tolerates
  one (TOLERATED_CONFLICTS) beside three for (MIN_SUPPORT_WITH_CONFLICT). The values were
  chosen on simulated input, perturbed complete VCF and 10x BAM, against the strict rule
  (no site against): TASKS.md A1, ``docs/thresholds.md``. Since TASKS.md A42 complete
  input is tested by count instead (``E`` below, measured here first);
- the node lies below an ancestor whose branch the sample is off (TASKS.md A30,
  STABLE_CONFLICT_BRANCHES): no strong support and a site against at a state the tree
  changes on fewer than 10 branches. Measured to take wrong calls from 201 to 156, 34 of
  the 45 in BAM at 0.1x, "none on complete data". Since TASKS.md A42 it is applied to
  complete input only where the sample is no nearer the node than the reference (``EHC``
  below).

Both were measured mostly where input is sparse, shallow or damaged. The candidates here
relax them, each a pair of a branch test and a reading of A30 (``RULES``):

- ``current``: eveHap's rule, walked by this module: on complete input the count test,
  and A30 only for a sample no nearer the start node than the reference (TASKS.md A42);
  on any other the standing test (``BranchEvidence.is_supported``) and A30. The control:
  it must give eveHap's own node for every sample. The classifier is built with
  ``EHCAW`` below, the candidate the owner chose (TASKS.md A42, coord ruling R-247), so
  ``current`` equals it and not ``EHC`` wherever a candidate is applied. (For the passes
  on the VM it was built with ``EHCA`` at 44df1b6 and ``EHCAR`` at 3023d5a.)
- ``before``: eveHap's rule before TASKS.md A42: the standing test and A30 on every input.
  What ``current`` was when the candidates were first measured (0081f54).
- ``A``: no back-off. The best-scoring node, or the common ancestor of the nodes tied with
  it, is reported.
- ``B``: a branch is supported when its supporting sites weigh more than those against
  (the scorer's mutation weights); A30 not applied.
- ``C``: the weight test; A30 waived when at least WAIVER_SUPPORT supporting sites at
  states the tree changes on fewer than STABLE_CONFLICT_BRANCHES branches lie below the
  contradicted ancestor (on the node's own branch or between the two).
- ``D``: the weight test; A30 on every sample.
- ``E``: more sites for the branch than against; A30 on every sample. The first half of
  TASKS.md A42, eveHap's rule on complete input at 1bb03c2.
- ``H``: the standing branch test; A30 not applied.
- ``EH``: the count test; A30 not applied. ``E`` and ``H`` together, the rule the owner
  chose on 2026-12-30 (TASKS.md A42).
- ``EHN``: the count test; A30 applied only to a sample beside the reference: one whose row
  at the reference's own haplogroup would list at most REFERENCE_FALLBACK_MAX_PRIVATE
  private variants (``evehap.core.backoff``, TASKS.md A36). The reference's haplogroup
  expects nothing, so it scores at most a half beside a node that carries one of the
  sample's variants (TASKS.md A40), and without A30 the rCRS with 5459T is D4a1g. The
  guard the owner approved for ``EH`` (2026-12-30), kept for the record: not eveHap's
  rule, because the rCRS with four private variants passes it (with 5563A, 14106C and two
  variants no node has it is L0a1b2, which ``tests/test_core/test_backoff_reference_cap``
  pins as no call).
- ``EHC``: the count test; A30 applied only to a sample no nearer the node its walk starts
  from than the reference: it has no more variants than differences from that node's
  expected states (``evehap.core.backoff.nearer_reference``). No number of its own.
  eveHap's rule on complete input since TASKS.md A42 (the owner accepted the comparison
  in place of the count, coord ruling R-148). It equalled ``current`` wherever it was
  applied until the candidates below.

Three more, each ``EHC`` with something added, measured for HGDP01386 (TASKS.md A42): on
the RSRS tree it shows every site of H, lacks 6776C (H3's one site) and has 182T (H3am's
one site), and ``EHC`` calls it H3am: one site for and one against below H.

- ``EHCS``: also, over the whole stretch below the last ancestor whose own branch is
  supported (by the count test) down to the node, more strong sites for than sites
  against. The branches summed are the node's own and those of the ancestors between,
  none of which is supported; the root's branch is never one of them.
- ``EHCA``: the same sum, asked only of a node A30 would refuse, over the stretch below
  the node at which the walk would stop were A30 applied (the call of ``E`` from the
  node's parent) down to the node, supported branches included. Built in the classifier
  at 44df1b6 (``evehap.core.backoff._outnumbered_below``).
- ``EHCW``: no sum. A30 is applied also where no strong site for, at a state the tree
  changes on fewer than STABLE_CONFLICT_BRANCHES branches, lies below the contradicted
  ancestor (on the node's own branch or between the two): A30 asks that of the site
  against, this asks it of one site for.
- ``EHCAW``: a node is refused only where both ``EHCA`` and ``EHCW`` refuse it: it is
  outnumbered below where A30 would have stopped and no stable site for lies below the
  contradicted ancestor. Its call is the deeper of theirs. eveHap's rule
  (``evehap.core.backoff._refusal``).

Three variants of ``EHCW``, to show what its number does (the lead's question, 2026-12-31):

- ``EHCW5`` and ``EHCW20``: the site for must be at a state the tree changes on fewer than
  5, or fewer than 20, branches. The site against is asked what A30 asks, as in ``EHCW``.
  With no number at all (any strong site for below the contradicted ancestor waives A30)
  the rule is ``EHC``: a node the walk tests has a strong site for on its own branch.
- ``EHCWw``: the site for must weigh more than STABLE_WEIGHT in the scorer's weights file,
  in place of the count. In ``weights.txt`` and ``weights-rcrs-17.txt`` the weight is a
  falling function of the same count (10 for a state on 1 branch, 6.3 or 6.1 on 10), so
  there it is ``EHCW`` but for the states the file does not list (weight 5). In
  ``weights-rsrs.txt`` a state the RSRS tree returns to (``182T!!``, ``16311T!``) has the
  weight of the rare change, not of the recurrent one: 182T weighs 10 there.

Two with no number of their own, for the same question:

- ``EHCWR``: A30 is applied also where every strong site for below the contradicted
  ancestor is at a state the tree changes on more branches than the least recurrent of
  that ancestor's stable sites against: the site for is the commoner change. 182T (10
  branches) against 6776C (3) is refused; 16160G (1) against 14944T (3) is not.
- ``EHCAR``: a node is refused only where both ``EHCA`` and ``EHCWR`` refuse it. Built
  in the classifier at 3023d5a, measured fully and not taken
  (``validation/results/a42/cumulative/README.md``).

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
from evehap.core.complete_input import (  # noqa: F401  (the floors are eveHap's now)
    MIN_COMPLETE_COVERAGE,
    MIN_COMPLETE_READ_DEPTH,
    is_complete,
    profile_is_complete,
)
from evehap.core.profile import READS_FORMAT, AlleleProfile
from evehap.core.reported import private_count

#: One site of a branch: (whether the sample is on the branch there, None if unobserved;
#: whether that observation is weak; the change), as ``event_outcomes`` gives it
Outcome = tuple[bool | None, bool, StateKey]
Weight = Callable[[StateKey], float]

#: Supporting sites at stable states below a contradicted ancestor that waive A30 (``C``)
WAIVER_SUPPORT = 2
#: The same for ``EHCW``
STABLE_SITES_FOR = 1
#: The weight a site for must exceed under ``EHCWw``: that of a state on
#: STABLE_CONFLICT_BRANCHES branches in ``weights.txt`` (6.5 is a state on 9)
STABLE_WEIGHT = 6.3
#: Readings of A30 that waive it: (the stable supporting sites each asks for, the number
#: of branches a stable state is on fewer than; None where the weight decides)
WAIVERS: Mapping[str, tuple[int, int | None]] = MappingProxyType(
    {
        "waived": (WAIVER_SUPPORT, STABLE_CONFLICT_BRANCHES),
        "waived_by_one": (STABLE_SITES_FOR, STABLE_CONFLICT_BRANCHES),
        "waived_by_one_at_5": (STABLE_SITES_FOR, 5),
        "waived_by_one_at_20": (STABLE_SITES_FOR, 20),
        "waived_by_one_heavy": (STABLE_SITES_FOR, None),
    }
)
#: The reading that refuses a node only if ``waived_by_one`` does and it is outnumbered
#: over the stretch ``a30`` (``EHCAW``)
BOTH = "waived_by_one_or_not_outnumbered"
#: The reading that waives A30 for a site for no commoner than the site against (``EHCWR``)
RARER = "waived_by_rarer"
#: The same as BOTH with RARER in place of ``waived_by_one`` (``EHCAR``)
BOTH_RARER = "waived_by_rarer_or_not_outnumbered"
#: The readings that also ask the node to be outnumbered, and the waiver each asks first
OUTNUMBERED_TOO: Mapping[str, str] = MappingProxyType({BOTH: "waived_by_one", BOTH_RARER: RARER})
#: eveHap's own reading of A30 on complete input: ``EHCAW``'s (TASKS.md A42, coord ruling
#: R-247). On branch depth-cumulative the classifier was built with ``EHCA``'s at 44df1b6
#: and ``EHCAR``'s at 3023d5a and 4d7352e, for the passes on the VM
CURRENT_A30 = "nearer_reference_or_unstable_and_outnumbered"
#: What a guarded reading of A30 comes to for a sample that is not nearer the reference
UNGUARDED: Mapping[str, str] = MappingProxyType(
    {
        "nearer_reference": "off",
        "nearer_reference_or_unstable": "waived_by_one",
        "nearer_reference_or_unstable_at_5": "waived_by_one_at_5",
        "nearer_reference_or_unstable_at_20": "waived_by_one_at_20",
        "nearer_reference_or_light": "waived_by_one_heavy",
        "nearer_reference_or_commoner": RARER,
        "nearer_reference_or_commoner_and_outnumbered": BOTH_RARER,
        "nearer_reference_or_unstable_and_outnumbered": BOTH,
    }
)
#: The stretch eveHap's own rule sums on complete input (``Rule.stretch`` of ``current``)
CURRENT_STRETCH = "none"


@dataclass(frozen=True)
class Rule:
    """A candidate: ``branch`` is ``any`` (no test), ``current`` (eveHap's: by count on
    complete input, else the standing test), ``standing``, ``weight`` or ``count``;
    ``a30`` is ``current`` (eveHap's: CURRENT_A30 on complete input, else on every
    sample), ``now`` (every sample), ``off``, ``waived``, ``beside_reference``,
    ``nearer_reference`` or another key of UNGUARDED; ``stretch`` is the stretch
    over which sites for must outnumber sites against: ``none``, ``supported`` (below the
    last ancestor whose own branch is supported), ``a30`` (below where A30 would have
    stopped) or ``current`` (eveHap's: CURRENT_STRETCH on complete input, else none)."""

    name: str
    branch: str
    a30: str
    summary: str
    stretch: str = "none"


RULES: Mapping[str, Rule] = MappingProxyType(
    {
        rule.name: rule
        for rule in (
            Rule("current", "current", "current", "eveHap's rule (the control)", "current"),
            Rule("before", "standing", "now", "eveHap's rule before A42"),
            Rule("A", "any", "off", "no back-off: the best-scoring node"),
            Rule("B", "weight", "off", "support outweighs conflict; A30 not applied"),
            Rule("C", "weight", "waived", "support outweighs conflict; A30 waived by 2 sites"),
            Rule("D", "weight", "now", "support outweighs conflict; A30 on every sample"),
            Rule("E", "count", "now", "more sites for than against; A30 on every sample"),
            Rule("H", "standing", "off", "the standing branch test; A30 not applied"),
            Rule("EH", "count", "off", "more sites for than against; A30 not applied"),
            Rule(
                "EHN",
                "count",
                "beside_reference",
                "more sites for than against; A30 only beside the reference",
            ),
            Rule(
                "EHC",
                "count",
                "nearer_reference",
                "more sites for than against; A30 only nearer the reference than the node",
            ),
            Rule(
                "EHCS",
                "count",
                "nearer_reference",
                "EHC, and more for than against below the last supported ancestor",
                "supported",
            ),
            Rule(
                "EHCA",
                "count",
                "nearer_reference",
                "EHC, and more for than against below where A30 would have stopped",
                "a30",
            ),
            Rule(
                "EHCW",
                "count",
                "nearer_reference_or_unstable",
                "EHC, and A30 where no stable site for lies below the contradicted ancestor",
            ),
            Rule(
                "EHCAW",
                "count",
                "nearer_reference_or_unstable_and_outnumbered",
                "EHC, and A30 where EHCA and EHCW would both refuse the node",
            ),
            Rule(
                "EHCW5",
                "count",
                "nearer_reference_or_unstable_at_5",
                "EHCW with the site for on fewer than 5 branches",
            ),
            Rule(
                "EHCW20",
                "count",
                "nearer_reference_or_unstable_at_20",
                "EHCW with the site for on fewer than 20 branches",
            ),
            Rule(
                "EHCWw",
                "count",
                "nearer_reference_or_light",
                "EHCW with the site for weighing more than 6.3, in place of the count",
            ),
            Rule(
                "EHCWR",
                "count",
                "nearer_reference_or_commoner",
                "EHC, and A30 where every site for is commoner in the tree than the site against",
            ),
            Rule(
                "EHCAR",
                "count",
                "nearer_reference_or_commoner_and_outnumbered",
                "EHC, and A30 where EHCA and EHCWR would both refuse the node",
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


def standing_supported(outcomes: Sequence[Outcome]) -> bool:
    """eveHap's branch test for input that is not complete, and for every input before
    TASKS.md A42: ``BranchEvidence.is_supported``."""
    return evidence_of(outcomes).is_supported


def current_supported(outcomes: Sequence[Outcome], complete: bool) -> bool:
    """eveHap's branch test: ``BranchEvidence.supported``."""
    return evidence_of(outcomes).supported(complete)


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


def branch_supported(
    branch: str, outcomes: Sequence[Outcome], weight: Weight, complete: bool = False
) -> bool:
    """The branch test named ``branch`` (``Rule.branch``); ``complete`` is whether the
    sample is complete input, which only ``current`` asks.

    Raises:
        ValueError: For a name that is none of the five
    """
    if branch == "any":
        return True
    if branch == "current":
        return current_supported(outcomes, complete)
    if branch == "standing":
        return standing_supported(outcomes)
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
    #: ``evehap.core.backoff.differences_from`` of the profile (``nearer_reference``)
    differences: Any = None
    #: ``profile_is_complete`` of the profile: which test ``current`` applies
    complete: bool = False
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
            differences=backoff.differences_from(profile, carries),
            complete=profile_is_complete(profile),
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

    def stable_support(self, name: str, branches: int | None = STABLE_CONFLICT_BRANCHES) -> int:
        """Strong sites for ``name``'s branch at states the tree changes on fewer than
        ``branches`` branches; with None, at states weighing more than STABLE_WEIGHT."""
        recurrence = self.rooting.recurrence
        return sum(
            1
            for change in strong_support(self.outcomes(name))
            if (
                self.weight(change) > STABLE_WEIGHT
                if branches is None
                else recurrence.get(change, 0) < branches
            )
        )

    def reading_of_a30(self, a30: str, start: str) -> str:
        """The reading ``now``, ``off``, ``waived``, ``waived_by_one`` or BOTH that ``a30``
        comes to for this sample on a walk from ``start``: ``current`` is
        ``nearer_reference`` on complete input and ``now`` on any other;
        ``beside_reference`` is ``now`` for a sample beside the reference, else ``off``;
        ``nearer_reference`` is ``now`` for a sample with no more variants (its
        differences from the states that expect nothing) than differences from
        ``start``'s expected states, else ``off``; the other guarded readings
        (``UNGUARDED``) are ``now`` for such a sample, else what that mapping gives."""
        if a30 == "current":
            a30 = CURRENT_A30 if self.complete else "now"
        if a30 == "beside_reference":
            return "now" if self.beside_reference else "off"
        if a30 in UNGUARDED:
            from_start = self.differences(set(self.expected(self.tree.nodes[start])))
            return "now" if self.differences(set()) <= from_start else UNGUARDED[a30]
        return a30

    def refused_by_a30(self, name: str, a30: str) -> bool:
        """Whether ``name`` is refused as below an ancestor whose branch the sample is off:
        never (``off``); by the rule of TASKS.md A30 (``now``); or only when fewer stable
        supporting sites than the reading asks (a key of ``WAIVERS``) lie below that ancestor, on ``name``'s branch or between the
        two; or (RARER) only when every site for below it is commoner than its site
        against; or (a key of OUTNUMBERED_TOO) only when the waiver it names refuses the
        node and it is ``outnumbered`` over the stretch ``a30``. ``a30`` is as
        ``reading_of_a30`` gives it.

        Raises:
            ValueError: For a reading that is none of the five
        """
        if a30 == "off":
            return False
        if a30 in OUTNUMBERED_TOO:
            return self.refused_by_a30(name, OUTNUMBERED_TOO[a30]) and self.outnumbered(name, "a30")
        if a30 == RARER:
            return self._refused_as_commoner(name)
        states = self.expected(self.tree.nodes[name])
        if a30 == "now":
            return backoff._below_contradicted_branch(
                self.parents, name, states, self.stable_conflicts
            )
        if a30 not in WAIVERS:
            raise ValueError(f"unknown reading of A30 {a30!r}")
        needed, branches = WAIVERS[a30]
        below = self.stable_support(name, branches)
        ancestor = self.parents[name]
        # As _below_contradicted_branch: the root's own branch is not asked
        while ancestor is not None and self.parents[ancestor] is not None:
            off = any(keeps_change(states, change) for change in self.stable_conflicts(ancestor))
            if off and below < needed:
                return True
            below += self.stable_support(ancestor, branches)
            ancestor = self.parents[ancestor]
        return False

    def _refused_as_commoner(self, name: str) -> bool:
        """Whether ``name`` lies below an ancestor A30 holds the sample off, with every
        strong site for on ``name``'s branch and those between at a state the tree changes
        on more branches than the least recurrent stable site against that ancestor."""
        recurrence, states = self.rooting.recurrence, self.expected(self.tree.nodes[name])
        held = [recurrence.get(c, 0) for c in strong_support(self.outcomes(name))]
        ancestor = self.parents[name]
        # As _below_contradicted_branch: the root's own branch is not asked
        while ancestor is not None and self.parents[ancestor] is not None:
            against = [
                recurrence.get(change, 0)
                for change in self.stable_conflicts(ancestor)
                if keeps_change(states, change)
            ]
            if against and (not held or min(held) > min(against)):
                return True
            held += [recurrence.get(c, 0) for c in strong_support(self.outcomes(ancestor))]
            ancestor = self.parents[ancestor]
        return False

    def walk(self, start: str, rule: Rule) -> str | None:
        """The first node from ``start`` towards the root that ``rule`` reports; None if
        none: ``evehap.core.backoff._backed_off`` with the rule's two tests."""
        if rule.branch == "any":
            return start
        a30 = self.reading_of_a30(rule.a30, start)
        stretch = rule.stretch
        if stretch == "current":
            stretch = CURRENT_STRETCH if self.complete else "none"
        current: str | None = start
        while current is not None:
            outcomes = self.outcomes(current)
            if (
                branch_supported(rule.branch, outcomes, self.weight, self.complete)
                and not (self.reads and self._below_unobserved(current, outcomes))
                and not self.refused_by_a30(current, a30)
                and not self.outnumbered(current, stretch)
            ):
                return current
            current = self.parents[current]
        return None

    def stretch_top(self, name: str, stretch: str) -> tuple[bool, str | None]:
        """(Whether ``stretch`` is summed for ``name``, the node the stretch lies below).
        ``supported``: always; the nearest ancestor whose own branch passes the count
        test, or the root. ``a30``: only for a node A30 would refuse; the node the walk
        from its parent reaches with the count test and A30 applied (``E``), None if none.

        Raises:
            ValueError: For a stretch that is neither
        """
        parent = self.parents[name]
        if stretch == "supported":
            top = parent
            while (
                top is not None
                and self.parents[top] is not None
                and not count_supported(self.outcomes(top))
            ):
                top = self.parents[top]
            return True, top
        if stretch != "a30":
            raise ValueError(f"unknown stretch {stretch!r}")
        if parent is None or not self.refused_by_a30(name, "now"):
            return False, None
        return True, self.walk(parent, RULES["E"])

    def outnumbered(self, name: str, stretch: str) -> bool:
        """Whether, over the branches from ``name``'s own up to but not including that of
        the node the ``stretch`` lies below (``stretch_top``), the strong sites for are
        no more than the sites against. The root's branch is its difference from rCRS and
        is never summed. Never for the stretch ``none``, nor for the root, above which
        there is no stretch (until fb075d1 ``supported`` refused the root: 29 of the 36
        calls ``EHCS`` moved in the simulation run at 44df1b6)."""
        if stretch == "none" or self.parents[name] is None:
            return False
        summed, top = self.stretch_top(name, stretch)
        if not summed:
            return False
        held = against = 0
        current: str | None = name
        while current is not None and current != top and self.parents[current] is not None:
            outcomes = self.outcomes(current)
            held += len(strong_support(outcomes))
            against += len(conflicts(outcomes))
            current = self.parents[current]
        return held <= against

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
    of the reference's own haplogroup when the walk places nothing (the standing test,
    whatever the input, as eveHap's)."""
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
