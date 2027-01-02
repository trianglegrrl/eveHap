"""The result for a placed sample, with numbers that describe the reported node (TASKS.md
A1, G9).

A call at one of the best-scoring nodes reports that node's Kulczynski score. A call that
backed off reports an ancestor, whose Kulczynski score can be 0 although its own branch is
supported: the score ignores states a branch drops (back mutations), and its sample term
counts every variant the descendants explain as unexplained. A backed-off call reports
instead the evidence that sets it apart, its own branch: of the branch states observed,
the fraction observed as expected. The branches above it are left out: nearly every sample
on the lineage shares them, and they made a vague call look more certain than a precise one
(the lineage's fraction printed 71 "high" ancestor calls against 34 exact ones on the
simulated damaged ~1x BAMs). Two caps keep the call from looking more certain than the
evidence that ranked the candidates: the score is at most the best-scoring node's own
score, and the quality is at most "medium", since the best-scoring node was not supported;
the number is kept below the "high" threshold too, so a filter on it agrees with the label.
A call whose own branch is supported only at hotspot states (``HOTSPOT_BRANCHES``) is
capped the same way.
The formula is A17's to change. The label is read from the score (``quality``, G1).
"""

from collections.abc import Mapping, Sequence
from dataclasses import replace
from itertools import islice
from typing import NamedTuple

from evehap.core import either
from evehap.core.backoff import (
    BranchEvidence,
    Carries,
    ExpectedStates,
    Placement,
    StateKey,
    Weak,
    best_score,
    branch_evidence,
    branch_of,
    branch_outcomes,
)
from evehap.core.mixed_sites import LOW_DEPTH, mixed_site_counts
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.polys import DELETED, DELETION, Deletion, Insertion, Mutation
from evehap.core.private_insertions import private_insertions, with_insertions
from evehap.core.profile import AlleleProfile
from evehap.core.profile_facts import ProfileFacts, mean_depth_of, variants_of
from evehap.output.result import (
    CALL_ANCESTOR,
    CALL_CALLED,
    CONFIDENCE_DECIMALS,
    CallEvidence,
    HaplogroupResult,
)

#: Score thresholds of the quality label. The score is not a probability and these are not
#: calibrated (a calibrated posterior is TASKS.md H2): they are fixed, documented cut-offs
#: on the printed score, so that quality never says more or less than the score (G1).
#: Chosen with the first classifier (9eb8e99), not tuned
HIGH_QUALITY_SCORE = 0.9
MEDIUM_QUALITY_SCORE = 0.7
QUALITY_ORDER = ("low", "medium", "high")

#: (lowest coverage fraction, confidence factor), highest first. Chosen with the BAM
#: filters (795a6b0), not tuned; kept as they were by G1. See TASKS.md G1, I5
COVERAGE_FACTORS = ((0.50, 1.0), (0.25, 0.7), (0.10, 0.5), (0.0, 0.3))

#: Highest quality of a backed-off call. Chosen on simulated sets (25 sets x 400
#: nodes and 7 sets x 300, both trees, the --damage-filter sets read with
#: the matching --library-type): with the score capped at the best node's score alone,
#: ancestor calls were "high" more often than exact calls on 5 sets; capping as well only a
#: branch resting on one state left 1 (RSRS tree, single-stranded ~1x, filtered: 9 of 82
#: against 17 of 218); with this cap, none where the back-off decides. Not derived from
#: real data.
BACKED_OFF_MAX_QUALITY = "medium"

#: Alternatives a result lists (``alternative_haplogroups``): the best-scoring nodes other
#: than the call; ``classify --top-n`` changes it
DEFAULT_TOP_N = 4

#: The step a confidence is reported in: every format prints it to CONFIDENCE_DECIMALS
#: (three) through ``format_confidence``, and the quality label is read from that rounded
#: value, so a confidence printed 0.700 is never labelled below 0.7 (TASKS.md G13)
CONFIDENCE_PRINT_STEP = 10**-CONFIDENCE_DECIMALS
#: Highest confidence of a backed-off call: one printed step below HIGH_QUALITY_SCORE, so
#: the number, like its label, never reads as "high" in any output format (TASKS.md G9)
BACKED_OFF_MAX_CONFIDENCE = round(HIGH_QUALITY_SCORE - CONFIDENCE_PRINT_STEP, CONFIDENCE_DECIMALS)

#: Branches of the tree on which a state must change at least this many times to be a
#: hotspot: a call whose own branch is supported only at hotspot states is capped as a
#: backed-off call is, at most BACKED_OFF_MAX_QUALITY (TASKS.md A17, owner decision). Such
#: twigs (16311C on 182 branches of the rCRS tree, 16189C, 152C, 195C) score within a few
#: hundredths of their parent, so one wrong base at the site is a confident wrong call: on
#: the simulated sets (400 nodes per tree, both trees; complete, perturbed, sparse and read
#: input) this cap took wrong calls labelled "high" from 20 to 10 and changed no call; about
#: 2,300 exact calls (54-55 of 800 on complete data) are "medium" instead. Counting such support
#: as weak in the back-off instead made 54 of 800 exact calls on complete data ancestors.
#: Not derived from real data.
HOTSPOT_BRANCHES = 20

#: Warning of an NA from the back-off: no supported node, or a root not confirmed
NO_SUPPORTED_NODE = "NO_SUPPORTED_NODE"
#: Warning of a call at the reference's own haplogroup made after the back-off from the
#: best-scoring node placed nothing (TASKS.md A36, ``Placement.reference_fallback``). The
#: score did not rank the node first, so the row says so, and it is capped as a backed-off
#: call is: never "high"
REFERENCE_HAPLOGROUP_FALLBACK = "REFERENCE_HAPLOGROUP_FALLBACK"
#: Warning of a root call confirmed at only some of the kept sites of the branches just
#: below it, and so capped as a backed-off call is (TASKS.md A26, ``_partly_shown_root``)
ROOT_PARTLY_SHOWN = "ROOT_PARTLY_SHOWN"

#: Coverage below which LOW_COVERAGE is raised (LOW_DEPTH's threshold is
#: ``evehap.core.mixed_sites.LOW_DEPTH``)
LOW_COVERAGE = 0.5


def own_branch_evidence(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    name: str,
    expected: ExpectedStates,
    carries: Carries,
    weak: Weak | None = None,
) -> BranchEvidence:
    """Evidence on the branch from ``name``'s parent to ``name`` (the root's branch is its
    difference from rCRS), as the back-off judged it."""
    return branch_evidence(*branch_of(tree, parents, expected, name), carries, weak)


def path_evidence(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    name: str,
    expected: ExpectedStates,
    carries: Carries,
    weak: Weak | None = None,
) -> BranchEvidence:
    """Evidence on the path from the root down to ``name``: the states ``name`` differs
    from the root at, net of changes reverted on the way (a back mutation), judged as a
    branch from the root to ``name`` is. For the root itself, its own branch."""
    root, parent = name, parents[name]
    while parent is not None:
        root, parent = parent, parents[parent]
    if root == name:
        return own_branch_evidence(tree, parents, name, expected, carries, weak)
    states = expected(tree.nodes[name]), expected(tree.nodes[root])
    return branch_evidence(*states, carries, weak)


def call_evidence(path: BranchEvidence, own: BranchEvidence) -> CallEvidence:
    """The row's CallEvidence from the path's and the own branch's evidence."""

    def counts(evidence: BranchEvidence) -> tuple[int, int, int, int]:
        observed = evidence.support + evidence.conflict
        return observed + evidence.unobserved, observed, evidence.support, evidence.conflict

    return CallEvidence(*counts(path), *counts(own))


def supported_only_at_hotspots(
    tree: Phylotree,
    parents: Mapping[str, str | None],
    name: str,
    expected: ExpectedStates,
    observed: tuple[Carries, Weak | None],
    recurrence: Mapping[StateKey, int],
) -> bool:
    """Whether some state of ``name``'s own branch is observed as expected, and every such
    state is one the tree changes on at least HOTSPOT_BRANCHES branches (``recurrence``,
    ``branch_recurrence``)."""
    own, before = branch_of(tree, parents, expected, name)
    carries, weak = observed
    supporting = [
        change
        for outcome, _, change in branch_outcomes(own, before, carries, weak)
        if outcome is True
    ]
    return bool(supporting) and all(recurrence.get(c, 0) >= HOTSPOT_BRANCHES for c in supporting)


def branch_score(evidence: BranchEvidence) -> float:
    """Fraction of the observed branch states observed as expected; 0 if none observed."""
    observed = evidence.support + evidence.conflict
    return evidence.support / observed if observed else 0.0


def backed_off_score(own: BranchEvidence, best_score: float) -> float:
    """The score of a backed-off call: its own branch's ``branch_score``, at most the
    best-scoring node's score."""
    return min(branch_score(own), best_score)


def backed_off_quality(confidence: float) -> str:
    """The quality label of a backed-off call: ``quality``, at most BACKED_OFF_MAX_QUALITY."""
    return min(quality(confidence), BACKED_OFF_MAX_QUALITY, key=QUALITY_ORDER.index)


def coverage_adjusted(score: float, coverage_fraction: float) -> float:
    """The score scaled down for low coverage (COVERAGE_FACTORS)."""
    for lowest, factor in COVERAGE_FACTORS:
        if coverage_fraction >= lowest:
            return score * factor
    return score * COVERAGE_FACTORS[-1][1]


def quality(confidence: float) -> str:
    """The quality label of a coverage-adjusted score: "high" at HIGH_QUALITY_SCORE or
    more, "medium" at MEDIUM_QUALITY_SCORE or more, else "low". A capped call (backed
    off, a root partly shown, support only at hotspots) has its score capped at
    BACKED_OFF_MAX_CONFIDENCE, below "high", so its label is this function's too."""
    if confidence >= HIGH_QUALITY_SCORE:
        return "high"
    if confidence >= MEDIUM_QUALITY_SCORE:
        return "medium"
    return "low"


def placed_result(
    profile: AlleleProfile,
    tree: Phylotree,
    placement: Placement,
    scores: Sequence[tuple[str, float]],
    node_score: float,
    own: BranchEvidence,
    carries: Carries,
    hotspots_only: bool = False,
    path: BranchEvidence | None = None,
    top_n: int = DEFAULT_TOP_N,
    facts: ProfileFacts | None = None,
) -> HaplogroupResult:
    """The result for a sample placed at ``placement.node`` (which must not be None).

    Args:
        profile: The sample, as classified
        tree: The tree it was placed on
        placement: Where the back-off placed it
        scores: (node name, score), best first
        node_score: The reported node's Kulczynski score
        own: The reported node's ``own_branch_evidence``
        carries: Whether the sample carries a state, as it was scored
        hotspots_only: Whether the node's own branch is supported only at hotspot states
            (``supported_only_at_hotspots``): capped as a backed-off call is
        path: The reported node's ``path_evidence``; None leaves the row without evidence
        top_n: How many alternatives to list: the best-scoring nodes other than the call
        facts: ``profile_facts(profile)`` if the caller has it
    """
    node = placement.node
    if node is None:
        raise ValueError("no node to report")
    called = node.haplogroup
    graded = _graded(placement, called, profile, scores, node_score, own, hotspots_only)
    described = _described_mutations(tree, node, profile, carries, facts)
    evidence = None if path is None else call_evidence(path, own)
    return _placed_row(
        profile, placement, called, scores, graded, described, evidence, top_n, facts
    )


def _graded(
    placement: Placement,
    called: str,
    profile: AlleleProfile,
    scores: Sequence[tuple[str, float]],
    node_score: float,
    own: BranchEvidence,
    hotspots_only: bool,
) -> tuple[float, str, list[str], bool]:
    """A placed call's confidence and quality label, its warnings of a root partly shown,
    a back-off or a call at the reference's haplogroup after one placed nothing, and
    whether it backed off (``placed_result``)."""
    fallback = placement.reference_fallback
    # Above every best-scoring node: backed off, or a tie resolved at its common ancestor.
    # The reference's haplogroup after a failed walk is no ancestor of them: its own score
    backed_off = called not in placement.tied and not fallback
    score = backed_off_score(own, best_score(scores)) if backed_off else node_score
    partly_shown = _partly_shown_root(placement)
    capped = backed_off or partly_shown or hotspots_only or fallback
    confidence, label = _confidence_and_label(score, profile, capped)
    flags = [ROOT_PARTLY_SHOWN] if partly_shown else []
    if backed_off:
        flags.append("BACKED_OFF")
    if fallback:
        flags.append(REFERENCE_HAPLOGROUP_FALLBACK)
    return confidence, label, flags, backed_off


def _placed_row(
    profile: AlleleProfile,
    placement: Placement,
    called: str,
    scores: Sequence[tuple[str, float]],
    graded: tuple[float, str, list[str], bool],
    described: "_Described",
    evidence: CallEvidence | None,
    top_n: int,
    facts: ProfileFacts | None = None,
) -> HaplogroupResult:
    """The row of a placed call (``placed_result``)."""
    confidence, label, flags, backed_off = graded
    return HaplogroupResult(
        sample_id=profile.sample_id,
        haplogroup=called,
        confidence=confidence,
        quality=label,
        method="kulczynski",
        # The first top_n of them: the scores are every node's (TASKS.md R15)
        alternative_haplogroups=list(islice((s for s in scores if s[0] != called), top_n)),
        coverage_fraction=profile.reported_coverage(),
        mean_depth=mean_depth_of(profile, facts),
        warnings=[*_warnings(profile, facts), *flags],
        expected_mutations=described.expected,
        found_mutations=described.found,
        missing_mutations=described.missing,
        extra_mutations=described.extra,
        backed_off_from=_backed_off_from(placement, called) if backed_off else None,
        # A call that is not a best-scoring node names those that are (TASKS.md A36)
        best_haplogroups=(
            list(placement.tied) if backed_off or placement.reference_fallback else []
        ),
        call_status=CALL_ANCESTOR if backed_off else CALL_CALLED,
        evidence=evidence,
        tied_nodes=len(placement.tied),
    )


def _confidence_and_label(score: float, profile: AlleleProfile, capped: bool) -> tuple[float, str]:
    """The reported confidence (``score`` adjusted for coverage, rounded to the printed
    step) and its quality label; a ``capped`` call (backed off, or a root partly shown)
    at most BACKED_OFF_MAX_CONFIDENCE and BACKED_OFF_MAX_QUALITY."""
    confidence = round(coverage_adjusted(score, profile.coverage_fraction()), CONFIDENCE_DECIMALS)
    if capped:
        confidence = min(confidence, BACKED_OFF_MAX_CONFIDENCE)
    # From the coverage-adjusted value, so low coverage is never "high" (TASKS.md G1)
    return confidence, backed_off_quality(confidence) if capped else quality(confidence)


def _backed_off_from(placement: Placement, called: str) -> str:
    """Where a backed-off call's back-off started: the common ancestor of the tied nodes,
    or, for a tie resolved at that ancestor, the best-scoring node (the tied nodes
    themselves are where it started)."""
    return placement.start if placement.start != called else placement.best


def unplaced_result(profile: AlleleProfile, placement: Placement) -> HaplogroupResult:
    """The NA result for a sample the back-off placed nowhere (``placement.node`` None).

    Its warning is the placement's refusal, else NO_SUPPORTED_NODE. When the back-off
    stopped at the root (TASKS.md A26) it also names the root (``backed_off_to``), the
    best-scoring nodes, and where the back-off started: the common ancestor of the tied
    nodes, or, when that is the root itself, the best-scoring node; none when the
    best-scoring node is the root too, since the back-off then started where it stopped.
    """
    warning = placement.refusal or NO_SUPPORTED_NODE
    base = HaplogroupResult.no_call(profile.sample_id, warning, profile.reported_coverage())
    warnings = [*base.warnings, *profile.input_warnings]
    root = placement.stopped_at
    if root is None:
        return replace(base, warnings=warnings, tied_nodes=len(placement.tied))
    started = next((name for name in (placement.start, placement.best) if name != root), None)
    return replace(
        base,
        warnings=warnings,
        backed_off_from=started,
        backed_off_to=root,
        best_haplogroups=list(placement.tied),
        tied_nodes=len(placement.tied),
    )


def _partly_shown_root(placement: Placement) -> bool:
    """A call at the root not shown in the root's state at every kept site of the branches
    just below it (TASKS.md A26). The root's score counts its own states, which say
    nothing about which side of it the sample is on; only those sites do, so a root they
    confirm partly is capped as a backed-off call is."""
    sites = placement.root_sites
    return sites is not None and sites[0] < sites[1]


class _Described(NamedTuple):
    """A placed node's expected mutations, and which the sample shows, lacks or adds."""

    expected: list[Mutation]
    found: list[Mutation]
    missing: list[Mutation]
    extra: list[Mutation]


def _described_mutations(
    tree: Phylotree,
    node: PhyloNode,
    profile: AlleleProfile,
    carries: Carries,
    facts: ProfileFacts | None = None,
) -> _Described:
    """The result's expected, found, missing and extra (private) mutations; found and
    missing as ``carries`` reads the sample, so as it was scored (TASKS.md G10: a
    variant-only VCF's position without a record is the reference, which
    ``Mutation.matches`` read as not shown). ``facts`` is ``profile_facts(profile)`` if
    the caller has it."""
    expected = list(tree.expected_mutations(node))
    # An insertion is not an allele at its anchor, so it is left out here
    expected_positions = {
        m.position: m.derived for m in expected if not isinstance(m.state, Insertion)
    }
    matches = [(mutation, _carried(mutation, carries)) for mutation in expected]
    found = [m for m, matched in matches if matched is True]
    # Variants at unexpected positions, or with another allele than expected
    variants = [
        _variant(pos, ref, alt)
        for pos, ref, alt in variants_of(profile, facts)
        if not _expects(expected_positions.get(pos), alt)
    ]
    return _Described(
        expected=expected,
        found=found,
        missing=[m for m, matched in matches if matched is False],
        # and the inserted bases no expected insertion found covers (TASKS.md G16)
        extra=with_insertions(variants, private_insertions(profile, found)),
    )


def _expects(key: str | None, allele: str) -> bool:
    """Whether a node whose state at a position is ``key`` (None: none) expects a sample's
    variant ``allele`` there: its own state, or a state its either state contains
    (TASKS.md A43)."""
    return key == allele or (key is not None and allele in either.MEMBERS.get(key, ()))


def private_count(
    tree: Phylotree,
    node: PhyloNode,
    profile: AlleleProfile,
    carries: Carries,
    facts: ProfileFacts | None = None,
) -> int:
    """How many ``extra_mutations`` the sample's row would list if ``node`` were its call:
    the variants and insertions the node does not expect, each as the row prints it. The
    reference's haplogroup is reported after a failed back-off only for a sample with few
    (``evehap.core.backoff.REFERENCE_FALLBACK_MAX_PRIVATE``, TASKS.md A36)."""
    return len(_described_mutations(tree, node, profile, carries, facts).extra)


def _variant(pos: int, ref: str, alt: str) -> Mutation:
    """A sample's variant as a mutation: a deleted position is a deletion of that position,
    any other allele a substitution (``get_variants`` gives no insertions:
    ``evehap.core.private_insertions``)."""
    if alt == DELETED:
        return Mutation(position=pos, ancestral=ref, derived=alt, kind=DELETION, end=pos)
    return Mutation(position=pos, ancestral=ref, derived=alt)


def _carried(mutation: Mutation, carries: Carries) -> bool | None:
    """Whether the sample carries ``mutation``, as ``Mutation.matches`` asks it (a
    deletion of a range: every position deleted; None if it cannot tell) but read
    through ``carries``."""
    state = mutation.state
    if state is None:
        return None
    if isinstance(state, Deletion) and state.end > state.position:
        found = [carries(p, DELETED) for p in range(state.position, state.end + 1)]
        if False in found:
            return False
        return None if None in found else True
    return carries(state.position, state.key)


def _warnings(profile: AlleleProfile, facts: ProfileFacts | None = None) -> list[str]:
    """QC warnings from the input: its own, low coverage, low depth, and heteroplasmy
    or an ambiguity code (the profile's ``mixed_site_warning``; for reads only sites deep
    enough to be heteroplasmy, ``evehap.core.mixed_sites``). ``facts`` is
    ``profile_facts(profile)`` if the caller has it."""
    warnings = list(profile.input_warnings)
    # An unknown coverage is not a low one
    coverage = profile.reported_coverage()
    if coverage is not None and coverage < LOW_COVERAGE:
        warnings.append("LOW_COVERAGE")
    mean_depth = mean_depth_of(profile, facts)
    if mean_depth is not None and mean_depth < LOW_DEPTH:
        warnings.append("LOW_DEPTH")
    if mixed_site_counts(profile, facts).mixed > 0:
        warnings.append(profile.mixed_site_warning)
    return warnings
