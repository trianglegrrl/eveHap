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
reviewer's damaged ~1x BAMs). Two caps keep the call from looking more certain than the
evidence that ranked the candidates: the score is at most the best-scoring node's own
score, and the quality is at most "medium", since the best-scoring node was not supported;
the number is kept below the "high" threshold too, so a filter on it agrees with the label.
A call whose own branch is supported only at hotspot states (``HOTSPOT_BRANCHES``) is
capped the same way.
The formula is A17's to change, the label G1's.
"""

from dataclasses import replace
from typing import List, Mapping, NamedTuple, Optional, Sequence, Tuple

from evehap.core.backoff import (
    BranchEvidence,
    Carries,
    ExpectedStates,
    Placement,
    State,
    Weak,
    branch_evidence,
    branch_outcomes,
)
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.polys import DELETED, DELETION, INSERTION, Mutation
from evehap.core.profile import AlleleProfile
from evehap.output.result import CONFIDENCE_DECIMALS, HaplogroupResult

#: Score thresholds of the quality label (unchanged; G1 replaces the label)
HIGH_QUALITY_SCORE = 0.9
MEDIUM_QUALITY_SCORE = 0.7
QUALITY_ORDER = ("low", "medium", "high")

#: (lowest coverage fraction, confidence factor), highest first (unchanged; see G1)
COVERAGE_FACTORS = ((0.50, 1.0), (0.25, 0.7), (0.10, 0.5), (0.0, 0.3))

#: Highest quality of a backed-off call. Chosen on the reviewer's simulated sets (25 review-c
#: sets x 400 nodes and 7 review-e sets x 300, both trees, the --damage-filter sets read with
#: the matching --library-type): with the score capped at the best node's score alone,
#: ancestor calls were "high" more often than exact calls on 5 sets; capping as well only a
#: branch resting on one state left 1 (RSRS tree, single-stranded ~1x, filtered: 9 of 82
#: against 17 of 218); with this cap, none where the back-off decides. Not derived from
#: real data.
BACKED_OFF_MAX_QUALITY = "medium"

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
#: Warning of a root call confirmed at only some of the kept sites of the branches just
#: below it, and so capped as a backed-off call is (TASKS.md A26, ``_partly_shown_root``)
ROOT_PARTLY_SHOWN = "ROOT_PARTLY_SHOWN"

#: Mean read depth below which LOW_DEPTH is raised; coverage below which LOW_COVERAGE is
LOW_DEPTH = 10
LOW_COVERAGE = 0.5


def own_branch_evidence(
    tree: Phylotree,
    parents: Mapping[str, Optional[str]],
    name: str,
    expected: ExpectedStates,
    carries: Carries,
    weak: Optional[Weak] = None,
) -> BranchEvidence:
    """Evidence on the branch from ``name``'s parent to ``name`` (the root's branch is its
    difference from rCRS), as the back-off judged it."""
    parent = parents[name]
    before = expected(tree.nodes[parent]) if parent is not None else set()
    return branch_evidence(expected(tree.nodes[name]), before, carries, weak)


def supported_only_at_hotspots(
    tree: Phylotree,
    parents: Mapping[str, Optional[str]],
    name: str,
    expected: ExpectedStates,
    observed: Tuple[Carries, Optional[Weak]],
    recurrence: Mapping[State, int],
) -> bool:
    """Whether some state of ``name``'s own branch is observed as expected, and every such
    state is one the tree changes on at least HOTSPOT_BRANCHES branches (``recurrence``,
    ``branch_recurrence``)."""
    parent = parents[name]
    before = expected(tree.nodes[parent]) if parent is not None else set()
    carries, weak = observed
    supporting = [
        change
        for outcome, _, change in branch_outcomes(expected(tree.nodes[name]), before, carries, weak)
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
    """The quality label of a coverage-adjusted confidence."""
    if confidence >= HIGH_QUALITY_SCORE:
        return "high"
    if confidence >= MEDIUM_QUALITY_SCORE:
        return "medium"
    return "low"


def placed_result(
    profile: AlleleProfile,
    tree: Phylotree,
    placement: Placement,
    scores: Sequence[Tuple[str, float]],
    node_score: float,
    own: BranchEvidence,
    carries: Carries,
    hotspots_only: bool = False,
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
    """
    node = placement.node
    if node is None:
        raise ValueError("no node to report")
    called = node.haplogroup
    # Above every best-scoring node: backed off, or a tie resolved at its common ancestor
    backed_off = called not in placement.tied
    score = backed_off_score(own, scores[0][1]) if backed_off else node_score
    partly_shown = _partly_shown_root(placement)
    capped = backed_off or partly_shown or hotspots_only
    confidence, label = _confidence_and_label(score, profile, capped)
    described = _described_mutations(tree, node, profile, carries)
    flags = [ROOT_PARTLY_SHOWN] if partly_shown else []
    if backed_off:
        flags.append("BACKED_OFF")
    return HaplogroupResult(
        sample_id=profile.sample_id,
        haplogroup=called,
        confidence=confidence,
        quality=label,
        method="kulczynski",
        alternative_haplogroups=[s for s in scores[:5] if s[0] != called][:4],
        coverage_fraction=profile.reported_coverage(),
        mean_depth=profile.mean_depth(),
        warnings=[*_warnings(profile), *flags],
        expected_mutations=described.expected,
        found_mutations=described.found,
        missing_mutations=described.missing,
        extra_mutations=described.extra,
        backed_off_from=_backed_off_from(placement, called) if backed_off else None,
        best_haplogroups=list(placement.tied) if backed_off else [],
    )


def _confidence_and_label(score: float, profile: AlleleProfile, capped: bool) -> Tuple[float, str]:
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
        return replace(base, warnings=warnings)
    started = next((name for name in (placement.start, placement.best) if name != root), None)
    return replace(
        base,
        warnings=warnings,
        backed_off_from=started,
        backed_off_to=root,
        best_haplogroups=list(placement.tied),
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

    expected: List[Mutation]
    found: List[Mutation]
    missing: List[Mutation]
    extra: List[Mutation]


def _described_mutations(
    tree: Phylotree, node: PhyloNode, profile: AlleleProfile, carries: Carries
) -> _Described:
    """The result's expected, found, missing and extra (private) mutations; found and
    missing as ``carries`` reads the sample, so as it was scored (TASKS.md G10: a
    variant-only VCF's position without a record is the reference, which
    ``Mutation.matches`` read as not shown)."""
    expected = list(tree.expected_mutations(node))
    # An insertion is not an allele at its anchor, so it is left out here
    expected_positions = {m.position: m.derived for m in expected if m.kind != INSERTION}
    matches = [(mutation, _carried(mutation, carries)) for mutation in expected]
    return _Described(
        expected=expected,
        found=[m for m, matched in matches if matched is True],
        missing=[m for m, matched in matches if matched is False],
        # Variants at unexpected positions, or with another allele than expected
        extra=[
            Mutation(position=pos, ancestral=ref, derived=alt, weight=1.0)
            for pos, ref, alt in profile.get_variants()
            if expected_positions.get(pos) != alt
        ],
    )


def _carried(mutation: Mutation, carries: Carries) -> Optional[bool]:
    """Whether the sample carries ``mutation``, as ``Mutation.matches`` asks it (a
    deletion of a range: every position deleted; None if it cannot tell) but read
    through ``carries``."""
    if not mutation.is_scored:
        return None
    if mutation.kind == DELETION and mutation.end is not None and mutation.end > mutation.position:
        found = [carries(p, DELETED) for p in range(mutation.position, mutation.end + 1)]
        if False in found:
            return False
        return None if None in found else True
    return carries(mutation.position, mutation.state_key)


def _warnings(profile: AlleleProfile) -> List[str]:
    """QC warnings from the input: its own, low coverage, low depth, heteroplasmy."""
    warnings = list(profile.input_warnings)
    # An unknown coverage is not a low one
    coverage = profile.reported_coverage()
    if coverage is not None and coverage < LOW_COVERAGE:
        warnings.append("LOW_COVERAGE")
    mean_depth = profile.mean_depth()
    if mean_depth is not None and mean_depth < LOW_DEPTH:
        warnings.append("LOW_DEPTH")
    heteroplasmic_count = len(profile.heteroplasmic_sites) + sum(
        1 for obs in profile.observations.values() if obs.is_heteroplasmic
    )
    if heteroplasmic_count > 0:
        warnings.append("HETEROPLASMY")
    return warnings
