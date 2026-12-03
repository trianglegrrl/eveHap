"""The result for a placed sample, with numbers that describe the reported node (TASKS.md
A1, G9).

A call at one of the best-scoring nodes reports that node's Kulczynski score. A call that
backed off reports an ancestor, whose Kulczynski score can be 0 although its own branch is
supported: the score ignores states a branch drops (back mutations), and its sample term
counts every variant the descendants explain as unexplained. A backed-off call reports its
lineage evidence instead: of the branch states observed from the root down to the reported
node, the fraction observed as expected. The formula is A17's to change, the label G1's.
"""

from typing import List, Mapping, Optional, Sequence, Tuple

from evehap.core.backoff import (
    BranchEvidence,
    Carries,
    ExpectedStates,
    Placement,
    Weak,
    branch_evidence,
)
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.polys import INSERTION, Mutation
from evehap.core.profile import AlleleProfile
from evehap.output.result import HaplogroupResult

#: Score thresholds of the quality label (unchanged; G1 replaces the label)
HIGH_QUALITY_SCORE = 0.9
MEDIUM_QUALITY_SCORE = 0.7

#: (lowest coverage fraction, confidence factor), highest first (unchanged; see G1)
COVERAGE_FACTORS = ((0.50, 1.0), (0.25, 0.7), (0.10, 0.5), (0.0, 0.3))

#: Mean read depth below which LOW_DEPTH is raised; coverage below which LOW_COVERAGE is
LOW_DEPTH = 10
LOW_COVERAGE = 0.5


def lineage_evidence(
    tree: Phylotree,
    parents: Mapping[str, Optional[str]],
    name: str,
    expected: ExpectedStates,
    carries: Carries,
    weak: Optional[Weak] = None,
) -> BranchEvidence:
    """Evidence summed over every branch from the root down to ``name``. The root's own
    "branch" (its difference from rCRS) is left out: it is the same for every lineage."""
    support = conflict = unobserved = weak_support = 0
    current = name
    parent = parents[current]
    while parent is not None:
        evidence = branch_evidence(
            expected(tree.nodes[current]), expected(tree.nodes[parent]), carries, weak
        )
        support += evidence.support
        conflict += evidence.conflict
        unobserved += evidence.unobserved
        weak_support += evidence.weak_support
        current, parent = parent, parents[parent]
    return BranchEvidence(support, conflict, unobserved, weak_support)


def lineage_score(evidence: BranchEvidence) -> float:
    """Fraction of the observed lineage states observed as expected; 0 if none observed."""
    observed = evidence.support + evidence.conflict
    return evidence.support / observed if observed else 0.0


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
    lineage: BranchEvidence,
) -> HaplogroupResult:
    """The result for a sample placed at ``placement.node`` (which must not be None).

    Args:
        profile: The sample, as classified
        tree: The tree it was placed on
        placement: Where the back-off placed it
        scores: (node name, score), best first
        node_score: The reported node's Kulczynski score
        lineage: The reported node's ``lineage_evidence``
    """
    node = placement.node
    if node is None:
        raise ValueError("no node to report")
    called = node.haplogroup
    # Above every best-scoring node: backed off, or a tie resolved at its common ancestor
    backed_off = called not in placement.tied
    score = lineage_score(lineage) if backed_off else node_score
    confidence = coverage_adjusted(score, profile.coverage_fraction())
    result = HaplogroupResult(
        sample_id=profile.sample_id,
        haplogroup=called,
        confidence=confidence,
        # From the coverage-adjusted value, so low coverage is never "high" (TASKS.md G1)
        quality=quality(confidence),
        method="kulczynski",
        alternative_haplogroups=[s for s in scores[:5] if s[0] != called][:4],
        coverage_fraction=profile.reported_coverage(),
        mean_depth=profile.mean_depth(),
        warnings=_warnings(profile),
    )
    _describe_mutations(result, tree, node, profile)
    if backed_off:
        result.warnings.append("BACKED_OFF")
        # A tie resolved at its common ancestor started from the tied nodes themselves
        result.backed_off_from = placement.start if placement.start != called else placement.best
        result.best_haplogroups = list(placement.tied)
    return result


def _describe_mutations(
    result: HaplogroupResult, tree: Phylotree, node: PhyloNode, profile: AlleleProfile
) -> None:
    """Fill the result's expected, found, missing and extra (private) mutations."""
    expected_mutations = list(tree.expected_mutations(node))
    result.expected_mutations = expected_mutations
    # An insertion is not an allele at its anchor, so it is left out here
    expected_positions = {m.position: m.derived for m in expected_mutations if m.kind != INSERTION}
    for mutation in expected_mutations:
        match_result = mutation.matches(profile)
        if match_result is True:
            result.found_mutations.append(mutation)
        elif match_result is False:
            result.missing_mutations.append(mutation)
    # Variants at unexpected positions, or with another allele than expected
    for pos, ref, alt in profile.get_variants():
        if expected_positions.get(pos) != alt:
            result.extra_mutations.append(
                Mutation(position=pos, ancestral=ref, derived=alt, weight=1.0)
            )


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
