"""Classification for eveHap: Kulczynski scoring (``evehap.core.scorer``), then the
back-off rule.

The reported node is chosen from the scores by ``evehap.core.backoff`` (TASKS.md A1).
Tree traversal was removed in 1.0.0 (TASKS.md A5): it returned wrong haplogroups on
error-free data.
"""

import warnings
from dataclasses import replace
from functools import partial

from evehap.core.backoff import (
    ROOT_TOO_DISTANT,
    Carries,
    Placement,
    Rooting,
    Weak,
    damage_like_on_few_reads,
    place,
    root_tree,
    too_distant_from,
)
from evehap.core.deletion_placement import NodeAlleles, node_alleles, place_deletions
from evehap.core.hotspots import exclude_hotspots, hotspot_positions
from evehap.core.minor_haplotype import (
    DAMAGE_REMOVED_MIXED_SITES,
    SUMMARY_FAILED,
    MinorSummaryWarning,
    MinorTree,
    mixed_site_list,
    summarize,
)
from evehap.core.mixed_sites import low_depth_positions, mixed_site_counts
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.profile import (
    DAMAGE_FILTERED,
    DAMAGE_MASKED_BASES,
    READS_FORMAT,
    AlleleProfile,
)
from evehap.core.reported import (
    DEFAULT_TOP_N,
    own_branch_evidence,
    path_evidence,
    placed_result,
    supported_only_at_hotspots,
    unplaced_result,
)
from evehap.core.root_damage import DAMAGE_SUSPECTED, damage_suspected
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from evehap.core.tree_spellings import Cluster, read_in_tree_notation, tree_clusters
from evehap.core.weights import load_mutation_weights
from evehap.output.result import NO_CALL, HaplogroupResult

# Importers of these from here keep working
__all__ = ["Classifier", "KulczynskiScorer", "check_method", "load_mutation_weights"]

#: Accepted values of ``method``; both mean Kulczynski scoring
METHODS = ("auto", "kulczynski")
REMOVED_METHOD = "traversal"
REMOVED_METHOD_MESSAGE = (
    "--method traversal was removed in 1.0.0: it returned wrong haplogroups on error-free "
    "data (TASKS.md A5). kulczynski is the only method; low-coverage input backs off to a "
    "supported ancestor instead."
)

#: Warning, from a tree with no node equal to the RSRS (TASKS.md E8), on every result the
#: back-off decides: a placed call, or NA with NO_SUPPORTED_NODE. An NA decided before it
#: (NO_DATA, NO_MATCH, TOO_FEW_SITES) does not carry it.
ROOT_ASSUMED = "ROOT_ASSUMED"

#: Fewest informative tree positions (positions where some node expects a state) the input
#: must show before any call is made (TASKS.md A1, "NA at the floor"; warning TOO_FEW_SITES).
#: About 4,650 of the 16,569 positions are informative, some 28 per 100 bp, so 20 is less
#: than one read's worth. In the degraded-input simulation (FASTA showing 2% of the genome,
#: about 90 informative positions) the back-off itself, not this floor, decides NA.
MIN_INFORMATIVE_SITES = 20


class Classifier:
    """Haplogroup classifier: Kulczynski scoring and the back-off rule."""

    def __init__(
        self,
        phylotree: Phylotree,
        method: str = "auto",
        reference: str | None = None,
        weights_path: str | None = None,
        top_n: int = DEFAULT_TOP_N,
    ) -> None:
        """Initialize classifier.

        Args:
            phylotree: Phylotree reference
            method: 'kulczynski', or 'auto' (the same); kept for compatibility
            reference: Optional reference sequence (rCRS). If provided, missing
                      positions in VCF profiles will be assumed to match reference.
            weights_path: Weights file to score with instead of the tree's own
                (``Phylotree.weights_path``); see ``KulczynskiScorer``.
            top_n: How many alternatives a placed result lists
                (``alternative_haplogroups``): the best-scoring nodes other than the call

        Raises:
            ValueError: If ``method`` is not one of METHODS (``traversal`` was removed),
                or ``top_n`` is below 1
            FileNotFoundError: If the weights file does not exist
        """
        check_method(method)
        if top_n < 1:
            raise ValueError(f"top_n must be at least 1, got {top_n}")
        self.top_n = top_n
        self.phylotree = phylotree
        self.method = method
        self.reference = reference

        self._scorer = KulczynskiScorer(phylotree, reference=reference, weights_path=weights_path)
        # The tree rooted at its common ancestor, with the root's kept sites; on first use
        self._rooting: Rooting | None = None
        # Where the tree's indels cluster, and its spellings there; on first use
        self._clusters: tuple[Cluster, ...] | None = None
        # Each node's states at bases and deletions, for placing a deletion beside an
        # ambiguity code; on first use
        self._node_alleles: dict[str, NodeAlleles] | None = None

    def classify(self, profile: AlleleProfile) -> HaplogroupResult:
        """Classify sample and return haplogroup result.

        Args:
            profile: Sample profile

        Returns:
            HaplogroupResult with classification details
        """
        result, profile = self._call(profile)
        try:
            return self._with_minor_summary(result, profile)
        except Exception as error:  # boundary: the summary never costs the call (H3)
            warnings.warn(
                MinorSummaryWarning(
                    f"{profile.sample_id}: the minor-allele summary failed ({error!r}); the "
                    "call stands, minor_verdict is 'error'. This is a bug in eveHap"
                ),
                stacklevel=2,
            )
            return replace(result, minor_verdict=SUMMARY_FAILED)

    def _with_minor_summary(
        self, result: HaplogroupResult, profile: AlleleProfile
    ) -> HaplogroupResult:
        """``result`` with the minor-allele summary of ``profile`` (TASKS.md H3)."""
        sites = mixed_site_list(profile)
        tree = MinorTree(
            classify=lambda minor_haplotype: self._call(minor_haplotype)[0].haplogroup,
            expected_of=self._expected_of,
            call_or_ancestor=self._call_or_ancestor,
            no_call=NO_CALL,
            hotspots=hotspot_positions(self.phylotree.hotspot_polys),
        )
        minor = summarize(profile, result.haplogroup, sites, tree)
        return replace(
            result,
            mixed_site_list=sites,
            minor_haplogroup=minor.haplogroup,
            minor_support=minor.support,
            minor_conflict=minor.conflict,
            minor_verdict=minor.verdict,
            damage_removed_mixed_sites=profile.metadata.get(DAMAGE_REMOVED_MIXED_SITES),
        )

    def _call_or_ancestor(self, called: str, minor: str) -> bool:
        """Whether ``minor`` is ``called`` or an ancestor of it; False when the tree holds
        either not."""
        node = self.phylotree.get_haplogroup(called)
        if node is None or self.phylotree.get_haplogroup(minor) is None:
            return False
        return minor in {above.haplogroup for above in node.get_path_from_root()}

    def _expected_of(self, haplogroup: str) -> frozenset[tuple[int, str]] | None:
        """The expected states of ``haplogroup``; None when the tree has no such node."""
        node = self.phylotree.get_haplogroup(haplogroup)
        return None if node is None else frozenset(self._scorer.expected_states(node))

    def _call(self, profile: AlleleProfile) -> tuple[HaplogroupResult, AlleleProfile]:
        """The sample's call, without the minor summary, and the profile as scored."""
        if profile.deletion_placements:
            profile = self._place_deletions(profile)
        profile = self.read_in_tree_notation(profile)
        # Haplogrep's recurrent hotspot polys say nothing about the haplogroup (TASKS.md A20)
        profile, _ = exclude_hotspots(profile, self.phylotree.hotspot_polys)
        # Nothing observed and nothing assumed: no basis for any call
        if not profile.has_data():
            result = _no_call(profile, _no_data_warning(profile))
        else:
            result = self._classify_kulczynski(profile)
        mixed = mixed_site_counts(profile)
        # Damage is filtered on reads, by the BAM adapter (TASKS.md A7, A15)
        result = replace(
            result,
            damage_filtered=bool(profile.metadata.get(DAMAGE_FILTERED, False)),
            damage_masked_bases=profile.metadata.get(DAMAGE_MASKED_BASES),
            mixed_sites=mixed.mixed,
            unresolved_mixed_sites=mixed.unresolved,
            low_depth_positions=low_depth_positions(profile),
            # An NA from reads has a depth too (TASKS.md G7)
            mean_depth=profile.mean_depth(),
        )
        return result, profile

    def read_in_tree_notation(self, profile: AlleleProfile) -> AlleleProfile:
        """``profile`` with a sequence the tree writes another way read in the tree's
        notation (``evehap.core.tree_spellings``, TASKS.md A21); not changed itself."""
        if self._clusters is None:
            nodes = list(self.phylotree.nodes.values())
            self._clusters = tree_clusters(
                [self._scorer.expected_states(node) for node in nodes],
                rcrs_sequence(),
                sequence_states=[self._scorer.sequence_states(node) for node in nodes],
            )
        return read_in_tree_notation(profile, self._clusters, rcrs_sequence())

    def _place_deletions(self, profile: AlleleProfile) -> AlleleProfile:
        """``profile`` with each deletion beside an ambiguity code read where the states
        of the sample's own branch place it (``evehap.core.deletion_placement``): the
        node called with the disputed positions unobserved, its ancestors and its
        descendants. Every node's states would let another lineage's choose
        (L0d2b1b*'s placed B5a1d*1's deletion on its 16261T); not changed itself."""
        reference = rcrs_sequence()
        unplaced = place_deletions(profile, [], reference)
        called = self.phylotree.get_haplogroup(self._call(unplaced)[0].haplogroup)
        if called is None:
            return unplaced
        if self._node_alleles is None:
            self._node_alleles = {
                node.haplogroup: node_alleles(self._scorer.expected_states(node))
                for node in self.phylotree.nodes.values()
            }
        branch = [*called.get_path_from_root(), *_descendants(called)]
        nodes = [self._node_alleles[node.haplogroup] for node in branch]
        return place_deletions(profile, nodes, reference)

    def _classify_kulczynski(self, profile: AlleleProfile) -> HaplogroupResult:
        """Classify using Kulczynski scoring, then back off to a supported node (TASKS.md A1).

        Args:
            profile: Sample profile

        Returns:
            HaplogroupResult; NA when too few informative sites are observed or no node
            on the way up from the best one is supported
        """
        # Exhaustive search like Haplogrep3; every node, so that all ties are seen
        scores = self._scorer.score_all(profile, top_n=len(self.phylotree.nodes))
        if not scores:
            return _no_call(profile, "NO_MATCH")
        if self._scorer.informative_sites(profile) < MIN_INFORMATIVE_SITES:
            return _no_call(profile, "TOO_FEW_SITES")
        if self._rooting is None:
            self._rooting = root_tree(self.phylotree, self._scorer.expected_states)
        result = self._place(profile, scores, self._rooting)
        if self._rooting.root_assumed:
            return replace(result, warnings=[*result.warnings, ROOT_ASSUMED])
        return result

    def _place(
        self, profile: AlleleProfile, scores: list[tuple[str, float]], rooting: Rooting
    ) -> HaplogroupResult:
        """Back off from the scores to a supported node and build its result (TASKS.md A1)."""
        carries = partial(self._scorer.carries, profile)
        weak = damage_like_on_few_reads(profile)
        placement = place(
            self.phylotree,
            rooting.parents,
            scores,
            self._scorer.expected_states,
            carries,
            weak,
            rooting.kept,
            too_distant_from(profile, carries),
            reads=profile.source_format == READS_FORMAT,
            recurrence=rooting.recurrence,
        )
        if placement.node is None:
            result = unplaced_result(profile, placement)
            return self._with_damage_hint(result, profile, placement, carries)
        return self._placed(profile, scores, rooting, placement, placement.node, (carries, weak))

    def _placed(
        self,
        profile: AlleleProfile,
        scores: list[tuple[str, float]],
        rooting: Rooting,
        placement: Placement,
        node: PhyloNode,
        observed: tuple[Carries, Weak | None],
    ) -> HaplogroupResult:
        """The result of a placement at ``node`` (``placement.node``): its score, and the
        evidence of its own branch and of its path."""
        carries, weak = observed
        expected = self._scorer.expected_states
        score = dict(scores).get(node.haplogroup)
        if score is None:
            score = self._scorer.score(profile, node)
        own = own_branch_evidence(
            self.phylotree, rooting.parents, node.haplogroup, expected, carries, weak
        )
        hotspots_only = supported_only_at_hotspots(
            self.phylotree,
            rooting.parents,
            node.haplogroup,
            expected,
            (carries, weak),
            rooting.recurrence,
        )
        path = path_evidence(
            self.phylotree, rooting.parents, node.haplogroup, expected, carries, weak
        )
        return placed_result(
            profile,
            self.phylotree,
            placement,
            scores,
            score,
            own,
            carries,
            hotspots_only,
            path,
            self.top_n,
        )

    def _with_damage_hint(
        self,
        result: HaplogroupResult,
        profile: AlleleProfile,
        placement: Placement,
        carries: Carries,
    ) -> HaplogroupResult:
        """``result`` with DAMAGE_SUSPECTED when the sample was refused as too far from
        the root and its differences from it look like damage (TASKS.md A32)."""
        root = self.phylotree.get_haplogroup(placement.stopped_at or "")
        if placement.refusal != ROOT_TOO_DISTANT or root is None:
            return result
        states = sorted(self._scorer.expected_states(root))
        if not damage_suspected(profile, carries, states):
            return result
        return replace(result, warnings=[*result.warnings, DAMAGE_SUSPECTED])


def check_method(method: str) -> None:
    """Raise ValueError unless ``method`` is one of METHODS."""
    if method == REMOVED_METHOD:
        raise ValueError(REMOVED_METHOD_MESSAGE)
    if method not in METHODS:
        raise ValueError(f"unknown method {method!r}; expected one of {', '.join(METHODS)}")


def _no_call(profile: AlleleProfile, warning: str) -> HaplogroupResult:
    """The NA result for this profile, with its reported coverage and input warnings."""
    base = HaplogroupResult.no_call(profile.sample_id, warning, profile.reported_coverage())
    return replace(base, warnings=[*base.warnings, *profile.input_warnings])


def _no_data_warning(profile: AlleleProfile) -> str:
    """Why a profile with no data gets no call. Input whose coverage is not measured (a
    variant-only VCF) says so in its own words, because no called record is also what an
    rCRS-identical sample gives there."""
    return "NO_DATA" if profile.coverage_is_measured else "NO_CALLED_RECORDS"


def _descendants(node: PhyloNode) -> list[PhyloNode]:
    """Every node below ``node``."""
    found: list[PhyloNode] = []
    stack = list(node.children)
    while stack:
        child = stack.pop()
        found.append(child)
        stack.extend(child.children)
    return found
