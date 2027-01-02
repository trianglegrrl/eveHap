"""Classification for eveHap: Kulczynski scoring (``evehap.core.scorer``), then the
back-off rule.

The reported node is chosen from the scores by ``evehap.core.backoff`` (TASKS.md A1).
Tree traversal was removed in 1.0.0 (TASKS.md A5): it returned wrong haplogroups on
error-free data.
"""

import warnings
from collections.abc import Sequence
from dataclasses import replace
from functools import partial

from evehap.core.backoff import (
    ROOT_TOO_DISTANT,
    Carries,
    Placement,
    Rooting,
    Weak,
    damage_like_on_few_reads,
    differences_from,
    place,
    root_tree,
    too_distant_from,
)
from evehap.core.complete_input import profile_is_complete
from evehap.core.deletion_placement import NodeAlleles, node_alleles, place_deletions
from evehap.core.hotspots import exclude_hotspots, hotspot_positions
from evehap.core.length_variant_profiles import LengthVariants
from evehap.core.length_variants import tree_rates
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
    FASTA_FORMAT,
    READS_FORMAT,
    AlleleProfile,
)
from evehap.core.profile_facts import (
    ProfileFacts,
    apart_of,
    mean_depth_of,
    profile_facts,
    variants_of,
)
from evehap.core.ranking import Ranking
from evehap.core.reported import (
    DEFAULT_TOP_N,
    own_branch_evidence,
    path_evidence,
    placed_result,
    private_count,
    supported_only_at_hotspots,
    unplaced_result,
)
from evehap.core.root_damage import DAMAGE_SUSPECTED, damage_suspected
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from evehap.core.tree_spellings import Cluster, read_in_tree_notation, tree_clusters
from evehap.core.unaligned import TreeSpellings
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

#: Mean read depth (the row's ``depth``: over the observed positions) below which a sample
#: read from BAM or CRAM reads is scored with every mutation weighing the same on a tree
#: whose weights are derived from its own branch counts (a mitoLeaf tree, TASKS.md A35).
#: Owner ruling R-39 (2026-12-29): "ship weights only for complete, high-coverage input and
#: keep unweighted scoring for low-coverage reads". On the 40,000-sample truth simulation of
#: the pinned mitoLeaf tree the derived weights added 32 wrong calls in the read cells of
#: nominal depth 0.1x to 2x, none at 5x and above, and none for input that is not reads
#: (``docs/design/mitoleaf-weights.md``). A depth of exactly 5 is scored with the weights.
WEIGHTS_MIN_READ_DEPTH = 5.0
#: Warning on a result scored unweighted for that reason
UNWEIGHTED_LOW_DEPTH = "UNWEIGHTED_LOW_DEPTH"
#: Warning on a result of reads below the same floor on a tree whose bundled weights file
#: has a stand-in there (``evehap.resources.LOW_DEPTH_WEIGHTS``): the ``rsrs`` tree, whose
#: reads below the floor are scored with Haplogrep's weights file as it is distributed, not
#: with the one that follows the tree's branch counts (TASKS.md A44). Owner ruling R-312
#: (2027-01-01): the branch-count weights for VCF, FASTA, HSD and full-depth reads;
#: "low-coverage reads keep today's weights, as ruled for the mitoLeaf weights". On the
#: 40,000-sample ``rsrs`` simulation the branch-count weights moved 17 read calls, all in
#: cells of nominal depth 0.1x to 2x, and wrong calls there went from 73 to 75
#: (``docs/design/rsrs-weights.md``).
LOW_DEPTH_WEIGHTS = "LOW_DEPTH_WEIGHTS"
#: Warnings of a no-call made before any score is used (``_classify_kulczynski``): such a
#: row was not scored, with weights or without
NOT_SCORED = frozenset({"NO_MATCH", "TOO_FEW_SITES"})


class Classifier:
    """Haplogroup classifier: Kulczynski scoring and the back-off rule."""

    def __init__(
        self,
        phylotree: Phylotree,
        method: str = "auto",
        reference: str | None = None,
        weights_path: str | None = None,
        top_n: int = DEFAULT_TOP_N,
        weights: dict[str, float] | None = None,
    ) -> None:
        """Initialize classifier.

        Args:
            phylotree: Phylotree reference
            method: 'kulczynski', or 'auto' (the same); kept for compatibility
            reference: The reference sequence (rCRS); positions a VCF lacks match it
            weights_path: Weights file to score with instead of the tree's own
                (``Phylotree.weights_path``); ``weights``: a ready table in place of any
                file. See ``KulczynskiScorer``.
            top_n: How many alternatives a placed result lists: the best-scoring nodes
                other than the call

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
        self._scorer = KulczynskiScorer(phylotree, reference, weights_path, weights)
        # The same tree as reads below WEIGHTS_MIN_READ_DEPTH are scored, and the warning
        # their rows carry: with every mutation weighing the same where the weights are
        # derived from the tree (A35), with the stand-in of a bundled weights file that
        # has one (A44); None where reads of any depth are scored as everything else is
        self._low_depth = self._scorer.low_depth()
        self._low_depth_warning = (
            UNWEIGHTED_LOW_DEPTH if self._scorer.weights_derived else LOW_DEPTH_WEIGHTS
        )
        # The tree rooted at its common ancestor, with the root's kept sites; on first use
        self._rooting: Rooting | None = None
        # Where the tree's indels cluster, and its spellings there; on first use
        self._clusters: tuple[Cluster, ...] | None = None
        # The tree's rates, by which a FASTA's length-variant windows are spelled; on
        # first use
        self._length_variants: LengthVariants | None = None
        self._spellings: TreeSpellings | None = None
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
        result, profile, facts = self._call(profile)
        try:
            return self._with_minor_summary(result, profile, facts)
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
        self, result: HaplogroupResult, profile: AlleleProfile, facts: ProfileFacts
    ) -> HaplogroupResult:
        """``result`` with the minor-allele summary of ``profile`` (TASKS.md H3), whose
        facts are ``facts``."""
        sites = mixed_site_list(profile, facts)
        # the call's own, whatever the minor's depth
        scorer = self._scorer_for(profile, facts)
        tree = MinorTree(
            classify=lambda minor_haplotype: self._call(minor_haplotype, scorer)[0].haplogroup,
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

    def _scorer_for(
        self, profile: AlleleProfile, facts: ProfileFacts | None = None
    ) -> KulczynskiScorer:
        """The scorer for ``profile`` as it is scored: the low-depth one for reads whose
        mean depth, the row's ``depth``, is below WEIGHTS_MIN_READ_DEPTH on a tree that
        has one (``KulczynskiScorer.low_depth``, TASKS.md A35, A44); else the tree's own.
        Input that is not reads is never below the floor, whatever depth it states (a
        VCF's DP). ``facts`` is ``profile_facts(profile)`` if the caller has it."""
        if self._low_depth is None or profile.source_format != READS_FORMAT:
            return self._scorer
        depth = mean_depth_of(profile, facts)
        if depth is None or depth >= WEIGHTS_MIN_READ_DEPTH:
            return self._scorer
        return self._low_depth

    def _call(
        self, profile: AlleleProfile, scorer: KulczynskiScorer | None = None
    ) -> tuple[HaplogroupResult, AlleleProfile, ProfileFacts]:
        """The sample's call, without the minor summary, the profile as scored and that
        profile's facts: by ``scorer`` if given (the minor haplotype is scored as its
        sample's call was), else by the scorer its depth as scored chooses
        (``_scorer_for``)."""
        if profile.deletion_placements:
            profile = self._place_deletions(profile, scorer)
        profile = self.read_length_variants(profile)
        profile = self.read_in_tree_notation(profile)
        # Haplogrep's recurrent hotspot polys say nothing about the haplogroup (TASKS.md A20)
        profile, _ = exclude_hotspots(profile, self.phylotree.hotspot_polys)
        # The profile is not changed from here on: its observations are read once, for
        # the scores, the private variants, the mixed sites and the depths (TASKS.md R15)
        facts = profile_facts(profile)
        # Nothing observed and nothing assumed: no basis for any call
        if not profile.has_data():
            result = _no_call(profile, _no_data_warning(profile))
        else:
            scorer = scorer or self._scorer_for(profile, facts)
            result = self._classify_kulczynski(profile, scorer, facts)
            # A row no score decided was not scored by the low-depth scorer: no warning,
            # and its weights_sha256 stays the run's
            if scorer is self._low_depth and not NOT_SCORED & set(result.warnings):
                result = replace(result, warnings=[*result.warnings, self._low_depth_warning])
        mixed = mixed_site_counts(profile, facts)
        # Damage is filtered on reads, by the BAM adapter (TASKS.md A7, A15)
        result = replace(
            result,
            damage_filtered=bool(profile.metadata.get(DAMAGE_FILTERED, False)),
            damage_masked_bases=profile.metadata.get(DAMAGE_MASKED_BASES),
            mixed_sites=mixed.mixed,
            unresolved_mixed_sites=mixed.unresolved,
            low_depth_positions=low_depth_positions(profile, facts),
            # An NA from reads has a depth too (TASKS.md G7)
            mean_depth=facts.mean_depth,
        )
        return result, profile, facts

    def read_length_variants(self, profile: AlleleProfile) -> AlleleProfile:
        """``profile`` with its length-variant regions read as the published alignment
        (``evehap.core.length_variants``, TASKS.md A39); not changed itself. Only a
        profile read from a FASTA: an aligner wrote it. An HSD line is read as written
        until it is re-aligned too (TASKS.md B25), a VCF's and a BAM's indels are their
        caller's."""
        if profile.source_format != FASTA_FORMAT:
            return profile
        if self._length_variants is None:
            nodes = list(self.phylotree.nodes.values())
            states = {id(node): frozenset(self._scorer.expected_states(node)) for node in nodes}
            branches = [
                (states[id(node)], states[id(node.parent)] if node.parent else frozenset())
                for node in nodes
            ]
            rcrs = rcrs_sequence()
            self._length_variants = LengthVariants(tree_rates(branches, len(rcrs)), rcrs)
        return self._length_variants.read(profile)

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

    def spellings(self) -> TreeSpellings:
        """What the tree writes, for finding a sample's indel it writes another way
        (``evehap.core.unaligned``, TASKS.md B23); made once, when first asked for."""
        if self._spellings is None:
            nodes = list(self.phylotree.nodes.values())
            self._spellings = TreeSpellings(
                [self._scorer.expected_states(node) for node in nodes],
                [self._scorer.sequence_states(node) for node in nodes],
                self.phylotree.hotspot_polys,
                [poly for node in nodes for poly in node.defining_mutations if not poly.is_scored],
            )
        return self._spellings

    def _place_deletions(
        self, profile: AlleleProfile, scorer: KulczynskiScorer | None
    ) -> AlleleProfile:
        """``profile`` with each deletion beside an ambiguity code read where the states
        of the sample's own branch place it (``evehap.core.deletion_placement``): the
        node called with the disputed positions unobserved, its ancestors and its
        descendants. Every node's states would let another lineage's choose
        (L0d2b1b*'s placed B5a1d*1's deletion on its 16261T); not changed itself."""
        reference = rcrs_sequence()
        unplaced = place_deletions(profile, [], reference)
        called = self.phylotree.get_haplogroup(self._call(unplaced, scorer)[0].haplogroup)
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

    def _classify_kulczynski(
        self,
        profile: AlleleProfile,
        scorer: KulczynskiScorer | None = None,
        facts: ProfileFacts | None = None,
    ) -> HaplogroupResult:
        """Classify using Kulczynski scoring, then back off to a supported node (TASKS.md A1).

        Args:
            profile: Sample profile
            scorer: The scorer to rank the nodes with. Default: the one the profile's
                depth chooses (``_scorer_for``)
            facts: ``profile_facts(profile)`` if the caller has it

        Returns:
            HaplogroupResult; NA when too few informative sites are observed or no node
            on the way up from the best one is supported
        """
        # Exhaustive search like Haplogrep3; every node, so that all ties are seen
        scorer = scorer or self._scorer_for(profile, facts)
        # The sample is asked about the tree's informative states once (TASKS.md R15):
        # the answers are the same whichever of the two scorers scores it. Where the
        # facts were read from the positions that differ alone, so are the answers (R20)
        answers = scorer.sample_answers(
            profile, variants_of(profile, facts), apart_of(profile, facts)
        )
        scores = scorer.ranked(profile, answers)
        if not scores:
            return _no_call(profile, "NO_MATCH")
        if self._scorer.informative_sites(profile, answers.states) < MIN_INFORMATIVE_SITES:
            return _no_call(profile, "TOO_FEW_SITES")
        if self._rooting is None:
            self._rooting = root_tree(self.phylotree, self._scorer.expected_states)
        result = self._place(profile, scores, self._rooting, scorer, facts)
        if self._rooting.root_assumed:
            return replace(result, warnings=[*result.warnings, ROOT_ASSUMED])
        return result

    def _place(
        self,
        profile: AlleleProfile,
        scores: Sequence[tuple[str, float]],
        rooting: Rooting,
        scorer: KulczynskiScorer,
        facts: ProfileFacts | None = None,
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
            reference=rooting.reference,
            private=partial(
                private_count, self.phylotree, profile=profile, carries=carries, facts=facts
            ),
            # Of the profile as scored, hotspots left out (TASKS.md A42)
            complete=profile_is_complete(profile, facts),
            differences=differences_from(profile, carries),
        )
        if placement.node is None:
            result = unplaced_result(profile, placement)
            return self._with_damage_hint(result, profile, placement, carries)
        scored = (scores, scorer)
        observed = (carries, weak)
        return self._placed(profile, scored, rooting, placement, placement.node, observed, facts)

    def _placed(
        self,
        profile: AlleleProfile,
        scored: tuple[Sequence[tuple[str, float]], KulczynskiScorer],
        rooting: Rooting,
        placement: Placement,
        node: PhyloNode,
        observed: tuple[Carries, Weak | None],
        facts: ProfileFacts | None = None,
    ) -> HaplogroupResult:
        """The result of a placement at ``node`` (``placement.node``): its score, from
        ``scored`` (every node's score and the scorer that gave them), and the evidence of
        its own branch and of its path."""
        carries, weak = observed
        scores, scorer = scored
        expected = self._scorer.expected_states
        # A node is scored once, so the first score under its name is its score
        if isinstance(scores, Ranking):
            score = scores.score_of(node.haplogroup)
        else:
            score = next((found for name, found in scores if name == node.haplogroup), None)
        if score is None:
            score = scorer.score(profile, node)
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
            facts,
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
