"""The Kulczynski scorer, with mutation weights (phylogenetic weights) as in Haplogrep3.

- Each mutation has a weight based on rarity (common mutations = low weight, rare = high)
- The Kulczynski formula uses WEIGHTED sums, not raw counts
- This naturally prevents basal haplogroups from dominating
"""

from collections.abc import Sequence
from typing import Optional

from evehap.core.backoff import tie_groups
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.polys import Insertion, state_of
from evehap.core.profile import AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.weights import load_mutation_weights

#: A node's expected state as scored: position, state key, the insertion the key names
#: (None for any other key), and the state's weight
ScoredState = tuple[int, str, Optional[Insertion], float]
#: An informative state: position, state key, and the insertion the key names or None
InformativeState = tuple[int, str, Optional[Insertion]]


class KulczynskiScorer:
    """Calculate Kulczynski similarity scores using weighted mutations.

    The Kulczynski measure (as implemented in Haplogrep3) is:
        score = 0.5 * (HaplogroupWeight + SampleWeight)

    Where:
        HaplogroupWeight = WeightFoundPolys / WeightExpectedPolys
        SampleWeight = WeightFoundPolys / WeightSamplePolys

    Each mutation has a phylogenetic weight:
        - Common/hotspot mutations have LOW weights (~1.0-2.0)
        - Rare/informative mutations have HIGH weights (~8.0-10.0)

    This naturally prevents basal haplogroups from dominating, as they
    typically have common mutations with low weights.
    """

    # Weight of a mutation the weights file does not list: inside the 1-10 range of
    # Haplogrep's weights files (weights-rcrs.txt, weights-rsrs.txt). Chosen with the first
    # classifier (9eb8e99), not tuned. See TASKS.md I5
    DEFAULT_WEIGHT = 5.0

    def __init__(
        self,
        phylotree: Phylotree,
        reference: Optional[str] = None,
        weights_path: Optional[str] = None,
    ) -> None:
        """Initialize scorer with phylotree.

        Args:
            phylotree: Phylotree reference
            reference: Optional reference sequence (rCRS) for filling missing positions.
                      If provided, missing positions will be assumed to match reference.
            weights_path: Weights file to score with instead of the tree's own
                (``Phylotree.weights_path``). With neither, every mutation weighs the
                same (TASKS.md A17).

        Raises:
            FileNotFoundError: If the weights file does not exist
        """
        self.phylotree = phylotree
        self.reference = reference
        self._cache: dict[str, set[tuple[int, str]]] = {}
        # The same states sorted, for float sums (TASKS.md G13), with their insertions read
        # and weights looked up, built once per node: they depend only on the tree and the
        # weights, which the scorer keeps (F2)
        self._scored: dict[str, tuple[ScoredState, ...]] = {}
        # Each node's path length, for ordering ties (G15); built once, on first use
        self._path_lengths: Optional[dict[str, int]] = None
        # The informative states as a set and sorted, published together in one
        # assignment, so a thread never sees one without the other
        self._informative: Optional[tuple[set[tuple[int, str]], tuple[InformativeState, ...]]] = (
            None
        )
        if weights_path is None:
            weights_path = phylotree.weights_path
        self.weights = {} if weights_path is None else load_mutation_weights(weights_path)

    def _get_mutation_weight(self, position: int, derived: str) -> float:
        """Get weight for a mutation.

        Looks up the mutation in format like "73G", "263G", etc.

        Args:
            position: Mutation position (1-based)
            derived: Derived allele

        Returns:
            Weight for the mutation, or DEFAULT_WEIGHT if not found.
        """
        # Standard format: position + derived allele
        mutation_str = f"{position}{derived}"
        if mutation_str in self.weights:
            return self.weights[mutation_str]

        # Some weights file entries have format like "8281-8289d" for deletions
        # For deletions (derived="-"), check for deletion range format
        if derived == "-":
            # Try single position deletion
            del_str = f"{position}d"
            if del_str in self.weights:
                return self.weights[del_str]

        return self.DEFAULT_WEIGHT

    def _get_expected_positions(self, node: PhyloNode) -> set[tuple[int, str]]:
        """Get all expected (position, state) pairs for a haplogroup.

        The states come from replaying the node's path (``Phylotree.expected_mutations``),
        so a mutation undone by a back mutation is not expected.

        Args:
            node: Haplogroup node

        Returns:
            Set of (position, state_key) tuples
        """
        cache_key = node.haplogroup
        if cache_key not in self._cache:
            mutations = self.phylotree.expected_mutations(node)
            self._cache[cache_key] = {(m.position, m.state_key) for m in mutations}
        return self._cache[cache_key]

    def _scored_states(self, node: PhyloNode) -> tuple[ScoredState, ...]:
        """``_get_expected_positions(node)`` sorted, each with its insertion and weight.
        Every float sum over states goes in this order: a set's order follows the
        per-process string hash seed, and a sum in that order can differ in its last bit
        from run to run (TASKS.md G13). Published in one assignment, so a thread sees the
        whole tuple or none."""
        name = node.haplogroup
        states = self._scored.get(name)
        if states is None:
            states = tuple(
                (pos, key, _insertion(pos, key), self._get_mutation_weight(pos, key))
                for pos, key in sorted(self._get_expected_positions(node))
            )
            self._scored[name] = states
        return states

    def _informative_states(self) -> set[tuple[int, str]]:
        """(position, state) pairs that some haplogroup expects.

        A sample variant counts towards the sample's weight only if it is one of these.
        They come from the nodes' replayed expected states, so an RSRS root state that
        differs from rCRS is informative.
        """
        return self._informative_pair()[0]

    def _ordered_informative(self) -> tuple[InformativeState, ...]:
        """``_informative_states()`` sorted, for sums (see ``_scored_states``), each with
        the insertion its key names."""
        return self._informative_pair()[1]

    def _informative_pair(
        self,
    ) -> tuple[set[tuple[int, str]], tuple[InformativeState, ...]]:
        """The informative states and the same sorted with their insertions, built once."""
        if self._informative is None:
            informative: set[tuple[int, str]] = set()
            for node in self.phylotree.nodes.values():
                informative |= self._get_expected_positions(node)
            ordered = tuple((pos, key, _insertion(pos, key)) for pos, key in sorted(informative))
            self._informative = (informative, ordered)
        return self._informative

    def precompute_sample_info(self, profile: AlleleProfile) -> tuple[set[tuple[int, str]], float]:
        """Pre-compute sample variants and weight once for all haplogroups.

        This is a MAJOR optimization - avoids iterating 15k+ observations
        for each of 6k+ haplogroups.

        Args:
            profile: Sample profile

        Returns:
            Tuple of (sample_variants set, weight_sample_all)
        """
        weight_sample_all = 0.0
        sample_variants: set[tuple[int, str]] = set()
        informative = self._informative_states()

        # In position order, not the adapter's: a float sum depends on its order (M5)
        for pos, obs in sorted(profile.observations.items()):
            if obs.is_variant:
                sample_variants.add((pos, obs.major_allele))
                # Only add to sample_weight if phylogenetically informative
                if (pos, obs.major_allele) in informative:
                    mutation_weight = self._get_mutation_weight(pos, obs.major_allele)
                    weight_sample_all += mutation_weight

        for item in sorted(self._sample_insertions(profile)):
            sample_variants.add(item)
            weight_sample_all += self._get_mutation_weight(*item)

        return sample_variants, weight_sample_all

    def _sample_insertions(self, profile: AlleleProfile) -> set[tuple[int, str]]:
        """(anchor, insertion key) for each informative tree insertion the sample carries."""
        carried: set[tuple[int, str]] = set()
        if not profile.insertions:
            return carried
        for pos, key, insertion in self._ordered_informative():
            if insertion is not None and _has(profile, insertion) is True:
                carried.add((pos, key))
        return carried

    def _carries(
        self, profile: AlleleProfile, pos: int, key: str, uses_reference: bool
    ) -> Optional[bool]:
        """Whether the profile carries the expected state; None if it cannot tell.

        An insertion key (``.1A``) is checked against the profile's insertions, and
        is None for input that cannot show insertions (TASKS.md A10).
        """
        return self._carries_state(profile, pos, key, _insertion(pos, key), uses_reference)

    def _carries_state(
        self,
        profile: AlleleProfile,
        pos: int,
        key: str,
        insertion: Optional[Insertion],
        uses_reference: bool,
    ) -> Optional[bool]:
        """``_carries`` with the key's insertion read (None for any other key)."""
        if insertion is not None:
            return _has(profile, insertion)

        # VCF mode: a position not in the profile is the reference allele, unless the
        # input marked it unobserved (no-call, ambiguous or heteroplasmic site)
        called = profile.called_allele(pos, self.reference if uses_reference else None)
        return None if called is None else called == key

    def expected_states(self, node: PhyloNode) -> set[tuple[int, str]]:
        """The node's expected (position, state key) pairs."""
        return self._get_expected_positions(node)

    def sequence_states(self, node: PhyloNode) -> set[tuple[int, str]]:
        """The node's (position, state key) pairs that spell its sequence
        (``Phylotree.sequence_mutations``), for comparing sequences, not for scoring."""
        return {(m.position, m.state_key) for m in self.phylotree.sequence_mutations(node)}

    def carries(self, profile: AlleleProfile, pos: int, key: str) -> Optional[bool]:
        """Whether the profile carries a state; None if it does not show the position."""
        return self._carries(profile, pos, key, self._uses_reference(profile))

    def informative_sites(self, profile: AlleleProfile) -> int:
        """Number of positions where some node expects a state and the profile shows the
        position (for an insertion, shows whether there is one)."""
        uses_reference = self._uses_reference(profile)
        return len(
            {
                pos
                for pos, key, insertion in self._ordered_informative()
                if self._carries_state(profile, pos, key, insertion, uses_reference) is not None
            }
        )

    def _uses_reference(self, profile: AlleleProfile) -> bool:
        """True if positions the profile does not list are read as the reference."""
        return profile.assumes_full_coverage and self.reference is not None

    def _reference_evidence(self, profile: AlleleProfile) -> tuple[float, int]:
        """Weight of the tree's informative states the profile shows in the reference state,
        as a fraction of those it covers, and the number it covers.

        This is what a haplogroup that expects nothing (rCRS) is scored on: each covered
        informative state is a place where the sample could have contradicted it. Like
        any other node it is scored only where the sample was observed; how little was
        observed is left to the evidence floor, the back-off and the coverage-adjusted
        confidence (TASKS.md A1), as for every node.
        """
        uses_reference = self._uses_reference(profile)
        total = 0.0
        seen = 0.0
        covered = 0
        for pos, key, insertion in self._ordered_informative():
            if self._carries_state(profile, pos, key, insertion, uses_reference) is None:
                continue
            weight = self._get_mutation_weight(pos, key)
            total += weight
            covered += 1
            if insertion is not None:
                shows_reference = profile.inserted_bases(pos) == ""
            else:
                shows_reference = self._shows_reference(profile, pos, uses_reference)
            if shows_reference:
                seen += weight
        return (seen / total if total else 0.0), covered

    @staticmethod
    def _shows_reference(profile: AlleleProfile, pos: int, uses_reference: bool) -> bool:
        """True if the position is observed, or assumed, in its rCRS state.

        Compared with rCRS itself, not the observation's ``ref_allele``: an adapter that
        does not know the reference base may not have set it.
        """
        rcrs = rcrs_sequence()
        return profile.called_allele(pos, rcrs if uses_reference else None) == rcrs[pos - 1]

    def _expected_weights(
        self, profile: AlleleProfile, expected: Sequence[ScoredState]
    ) -> tuple[float, float, int]:
        """Weights of the expected mutations the profile covers, and of those it carries.

        Returns:
            (weight_expected, weight_found, number of expected states the profile evaluated)
        """
        # For VCF data (assumes_full_coverage), positions not in observations are reference
        uses_reference = (
            hasattr(profile, "assumes_full_coverage")
            and profile.assumes_full_coverage
            and self.reference is not None
        )

        weight_expected = 0.0  # Sum of weights for expected mutations in covered range
        weight_found = 0.0  # Sum of weights for found mutations
        evaluated = 0
        for pos, key, insertion, mutation_weight in expected:
            carried = self._carries_state(profile, pos, key, insertion, uses_reference)
            if carried is None:
                continue
            evaluated += 1
            weight_expected += mutation_weight
            if carried:
                weight_found += mutation_weight

        return weight_expected, weight_found, evaluated

    def score(
        self,
        profile: AlleleProfile,
        haplogroup: PhyloNode,
        sample_info: Optional[tuple[set[tuple[int, str]], float]] = None,
    ) -> float:
        """Kulczynski score for a haplogroup (see ``score_with_evidence``)."""
        return self.score_with_evidence(profile, haplogroup, sample_info)[0]

    def score_with_evidence(
        self,
        profile: AlleleProfile,
        haplogroup: PhyloNode,
        sample_info: Optional[tuple[set[tuple[int, str]], float]] = None,
    ) -> tuple[float, int]:
        """Calculate Kulczynski score for a haplogroup using weighted mutations.

        Implements Haplogrep3's Kulczynski formula:
            score = 0.5 * (HaplogroupWeight + SampleWeight)

        Where:
            HaplogroupWeight = WeightFoundPolys / WeightExpectedPolys
            SampleWeight = WeightFoundPolys / WeightSamplePolys

        Args:
            profile: Sample profile
            haplogroup: Haplogroup node to score
            sample_info: Pre-computed (sample_variants, weight_sample_all) for efficiency

        Returns:
            (score between 0.0 (no match) and 1.0 (perfect match), number of the node's
            expected states the profile evaluated)
        """
        expected = self._scored_states(haplogroup)

        # Use pre-computed sample info if provided (major optimization)
        if sample_info is not None:
            sample_variants, weight_sample_all = sample_info
        else:
            # Fallback: compute here (slower for batch scoring)
            sample_variants, weight_sample_all = self.precompute_sample_info(profile)

        haplogroup_weight, evaluated = self._haplogroup_weight(profile, expected)
        if haplogroup_weight is None:
            return 0.0, evaluated

        if weight_sample_all > 0:
            sample_weight = self._found_sample_weight(expected, sample_variants) / weight_sample_all
        else:
            # No variants = reference sequence = sample_weight based on haplogroup coverage
            sample_weight = haplogroup_weight
        # One formula whatever the input: both terms are taken over observed states only,
        # so a VCF and a FASTA of one sample score alike (TASKS.md A17)
        score = 0.5 * (haplogroup_weight + sample_weight)
        # No depth bonus: a node outranks its ancestor only on evaluated states, and
        # equal scores are ordered in score_all (TASKS.md A22)
        return max(0.0, min(1.0, score)), evaluated

    def _found_sample_weight(
        self, expected: tuple[ScoredState, ...], sample_variants: set[tuple[int, str]]
    ) -> float:
        """Weight of the sample's variants the node expects: the part of the sample weight
        (what fraction of the sample's variants are explained) it explains."""
        weight_found_sample = 0.0
        for pos, derived, _, mutation_weight in expected:
            if (pos, derived) in sample_variants:
                weight_found_sample += mutation_weight
        return weight_found_sample

    def _haplogroup_weight(
        self, profile: AlleleProfile, expected: tuple[ScoredState, ...]
    ) -> tuple[Optional[float], int]:
        """The share of the node's expected weight the profile carries, and the expected
        states evaluated. None, which scores 0, if none of that weight was evaluated, or,
        for a node with nothing expected, if there is no reference evidence."""
        if expected:
            weight_expected, weight_found, evaluated = self._expected_weights(profile, expected)
            if weight_expected == 0:
                return None, evaluated
            # Haplogrep3 Kulczynski formula
            return weight_found / weight_expected, evaluated
        # Nothing expected (rCRS itself): the evidence is the covered informative
        # positions seen in the reference state; none of them is no evidence (A11)
        evidence, evaluated = self._reference_evidence(profile)
        return (None if evidence == 0 else evidence), evaluated

    def score_all(self, profile: AlleleProfile, top_n: int = 10) -> list[tuple[str, float]]:
        """Score every haplogroup, as Haplogrep3 does, and return the top N.

        Args:
            profile: Sample profile
            top_n: Number of top results to return

        Returns:
            List of (haplogroup, score) tuples sorted by score descending
        """
        # Pre-compute sample info ONCE (major optimization)
        sample_info = self.precompute_sample_info(profile)
        path_lengths = self._node_path_lengths()

        # (score, evaluated states, path length, name) for every node that scores
        scored: list[tuple[float, int, int, str]] = []
        for hg_name, node in self.phylotree.nodes.items():
            if hg_name == "root":
                continue
            score, evaluated = self.score_with_evidence(profile, node, sample_info=sample_info)
            if score > 0:
                scored.append((score, evaluated, path_lengths[hg_name], hg_name))

        # Scores tied within the back-off's tolerance (one tie group) go to the node with
        # more evaluated evidence, then to the ancestor, then by name, not to float noise
        # (TASKS.md A22, G15); each keeps its own score
        scored.sort(key=lambda entry: -entry[0])
        groups = tie_groups([entry[0] for entry in scored])
        ranked = sorted(
            zip(groups, scored, strict=True),
            key=lambda item: (item[0], -item[1][1], item[1][2], item[1][3]),
        )
        return [(hg, score) for _, (score, _, _, hg) in ranked[:top_n]]

    def _node_path_lengths(self) -> dict[str, int]:
        """Each node's ``_path_length``, by name: it depends only on the tree. Published
        whole in one assignment, so a thread sees every length or builds them itself."""
        if self._path_lengths is None:
            self._path_lengths = {
                name: _path_length(node) for name, node in self.phylotree.nodes.items()
            }
        return self._path_lengths


def _insertion(pos: int, key: str) -> Optional[Insertion]:
    """The insertion a state key names, None for a base or deletion key."""
    state = state_of(pos, key)
    return state if isinstance(state, Insertion) else None


def _has(profile: AlleleProfile, insertion: Insertion) -> Optional[bool]:
    """Whether the profile carries the insertion; None if it cannot show it."""
    return profile.has_insertion(insertion.position, insertion.index, insertion.bases)


def _path_length(node: PhyloNode) -> int:
    """Number of nodes from the root down to ``node``."""
    length = 0
    current: Optional[PhyloNode] = node
    while current is not None:
        length += 1
        current = current.parent
    return length
