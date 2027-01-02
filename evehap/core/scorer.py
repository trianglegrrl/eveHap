"""The Kulczynski scorer, with mutation weights (phylogenetic weights) as in Haplogrep3.

- Each mutation has a weight based on rarity (common mutations = low weight, rare = high)
- The Kulczynski formula uses WEIGHTED sums, not raw counts
- This naturally prevents basal haplogroups from dominating
"""

import copy
import os
from collections.abc import Sequence
from typing import Any

from evehap.core import either, native_scorer
from evehap.core.backoff import tie_groups
from evehap.core.indel_events import deletion_run_lengths, event_parts, shared
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.polys import DELETED, Insertion, state_of
from evehap.core.profile import AlleleProfile
from evehap.core.ranking import Ranking
from evehap.core.shared_observations import Apart
from evehap.core.state_answers import (
    InformativeState,
    SampleAnswers,
    StateAnswers,
    StateTable,
    informative_sites,
    reference_evidence,
    sample_weights,
    state_answers,
    state_table,
    weight_sum,
)
from evehap.core.weights import (
    chosen_weights,
    load_mutation_weights,
    low_depth_weights_path,
)

#: A node's expected state as scored: position, state key, the insertion the key names
#: (None for any other key), the state's weight, and whether it is the first state of its
#: event. The states of an insertion or deletion of several bases share one event's weight
#: and are evaluated as one (``evehap.core.indel_events``, TASKS.md A34)
ScoredState = tuple[int, str, Insertion | None, float, bool]
#: A sample's variants, each with its weight in the sample: a deleted position's is its
#: share of the sample's deletion, an insertion state's its share of the sample's insertion
SampleVariants = dict[tuple[int, str], float]
#: ``precompute_sample_info``'s result: the sample's variants and their informative weight
SampleInfo = tuple[SampleVariants, float]
#: A node as ``score_all`` reads it: its name, its path length, and each of its scored states
#: as (the state's place among the sorted informative states, its weight, whether it is the
#: first state of its event), in scoring order
NodeTable = tuple[str, int, tuple[tuple[int, float, bool], ...]]
#: A node as it scored: its score, evaluated states, path length and name
NodeScore = tuple[float, int, int, str]

#: The engines that score every node and rank them (TASKS.md R12): the compiled one
#: (``evehap.core.native_scorer``, the Rust extension module) and the Python one it was
#: written from, which is the reference until the compiled one is proved and reviewed
#: (``docs/design/rust-core.md``, "Two implementations")
RUST = "rust"
PYTHON = "python"
ENGINES = (RUST, PYTHON)
#: Environment variable that selects the engine of the scorers made after it is set. An
#: internal switch for the tests and the proof, not an option of the command
ENGINE_ENV = "EVEHAP_SCORER"


def default_engine() -> str:
    """The engine a new scorer takes: ``$EVEHAP_SCORER``, else the compiled one. The
    variable set to nothing is the variable not set.

    Raises:
        ValueError: If the variable names something that is no engine
    """
    engine = os.environ.get(ENGINE_ENV) or RUST
    if engine not in ENGINES:
        raise ValueError(f"{ENGINE_ENV} must be {RUST} or {PYTHON}, not {engine!r}")
    return engine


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
    # The compiled scorer of a scorer's tables (TASKS.md R12): each scorer builds its own on
    # first use in each process, and it is never pickled (``__getstate__``)
    _native: Any = None
    # The nodes' names in the tables' order and each one's place there, for the compiled
    # engine's ranking (R21); built once, on first use
    _native_names: tuple[list[str], dict[str, int]] | None = None
    # Each informative state's weight, by place, and the sum of them all (R15); built once,
    # on first use
    _evidence_weights: tuple[tuple[float, ...], float] | None = None
    # What the informative states say whatever the sample (R15); built once, on first use
    _state_table: StateTable | None = None
    # The either states no sample answers for (A43); built once, on first use
    _unanswered: frozenset[tuple[int, str]] | None = None

    def __init__(
        self,
        phylotree: Phylotree,
        reference: str | None = None,
        weights_path: str | None = None,
        weights: dict[str, float] | None = None,
    ) -> None:
        """Initialize scorer with phylotree.

        Args:
            phylotree: Phylotree reference
            reference: Optional reference sequence (rCRS) for filling missing positions.
                      If provided, missing positions will be assumed to match reference.
            weights_path: Weights file to score with instead of the tree's own
                (``Phylotree.weights_path``). With neither, the weights a mitoLeaf tree
                derives from its own branch counts (``Phylotree.derived_weights``,
                TASKS.md A35); with none of the three every mutation weighs the same
                (A17).
            weights: A ready table of weights, as of a file already read and checked
                (TASKS.md H12): no file is read and no other weights score, at any depth.

        Raises:
            FileNotFoundError: If the weights file does not exist
        """
        self.phylotree = phylotree
        self.reference = reference
        self._cache: dict[str, set[tuple[int, str]]] = {}
        # The states that spell a node's sequence, where they are not its expected
        # states (``sequence_states``)
        self._sequence_cache: dict[str, frozenset[tuple[int, str]]] = {}
        # The same states sorted, for float sums (TASKS.md G13), with their insertions read
        # and weights looked up, built once per node: they depend only on the tree and the
        # weights, which the scorer keeps (F2)
        self._scored: dict[str, tuple[ScoredState, ...]] = {}
        # Each node's path length, for ordering ties (G15); built once, on first use
        self._path_lengths: dict[str, int] | None = None
        # The informative states as a set and sorted, published together in one
        # assignment, so a thread never sees one without the other
        self._informative: tuple[set[tuple[int, str]], tuple[InformativeState, ...]] | None = None
        # Every node but the root as score_all reads it (R5); built once, on first use
        self._node_tables: tuple[NodeTable, ...] | None = None
        #: Which engine scores every node and ranks them
        self.engine = default_engine()
        #: The weights; their file (None for a table given, which so has no low-depth
        #: stand-in, for derived weights and for none); whether they are the tree's derived
        #: ones, which apply only above a read-depth floor (``Classifier``, TASKS.md A35)
        chosen = chosen_weights(phylotree, weights_path, weights)
        self.weights, self.weights_path, self.weights_derived = chosen

    def unweighted(self) -> "KulczynskiScorer":
        """A scorer of the same tree in which every mutation weighs ``DEFAULT_WEIGHT``. It
        shares this one's replayed states (the same dictionaries, so neither replays a
        node the other has) and keeps its own weighted tables."""
        return self._weighing({}, None)

    def low_depth(self) -> "KulczynskiScorer | None":
        """The scorer of reads below the depth floor (``Classifier``), or None when this
        one scores them too: the unweighted one for weights derived from the tree (TASKS.md
        A35); one that read the stand-in of a bundled weights file that has one
        (``low_depth_weights_path``, A44)."""
        if self.weights_derived:
            return self.unweighted()
        path = low_depth_weights_path(self.weights_path) if self.weights_path else None
        return None if path is None else self._weighing(load_mutation_weights(path), path)

    def _weighing(self, weights: dict[str, float], path: str | None) -> "KulczynskiScorer":
        """A copy with ``weights``, read from ``path``, and its own weighted tables."""
        other = copy.copy(self)
        other.weights, other.weights_path, other.weights_derived = weights, path, False
        other._scored = {}
        other._evidence_weights = None
        other._node_tables = None
        other._native = None
        return other

    def __getstate__(self) -> dict[str, Any]:
        """The scorer without its compiled tables, which do not travel: a copy, a pickled
        one included (a worker's classifier, ``evehap.workers``), builds its own on first
        use (TASKS.md R12)."""
        return {**self.__dict__, "_native": None}

    def _get_mutation_weight(self, position: int, derived: str) -> float:
        """Get weight for a mutation.

        Looks up the mutation in format like "73G", "263G", etc.

        Args:
            position: Mutation position (1-based)
            derived: Derived allele

        Returns:
            Weight for the mutation, or DEFAULT_WEIGHT if not found.
        """
        # An either state weighs what the state it adds does; with two, their mean
        # (TASKS.md A43). Asked first: a derived table lists the symbol's own text too
        if derived in either.MEMBERS:
            added = [
                self._get_mutation_weight(position, state)
                for state in either.added_states(position, derived)
            ]
            return weight_sum(added) / len(added) if added else self.DEFAULT_WEIGHT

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
            self._replay(node)
        return self._cache[cache_key]

    def _replay(self, node: PhyloNode) -> None:
        """Keep the node's expected states and the states that spell its sequence, both
        from one replay of its path (TASKS.md R10)."""
        expected, spelled = self.phylotree.expected_and_sequence_mutations(node)
        self._cache[node.haplogroup] = {(m.position, m.state_key) for m in expected}
        # Most nodes spell their sequence as they key it (one tuple for both): only the
        # others' states are kept twice
        if spelled is not expected:
            self._sequence_cache[node.haplogroup] = frozenset(
                (m.position, m.state_key) for m in spelled
            )

    def _scored_states(self, node: PhyloNode) -> tuple[ScoredState, ...]:
        """``_get_expected_positions(node)`` sorted, each with its insertion and weight.
        Every float sum over states goes in this order: a set's order follows the
        per-process string hash seed, and a sum in that order can differ in its last bit
        from run to run (TASKS.md G13). Published in one assignment, so a thread sees the
        whole tuple or none."""
        name = node.haplogroup
        states = self._scored.get(name)
        if states is None:
            keys = sorted(self._get_expected_positions(node))
            # A node the reference sequence itself fits expects nothing, and is scored as
            # such on the reference evidence, whatever either states it has (A43)
            if all(either.is_open(pos, key) for pos, key in keys):
                keys = []
            unanswered = self._never_answered()
            if unanswered:
                keys = [state for state in keys if state not in unanswered]
            states = tuple(
                (
                    pos,
                    key,
                    _insertion(pos, key),
                    shared(self._get_mutation_weight(pos, key), part, whole),
                    first,
                )
                for (pos, key), (part, whole, first) in zip(keys, event_parts(keys), strict=True)
            )
            self._scored[name] = states
        return states

    def _never_answered(self) -> frozenset[tuple[int, str]]:
        """The either states no sample answers for, which are left out of every node's
        scored states: each contains the rCRS's base, and every state it adds is a hotspot
        poly of the tree, left out of every sample before it is classified (``16519Y``:
        TASKS.md A20, A43). Scored, each would be one more state a node that never counts."""
        if self._unanswered is None:
            hotspots = frozenset(self.phylotree.hotspot_polys)
            self._unanswered = frozenset(
                (pos, key)
                for pos, key in self._informative_states()
                if either.is_open(pos, key)
                and all(
                    state_of(pos, state).poly in hotspots for state in either.added_states(pos, key)
                )
            )
        return self._unanswered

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
            # The firm states, then the either states (``StateTable.firm``, TASKS.md A43)
            in_order = sorted(informative, key=lambda state: (either.is_either(state[1]), state))
            ordered = tuple((pos, key, _insertion(pos, key)) for pos, key in in_order)
            self._informative = (informative, ordered)
        return self._informative

    def precompute_sample_info(
        self, profile: AlleleProfile, variants: Sequence[tuple[int, str, str]] | None = None
    ) -> SampleInfo:
        """Pre-compute sample variants and weight once for all haplogroups.

        This is a MAJOR optimization - avoids iterating 15k+ observations
        for each of 6k+ haplogroups.

        A deletion of several bases is one variant: each of its positions weighs its
        share of the run of deleted positions it is in. So is the insertion at an anchor
        (``_add_insertion``; TASKS.md A34).

        Args:
            profile: Sample profile
            variants: ``profile.get_variants()`` if the caller has it: the observations
                are then not read again (TASKS.md R15)

        Returns:
            Tuple of (the sample's variants with their weights, weight_sample_all)
        """
        weight_sample_all = 0.0
        sample_variants: SampleVariants = {}
        informative = self._informative_states()
        # and the variants an either state explains (TASKS.md A43)
        added = self._states().added
        if variants is None:
            variants = profile.get_variants()
        runs = deletion_run_lengths(pos for pos, _, allele in variants if allele == DELETED)

        # In position order, not the adapter's: a float sum depends on its order (M5)
        for pos, _, allele in sorted(variants):
            mutation_weight = self._get_mutation_weight(pos, allele)
            if allele == DELETED:
                mutation_weight = shared(mutation_weight, 1, runs[pos])
            sample_variants[pos, allele] = mutation_weight
            # Only add to sample_weight if phylogenetically informative
            if (pos, allele) in informative or (pos, allele) in added:
                weight_sample_all += mutation_weight

        for anchor, carried in sorted(self._sample_insertions(profile).items()):
            weight_sample_all += self._add_insertion(sample_variants, profile, anchor, carried)

        return sample_variants, weight_sample_all

    def _add_insertion(
        self,
        sample_variants: SampleVariants,
        profile: AlleleProfile,
        anchor: int,
        carried: list[Insertion],
    ) -> float:
        """Add the informative insertion states the sample carries at ``anchor`` to
        ``sample_variants``, each with its bases' share of the sample's insertion there,
        and return the insertion's informative weight: the share of it those states
        cover, at the mean weight of the bases covered, as a node's insertion weighs the
        mean of its bases (455.1T at 6.9 and 455.2T at 10.0: 8.45 in both). States that
        name the same inserted base (``8289.1C`` and ``8289.1CCCCCTCTA``) cover it once,
        at the heavier state's weight."""
        whole = len(profile.inserted_bases(anchor) or "")
        covered: dict[int, float] = {}
        for insertion in carried:
            weight = self._get_mutation_weight(anchor, insertion.key)
            sample_variants[anchor, insertion.key] = shared(weight, len(insertion.bases), whole)
            for slot in range(insertion.index, insertion.index + len(insertion.bases)):
                covered[slot] = max(covered.get(slot, 0.0), weight)
        mean = sum(covered[slot] for slot in sorted(covered)) / len(covered)
        return shared(mean, len(covered), whole)

    def _sample_insertions(self, profile: AlleleProfile) -> dict[int, list[Insertion]]:
        """The informative tree insertions the sample carries, by anchor."""
        carried: dict[int, list[Insertion]] = {}
        if not profile.insertions:
            return carried
        for pos, _, insertion in self._ordered_informative():
            if insertion is not None and _has(profile, insertion) is True:
                carried.setdefault(pos, []).append(insertion)
        return carried

    def _carries(
        self, profile: AlleleProfile, pos: int, key: str, uses_reference: bool
    ) -> bool | None:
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
        insertion: Insertion | None,
        uses_reference: bool,
    ) -> bool | None:
        """``_carries`` with the key's insertion read (None for any other key)."""
        if insertion is not None:
            return _has(profile, insertion)
        if key in either.MEMBERS:
            shown = profile.called_allele(pos, self.reference if uses_reference else None)
            return either.carried(shown, pos, key)

        # VCF mode: a position not in the profile is the reference allele, unless the
        # input marked it unobserved (no-call, ambiguous or heteroplasmic site)
        called = profile.called_allele(pos, self.reference if uses_reference else None)
        if called is None or called == key:
            return None if called is None else True
        # a state written beside another at the position is carried too (TASKS.md B23)
        found = profile.observations.get(pos)
        return found is not None and key in found.other_states

    def expected_states(self, node: PhyloNode) -> set[tuple[int, str]]:
        """The node's expected (position, state key) pairs."""
        return self._get_expected_positions(node)

    def sequence_states(self, node: PhyloNode) -> set[tuple[int, str]]:
        """The node's (position, state key) pairs that spell its sequence
        (``Phylotree.sequence_mutations``), for comparing sequences, not for scoring."""
        expected = self._get_expected_positions(node)
        return set(self._sequence_cache.get(node.haplogroup, expected))

    def carries(self, profile: AlleleProfile, pos: int, key: str) -> bool | None:
        """Whether the profile carries a state; None if it does not show the position."""
        return self._carries(profile, pos, key, self._uses_reference(profile))

    def state_answers(self, profile: AlleleProfile, apart: Apart | None = None) -> StateAnswers:
        """The profile's answers for every informative state, in ``_ordered_informative``'s
        order, from one pass (``evehap.core.state_answers``, TASKS.md R15). They depend on
        the tree and the reference, not on the weights: the answers of a scorer and of its
        ``unweighted`` twin are the same. ``apart`` is where the profile is not its
        reader's shared observations (``profile_facts.apart_of``) if the caller has it:
        the answers are then read from those positions alone (R20)."""
        return state_answers(self._states(), profile, self._uses_reference(profile), apart)

    def _states(self) -> StateTable:
        """What the informative states say whatever the sample; built once."""
        if self._state_table is None:
            self._state_table = state_table(self._ordered_informative(), self.reference)
        return self._state_table

    def informative_sites(self, profile: AlleleProfile, answers: StateAnswers | None = None) -> int:
        """Number of positions where some node expects a state and the profile shows the
        position (for an insertion, shows whether there is one). ``answers`` is
        ``state_answers(profile)`` if the caller has it."""
        return informative_sites(self._states(), answers or self.state_answers(profile))

    def _uses_reference(self, profile: AlleleProfile) -> bool:
        """True if positions the profile does not list are read as the reference."""
        return profile.assumes_full_coverage and self.reference is not None

    def _reference_evidence(
        self, profile: AlleleProfile, answers: StateAnswers | None = None
    ) -> tuple[float, int]:
        """Weight of the tree's informative states the profile shows in the reference state,
        as a fraction of those it covers, and the number it covers. ``answers`` is
        ``state_answers(profile)`` if the caller has it, so no state is asked about twice.

        This is what a haplogroup that expects nothing (rCRS) is scored on: each covered
        informative state is a place where the sample could have contradicted it. Like
        any other node it is scored only where the sample was observed; how little was
        observed is left to the evidence floor, the back-off and the coverage-adjusted
        confidence (TASKS.md A1), as for every node.
        """
        firm = self._states().firm
        if self._evidence_weights is None:
            states = self._ordered_informative()[:firm]
            weights = tuple(self._get_mutation_weight(pos, key) for pos, key, _ in states)
            self._evidence_weights = (weights, weight_sum(weights))
        weights, whole = self._evidence_weights
        answers = answers or self.state_answers(profile)
        if firm != len(answers.carried):
            # The firm states only: an either state is no place where the reference's own
            # haplogroup could have been contradicted (TASKS.md A43)
            answers = StateAnswers(answers.carried[:firm], answers.shows_reference[:firm])
        return reference_evidence(weights, whole, answers)

    def _expected_weights(
        self, profile: AlleleProfile, expected: Sequence[ScoredState]
    ) -> tuple[float, float, int]:
        """Weights of the expected mutations the profile covers, and of those it carries.

        Returns:
            (weight_expected, weight_found, number of expected states the profile
            evaluated, an insertion or deletion of several bases counting as one)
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
        counted = False  # whether the event the state belongs to is already evaluated
        for pos, key, insertion, mutation_weight, first in expected:
            if first:
                counted = False
            carried = self._carries_state(profile, pos, key, insertion, uses_reference)
            if carried is None:
                continue
            if not counted:
                evaluated += 1
                counted = True
            weight_expected += mutation_weight
            if carried:
                weight_found += mutation_weight

        return weight_expected, weight_found, evaluated

    def score(
        self,
        profile: AlleleProfile,
        haplogroup: PhyloNode,
        sample_info: SampleInfo | None = None,
    ) -> float:
        """Kulczynski score for a haplogroup (see ``score_with_evidence``)."""
        return self.score_with_evidence(profile, haplogroup, sample_info)[0]

    def score_with_evidence(
        self,
        profile: AlleleProfile,
        haplogroup: PhyloNode,
        sample_info: SampleInfo | None = None,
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
        self, expected: tuple[ScoredState, ...], sample_variants: SampleVariants
    ) -> float:
        """Weight of the sample's variants the node expects: the part of the sample weight
        (what fraction of the sample's variants are explained) it explains. Each variant
        at its weight in the sample, which is the node's unless it is part of an insertion
        or deletion of several bases."""
        weight_found_sample = 0.0
        for pos, derived, _, _, _ in expected:
            in_sample = sample_variants.get((pos, derived))
            if in_sample is None and derived in either.MEMBERS:
                in_sample = _explained_weight(sample_variants, pos, derived)
            if in_sample is not None:
                weight_found_sample += in_sample
        return weight_found_sample

    def _haplogroup_weight(
        self, profile: AlleleProfile, expected: tuple[ScoredState, ...]
    ) -> tuple[float | None, int]:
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

    def _tables(self) -> tuple[NodeTable, ...]:
        """Every node but the root as ``score_all`` reads it, in the tree's order. They
        depend only on the tree and the weights. Published whole in one assignment."""
        if self._node_tables is None:
            place = self._states().places
            lengths = self._node_path_lengths()
            self._node_tables = tuple(
                (
                    name,
                    lengths[name],
                    tuple(
                        (place[pos, key], w, first)
                        for pos, key, _, w, first in self._scored_states(node)
                    ),
                )
                for name, node in self.phylotree.nodes.items()
                if name != "root"
            )
        return self._node_tables

    def _table_score(
        self,
        profile: AlleleProfile,
        states: tuple[tuple[int, float, bool], ...],
        answers: SampleAnswers,
    ) -> tuple[float, int]:
        """``score_with_evidence`` for one node, from the sample's answers for every
        informative state. Each sum adds the node's weights in ``_scored_states``'s
        order, as ``_expected_weights`` and ``_found_sample_weight`` do, so the score is
        the same to the last bit (TASKS.md G13, R5)."""
        if states:
            carried = answers.states.carried
            weight_expected = weight_found = 0.0
            evaluated = 0
            counted = False
            for place, weight, first in states:
                if first:
                    counted = False
                carries = carried[place]
                if carries is None:
                    continue
                if not counted:
                    evaluated += 1
                    counted = True
                weight_expected += weight
                if carries:
                    weight_found += weight
            if weight_expected == 0:
                return 0.0, evaluated
            haplogroup_weight = weight_found / weight_expected
        else:
            haplogroup_weight, evaluated = self._reference_evidence(profile, answers.states)
            if haplogroup_weight == 0:
                return 0.0, evaluated
        if answers.weight > 0:
            in_sample = answers.in_sample
            weight_found_sample = 0.0
            for place, _, _ in states:
                sample_weight_of = in_sample[place]
                if sample_weight_of is not None:
                    weight_found_sample += sample_weight_of
            sample_weight = weight_found_sample / answers.weight
        else:
            sample_weight = haplogroup_weight
        return max(0.0, min(1.0, 0.5 * (haplogroup_weight + sample_weight))), evaluated

    def sample_answers(
        self,
        profile: AlleleProfile,
        variants: Sequence[tuple[int, str, str]] | None = None,
        apart: Apart | None = None,
    ) -> SampleAnswers:
        """The sample as this scorer reads it: its answers for every informative state, in
        ``_ordered_informative``'s order (``state_answers``), each state's weight in the
        sample, and the sample's whole weight. ``variants`` is ``profile.get_variants()``
        and ``apart`` is ``profile_facts.apart_of(profile, facts)`` if the caller has
        them."""
        sample_variants, weight_sample_all = self.precompute_sample_info(profile, variants)
        in_sample = sample_weights(self._states(), sample_variants)
        return SampleAnswers(self.state_answers(profile, apart), in_sample, weight_sample_all)

    def _all_node_scores(
        self, profile: AlleleProfile, answers: SampleAnswers | None = None
    ) -> list[NodeScore]:
        """(score, evaluated states, path length, name) for every node but the root, in
        the tree's order, by the Python engine. Each score is ``score_with_evidence``'s,
        worked from one pass over the informative states (``state_answers``) and not from
        a pass per node (TASKS.md R5)."""
        answers = answers or self.sample_answers(profile)
        return [
            (*self._table_score(profile, states, answers), path_length, hg_name)
            for hg_name, path_length, states in self._tables()
        ]

    def _node_scores(
        self, profile: AlleleProfile, answers: SampleAnswers | None = None
    ) -> list[NodeScore]:
        """``_all_node_scores`` for the nodes that score."""
        return [entry for entry in self._all_node_scores(profile, answers) if entry[0] > 0]

    def _native_scores(
        self, profile: AlleleProfile, answers: SampleAnswers | None = None
    ) -> native_scorer.NativeScores:
        """Every node's score and evaluated count and the scoring nodes ranked, by the
        compiled engine: one call a sample, none a node (TASKS.md R12). The sample's
        preparation, and the evidence that scores a node expecting nothing
        (``_reference_evidence``), are worked here and passed in."""
        native = self._native
        if native is None:
            native = native_scorer.build(self._tables(), len(self._ordered_informative()))
            self._native = native
        answers = answers or self.sample_answers(profile)
        reference = None
        if native.expects_nothing:
            reference = self._reference_evidence(profile, answers.states)
        scores, evaluated, order, groups = native.score(
            answers.states.carried, answers.in_sample, answers.weight, reference
        )
        if self._native_names is None:
            names = [name for name, _, _ in self._tables()]
            self._native_names = (names, {name: at for at, name in enumerate(names)})
        ranked = Ranking(self._native_names[0], scores, order, groups, self._native_names[1])
        return native_scorer.NativeScores(ranked, scores, evaluated, order, groups)

    def _ranked(
        self, profile: AlleleProfile, answers: SampleAnswers | None = None
    ) -> Sequence[tuple[str, float]]:
        """Every node that scores as (haplogroup, score), best first: from the compiled
        engine a ``Ranking``, which makes a pair when it is read (TASKS.md R21); from the
        Python engine a list."""
        if self.engine == RUST:
            return self._native_scores(profile, answers).ranked
        ranked = rank_scored(self._node_scores(profile, answers))
        return [(hg, score) for _, (score, _, _, hg) in ranked]

    def ranked(
        self, profile: AlleleProfile, answers: SampleAnswers | None = None
    ) -> Sequence[tuple[str, float]]:
        """``score_all`` of every node, for a reader that does not go through all of it
        (``Classifier``): the same pairs in the same order, not always in a list.

        Args:
            profile: Sample profile
            answers: ``sample_answers(profile)`` if the caller has them
        """
        return self._ranked(profile, answers)

    def score_all(
        self, profile: AlleleProfile, top_n: int = 10, answers: SampleAnswers | None = None
    ) -> list[tuple[str, float]]:
        """Score every haplogroup, as Haplogrep3 does, and return the top N.

        Scores tied within the back-off's tolerance (one tie group) go to the node with
        more evaluated evidence, then to the ancestor, then by name, not to float noise
        (TASKS.md A22, G15); each keeps its own score.

        Args:
            profile: Sample profile
            top_n: Number of top results to return
            answers: ``sample_answers(profile)`` if the caller has them

        Returns:
            List of (haplogroup, score) tuples sorted by score descending
        """
        return list(self._ranked(profile, answers)[:top_n])

    def _node_path_lengths(self) -> dict[str, int]:
        """Each node's ``_path_length``, by name: it depends only on the tree. Published
        whole in one assignment, so a thread sees every length or builds them itself."""
        if self._path_lengths is None:
            self._path_lengths = {
                name: _path_length(node) for name, node in self.phylotree.nodes.items()
            }
        return self._path_lengths


def rank_scored(scored: list[NodeScore]) -> list[tuple[int, NodeScore]]:
    """The nodes that scored in ``score_all``'s order, each with its tie group
    (``tie_groups``): by group, then more evaluated states, then the shorter path, then
    name. The Python engine's ranking."""
    by_score = sorted(scored, key=lambda entry: -entry[0])
    groups = tie_groups([entry[0] for entry in by_score])
    return sorted(
        zip(groups, by_score, strict=True),
        key=lambda item: (item[0], -item[1][1], item[1][2], item[1][3]),
    )


def _explained_weight(sample_variants: SampleVariants, pos: int, key: str) -> float | None:
    """The weight in the sample of the variant the either state ``key`` explains at
    ``pos``; None if the sample has none (a sample has one state at a position)."""
    for state in either.added_states(pos, key):
        in_sample = sample_variants.get((pos, state))
        if in_sample is not None:
            return in_sample
    return None


def _insertion(pos: int, key: str) -> Insertion | None:
    """The insertion a state key names, None for a base or deletion key."""
    state = state_of(pos, key)
    return state if isinstance(state, Insertion) else None


def _has(profile: AlleleProfile, insertion: Insertion) -> bool | None:
    """Whether the profile carries the insertion; None if it cannot show it."""
    return profile.has_insertion(insertion.position, insertion.index, insertion.bases)


def _path_length(node: PhyloNode) -> int:
    """Number of nodes from the root down to ``node``."""
    length = 0
    current: PhyloNode | None = node
    while current is not None:
        length += 1
        current = current.parent
    return length
