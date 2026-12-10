"""Tests for evehap.core.classifier module."""

from pathlib import Path

import pytest

from evehap.core.backoff import TIE_TOLERANCE
from evehap.core.classifier import Classifier, KulczynskiScorer
from evehap.core.phylotree import Mutation, PhyloNode, Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.output.result import HaplogroupResult


class TestKulczynskiScorer:
    """Tests for Kulczynski similarity scoring."""

    @pytest.fixture
    def simple_tree(self) -> Phylotree:
        """Create a simple phylotree for testing."""
        tree = Phylotree()

        # Create root
        root = PhyloNode(haplogroup="root")
        tree.root = root
        tree.nodes["root"] = root

        # Create L (African)
        L = PhyloNode(
            haplogroup="L",
            parent=root,
            defining_mutations=[Mutation(position=73, ancestral="A", derived="G")],
        )
        root.children.append(L)
        tree.nodes["L"] = L

        # Create N (non-African)
        N = PhyloNode(
            haplogroup="N",
            parent=root,
            defining_mutations=[
                Mutation(position=73, ancestral="A", derived="G"),
                Mutation(position=263, ancestral="A", derived="G"),
            ],
        )
        root.children.append(N)
        tree.nodes["N"] = N

        # Create H (European)
        H = PhyloNode(
            haplogroup="H",
            parent=N,
            defining_mutations=[
                Mutation(position=750, ancestral="A", derived="G"),
            ],
        )
        N.children.append(H)
        tree.nodes["H"] = H

        return tree

    def test_scorer_init(self, simple_tree: Phylotree) -> None:
        """Test scorer initialization."""
        scorer = KulczynskiScorer(simple_tree)
        assert scorer.phylotree is simple_tree

    def test_score_perfect_match(self, simple_tree: Phylotree) -> None:
        """Test scoring when profile perfectly matches haplogroup."""
        # Create profile with all H-defining mutations
        profile = AlleleProfile(sample_id="test", source_format="test")
        profile.add_observation(
            AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}, source="test")
        )
        profile.add_observation(
            AlleleObservation(position=263, ref_allele="A", alleles={"G": 1.0}, source="test")
        )
        profile.add_observation(
            AlleleObservation(position=750, ref_allele="A", alleles={"G": 1.0}, source="test")
        )

        scorer = KulczynskiScorer(simple_tree)
        h_node = simple_tree.get_haplogroup("H")
        score = scorer.score(profile, h_node)

        # Should be high score (close to 1.0)
        assert score > 0.8

    def test_score_no_match(self, simple_tree: Phylotree) -> None:
        """Test scoring when profile doesn't match haplogroup."""
        # Create profile with reference alleles (no mutations)
        profile = AlleleProfile(sample_id="test", source_format="test")
        profile.add_observation(
            AlleleObservation(position=73, ref_allele="A", alleles={"A": 1.0}, source="test")
        )
        profile.add_observation(
            AlleleObservation(position=263, ref_allele="A", alleles={"A": 1.0}, source="test")
        )
        profile.add_observation(
            AlleleObservation(position=750, ref_allele="A", alleles={"A": 1.0}, source="test")
        )

        scorer = KulczynskiScorer(simple_tree)
        h_node = simple_tree.get_haplogroup("H")
        score = scorer.score(profile, h_node)

        # Should be low score
        assert score < 0.3

    def test_score_partial_match(self, simple_tree: Phylotree) -> None:
        """Test scoring when profile partially matches haplogroup."""
        # Create profile with some H mutations but not all
        profile = AlleleProfile(sample_id="test", source_format="test")
        profile.add_observation(
            AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}, source="test")
        )
        profile.add_observation(
            AlleleObservation(
                position=263, ref_allele="A", alleles={"A": 1.0}, source="test"  # Missing
            )
        )
        profile.add_observation(
            AlleleObservation(position=750, ref_allele="A", alleles={"G": 1.0}, source="test")
        )

        scorer = KulczynskiScorer(simple_tree)
        h_node = simple_tree.get_haplogroup("H")
        score = scorer.score(profile, h_node)

        # Should be medium score
        assert 0.3 < score < 0.9

    def test_score_all(self, simple_tree: Phylotree) -> None:
        """Test scoring all haplogroups."""
        profile = AlleleProfile(sample_id="test", source_format="test")
        profile.add_observation(
            AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}, source="test")
        )
        profile.add_observation(
            AlleleObservation(position=263, ref_allele="A", alleles={"G": 1.0}, source="test")
        )
        profile.add_observation(
            AlleleObservation(position=750, ref_allele="A", alleles={"G": 1.0}, source="test")
        )

        scorer = KulczynskiScorer(simple_tree)
        results = scorer.score_all(profile, top_n=3)

        assert len(results) > 0
        assert isinstance(results, list)
        assert all(isinstance(r, tuple) and len(r) == 2 for r in results)
        # Best first: no score is above the one before it by more than TIE_TOLERANCE, since
        # scores tied within it are ordered by evidence, path length and name (TASKS.md G15)
        scores = [r[1] for r in results]
        assert all(b - a <= TIE_TOLERANCE for a, b in zip(scores, scores[1:], strict=False))

    @staticmethod
    def _profile(alleles: dict) -> AlleleProfile:
        profile = AlleleProfile(sample_id="test", source_format="test")
        for position, allele in alleles.items():
            profile.add_observation(
                AlleleObservation(position=position, ref_allele="A", alleles={allele: 1.0})
            )
        return profile

    def test_node_with_nothing_expected_matches_a_sample_without_variants(
        self, simple_tree: Phylotree
    ) -> None:
        """TASKS.md A11: the root expects nothing, so nothing is missing."""
        profile = self._profile({73: "A", 263: "A", 750: "A"})
        scorer = KulczynskiScorer(simple_tree)
        assert scorer.score(profile, simple_tree.get_haplogroup("root")) == 1.0

    def test_node_with_nothing_expected_is_penalised_by_unexplained_variants(
        self, simple_tree: Phylotree
    ) -> None:
        profile = self._profile({73: "G", 263: "A", 750: "A"})
        scorer = KulczynskiScorer(simple_tree)
        root_score = scorer.score(profile, simple_tree.get_haplogroup("root"))
        assert root_score < 1.0
        assert root_score < scorer.score(profile, simple_tree.get_haplogroup("L"))


class TestClassifier:
    """Tests for unified Classifier."""

    @pytest.fixture
    def phylotree_path(self, evehap_data_dir: Path) -> Path:
        """Return path to phylotree."""
        tree_path = evehap_data_dir / "phylotree" / "tree-rcrs.xml"
        if not tree_path.exists():
            pytest.skip("Phylotree not available")
        return tree_path

    @pytest.fixture
    def loaded_phylotree(self, phylotree_path: Path) -> Phylotree:
        """Load the phylotree."""
        weights_path = phylotree_path.parent / "weights-rcrs.txt"
        return Phylotree.load(
            str(phylotree_path), str(weights_path) if weights_path.exists() else None
        )

    def test_classifier_init(self, loaded_phylotree: Phylotree) -> None:
        """Test classifier initialization."""
        classifier = Classifier(loaded_phylotree)
        assert classifier.phylotree is loaded_phylotree
        assert classifier.method == "auto"

    def test_classify_high_coverage(self, loaded_phylotree: Phylotree) -> None:
        """Test classification with high coverage profile."""
        # Create a profile with many positions covered
        profile = AlleleProfile(sample_id="test", source_format="test")

        # Add observations for all positions 1-16569 (high coverage)
        # For simplicity, fill with reference and a few key mutations
        for pos in range(1, 1000):  # First 1000 positions
            profile.add_observation(
                AlleleObservation(position=pos, ref_allele="A", alleles={"A": 1.0}, source="test")
            )

        # Add H-typical mutations
        for pos in [73, 263, 750, 1438, 4769, 8860, 15326]:
            if pos <= 1000:
                profile.add_observation(
                    AlleleObservation(
                        position=pos, ref_allele="A", alleles={"G": 1.0}, source="test"
                    )
                )

        classifier = Classifier(loaded_phylotree, method="kulczynski")
        result = classifier.classify(profile)

        assert isinstance(result, HaplogroupResult)
        assert result.sample_id == "test"
        assert result.haplogroup != ""

    def test_classify_low_coverage(self, loaded_phylotree: Phylotree) -> None:
        """Test classification with low coverage profile."""
        profile = AlleleProfile(sample_id="test", source_format="test")

        # Only a few positions covered
        profile.add_observation(
            AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}, source="test")
        )
        profile.add_observation(
            AlleleObservation(position=263, ref_allele="A", alleles={"G": 1.0}, source="test")
        )

        classifier = Classifier(loaded_phylotree)
        result = classifier.classify(profile)

        # Two informative sites are below the floor (TASKS.md A1); traversal, which this
        # test used, was removed (A5)
        assert result.haplogroup == "NA"
        assert result.method == "none"
        assert result.warnings == ["TOO_FEW_SITES"]

    def test_classify_auto_method(self, loaded_phylotree: Phylotree) -> None:
        """Test auto method selection."""
        profile = AlleleProfile(sample_id="test", source_format="test")
        # Enough of the genome observed to pass the floor of informative sites (TASKS.md A1)
        reference = rcrs_sequence()
        for pos in range(1, 3001):
            base = reference[pos - 1]
            profile.add_observation(
                AlleleObservation(position=pos, ref_allele=base, alleles={base: 1.0})
            )
        profile.add_observation(
            AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}, source="test")
        )

        classifier = Classifier(loaded_phylotree, method="auto")
        result = classifier.classify(profile)

        assert isinstance(result, HaplogroupResult)
        assert result.method == "kulczynski"

    @pytest.mark.parametrize("last", [8999, 1999])  # past 3107, and short of it
    def test_result_coverage_is_the_profile_coverage(
        self, loaded_phylotree: Phylotree, last: int
    ) -> None:
        """The result reports the share of the genome the profile covers: positions 1-last
        but 3107, rCRS's placeholder, which is never observed."""
        profile = AlleleProfile(sample_id="test", source_format="test")
        for pos in range(1, last + 1):
            profile.add_observation(
                AlleleObservation(
                    position=pos, ref_allele="A", alleles={"A": 1.0}, source="test", depth=10
                )
            )

        result = Classifier(loaded_phylotree, method="kulczynski").classify(profile)

        covered = set(range(1, last + 1)) - {3107}
        assert result.coverage_fraction == pytest.approx(len(covered) / 16569)
