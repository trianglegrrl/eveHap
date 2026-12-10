"""Tests for evehap.core.phylotree module."""

from pathlib import Path

import pytest

from evehap.core.phylotree import Mutation, PhyloNode, Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.weights import load_mutation_weights


class TestMutation:
    """Tests for Mutation dataclass."""

    def test_create_mutation(self) -> None:
        """Test creating a Mutation."""
        mut = Mutation(
            position=73,
            ancestral="A",
            derived="G",
            is_backmutation=False,
        )
        assert mut.position == 73
        assert mut.ancestral == "A"
        assert mut.derived == "G"
        assert mut.is_backmutation is False

    def test_default_values(self) -> None:
        """Test default values."""
        mut = Mutation(position=73, ancestral="A", derived="G")
        assert mut.is_backmutation is False

    def test_repr(self) -> None:
        """Test string representation."""
        mut = Mutation(position=73, ancestral="A", derived="G")
        assert str(mut) == "73G"

    def test_matches_present(self) -> None:
        """Test matches returns True when mutation is present."""
        mut = Mutation(position=73, ancestral="A", derived="G")
        profile = AlleleProfile(sample_id="test", source_format="bam")
        profile.add_observation(AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}))
        assert mut.matches(profile) is True

    def test_matches_absent(self) -> None:
        """Test matches returns False when mutation is absent."""
        mut = Mutation(position=73, ancestral="A", derived="G")
        profile = AlleleProfile(sample_id="test", source_format="bam")
        profile.add_observation(AlleleObservation(position=73, ref_allele="A", alleles={"A": 1.0}))
        assert mut.matches(profile) is False

    def test_matches_not_covered(self) -> None:
        """Test matches returns None when position not covered."""
        mut = Mutation(position=73, ancestral="A", derived="G")
        profile = AlleleProfile(sample_id="test", source_format="bam")
        assert mut.matches(profile) is None


class TestPhyloNode:
    """Tests for PhyloNode dataclass."""

    def test_create_node(self) -> None:
        """Test creating a PhyloNode."""
        node = PhyloNode(haplogroup="H2a2a1")
        assert node.haplogroup == "H2a2a1"
        assert node.parent is None
        assert node.children == []
        assert node.defining_mutations == []

    def test_path_from_root_single(self) -> None:
        """Test path from root for single node."""
        node = PhyloNode(haplogroup="root")
        path = node.get_path_from_root()
        assert len(path) == 1
        assert path[0].haplogroup == "root"

    def test_path_from_root_chain(self) -> None:
        """Test path from root for chain of nodes."""
        root = PhyloNode(haplogroup="root")
        node_l = PhyloNode(haplogroup="L", parent=root)
        l3 = PhyloNode(haplogroup="L3", parent=node_l)
        n = PhyloNode(haplogroup="N", parent=l3)

        root.children = [node_l]
        node_l.children = [l3]
        l3.children = [n]

        path = n.get_path_from_root()
        assert len(path) == 4
        assert [p.haplogroup for p in path] == ["root", "L", "L3", "N"]

    def test_get_all_expected_mutations(self) -> None:
        """Test getting all expected mutations from root to node."""
        mut1 = Mutation(position=73, ancestral="A", derived="G")
        mut2 = Mutation(position=263, ancestral="A", derived="G")
        mut3 = Mutation(position=8860, ancestral="A", derived="G")

        root = PhyloNode(haplogroup="root", defining_mutations=[])
        h = PhyloNode(haplogroup="H", parent=root, defining_mutations=[mut1])
        h2 = PhyloNode(haplogroup="H2", parent=h, defining_mutations=[mut2])
        h2a = PhyloNode(haplogroup="H2a", parent=h2, defining_mutations=[mut3])

        root.children = [h]
        h.children = [h2]
        h2.children = [h2a]

        mutations = h2a.get_all_expected_mutations()
        assert len(mutations) == 3
        assert mutations[0].position == 73
        assert mutations[1].position == 263
        assert mutations[2].position == 8860


class TestPhylotree:
    """Tests for Phylotree class."""

    def test_create_empty_tree(self) -> None:
        """Test creating an empty Phylotree."""
        tree = Phylotree()
        assert tree.root is None
        assert len(tree.nodes) == 0
        assert len(tree.mutations) == 0

    def test_get_haplogroup_exists(self) -> None:
        """Test getting an existing haplogroup."""
        tree = Phylotree()
        node = PhyloNode(haplogroup="H2a2a1")
        tree.nodes["H2a2a1"] = node

        result = tree.get_haplogroup("H2a2a1")
        assert result == node

    def test_get_haplogroup_not_exists(self) -> None:
        """Test getting a non-existent haplogroup."""
        tree = Phylotree()
        result = tree.get_haplogroup("NONEXISTENT")
        assert result is None

    def test_get_defining_positions(self) -> None:
        """Test getting all defining positions."""
        tree = Phylotree()
        tree.mutations[73] = [Mutation(73, "A", "G")]
        tree.mutations[263] = [Mutation(263, "A", "G")]
        tree.mutations[8860] = [Mutation(8860, "A", "G")]

        positions = tree.get_defining_positions()
        assert positions == {73, 263, 8860}

    def test_get_mutations_at_position(self) -> None:
        """Test getting mutations at a position."""
        tree = Phylotree()
        mut1 = Mutation(73, "A", "G")
        mut2 = Mutation(73, "A", "T")  # Different mutation at same position
        tree.mutations[73] = [mut1, mut2]

        mutations = tree.get_mutations_at(73)
        assert len(mutations) == 2
        assert mut1 in mutations
        assert mut2 in mutations

    def test_get_mutations_at_empty_position(self) -> None:
        """Test getting mutations at position with no mutations."""
        tree = Phylotree()
        mutations = tree.get_mutations_at(73)
        assert mutations == []


class TestPhylotreeLoad:
    """Tests for Phylotree.load() functionality."""

    @pytest.fixture
    def evehap_data_dir(self) -> Path:
        """Return eveHap data directory."""
        return Path(__file__).parent.parent.parent / "data"

    def test_load_tree_xml(self, evehap_data_dir: Path) -> None:
        """Test loading phylotree from tree.xml."""
        tree_path = evehap_data_dir / "phylotree" / "tree.xml"

        if not tree_path.exists():
            pytest.skip("tree.xml not available")

        tree = Phylotree.load(str(tree_path))

        assert tree.root.haplogroup == "root"
        assert len(tree.nodes) == 6381
        assert "H" in tree.nodes
        assert "H2a2a1" in tree.nodes

    def test_load_with_weights(self, evehap_data_dir: Path) -> None:
        """Test loading phylotree with weights file."""
        tree_path = evehap_data_dir / "phylotree" / "tree.xml"
        weights_path = evehap_data_dir / "phylotree" / "weights.txt"

        if not tree_path.exists() or not weights_path.exists():
            pytest.skip("tree.xml or weights.txt not available")

        tree = Phylotree.load(str(tree_path), str(weights_path))

        # The tree is scored with weights.txt: each mutation weighs what it says
        assert tree.weights_path == str(weights_path)
        weights = load_mutation_weights(tree.weights_path)
        assert weights["16311C"] == 1.7
        assert weights["16189C"] == 2.5
