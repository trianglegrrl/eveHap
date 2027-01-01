"""Tests for evehap.adapters.hsd module."""

import inspect
from pathlib import Path

import pytest

from evehap.adapters.hsd import HSDAdapter, parse_polymorphism
from evehap.core.polys import Deletion, Insertion, Substitution


@pytest.mark.parametrize(
    ("text", "parsed"),
    [
        ("73G", (None, Substitution(73, "G"))),
        ("A73G", ("A", Substitution(73, "G"))),
        ("a73g", ("A", Substitution(73, "G"))),
        ("315.1C", (None, Insertion(315, 1, "C"))),
        ("309.1CC", (None, Insertion(309, 1, "CC"))),
        ("309.2C", (None, Insertion(309, 2, "C"))),
        ("315.1N", (None, Insertion(315, 1, "N"))),
        ("523d", (None, Deletion(523, 523))),
        ("523DEL", (None, Deletion(523, 523))),
        ("8281-8289d", (None, Deletion(8281, 8289))),
    ],
)
def test_a_polymorphism_parses_to_its_reference_base_and_typed_state(text, parsed) -> None:
    assert parse_polymorphism(text) == parsed


def test_a_reversed_deletion_range_parses_as_written() -> None:
    """``deleted_positions`` refuses it, outside the skip of unreadable polymorphisms."""
    assert parse_polymorphism("8289-8281d") == (None, Deletion(8289, 8281))


class TestHSDAdapter:
    """Tests for HSDAdapter class."""

    def test_can_handle_hsd(self) -> None:
        """Test can_handle returns True for .hsd files."""
        adapter = HSDAdapter()
        assert adapter.can_handle("sample.hsd") is True
        assert adapter.can_handle("/path/to/sample.hsd") is True

    def test_can_handle_other(self) -> None:
        """Test can_handle returns False for other files."""
        adapter = HSDAdapter()
        assert adapter.can_handle("sample.bam") is False
        assert adapter.can_handle("sample.vcf") is False
        assert adapter.can_handle("sample.fasta") is False

    def test_format_name(self) -> None:
        """Test format_name returns 'HSD'."""
        adapter = HSDAdapter()
        assert adapter.format_name == "HSD"


class TestHSDAdapterExtractProfile:
    """Tests for HSDAdapter.extract_profile()."""

    @pytest.fixture
    def haplogrep_hsd(self) -> Path:
        """Return a small HSD file of synthetic samples (Africa01, Africa02, Asia01, Europe01)."""
        return Path(__file__).parent.parent / "fixtures" / "synthetic_samples.hsd"

    def test_extract_profile_basic(self, haplogrep_hsd: Path) -> None:
        """Test basic profile extraction from HSD."""
        adapter = HSDAdapter()

        profile = adapter.extract_profile(str(haplogrep_hsd))

        assert profile.source_format == "HSD"
        # The range 1-16569 is covered, but for rCRS's placeholder 3107
        assert profile.covered_positions == set(range(1, 16570)) - {3107}

    def test_extract_profile_sample_id(self, haplogrep_hsd: Path) -> None:
        """Test that sample ID is extracted from HSD."""
        adapter = HSDAdapter()

        profile = adapter.extract_profile(str(haplogrep_hsd))

        # The first sample in the fixture is Africa01
        assert profile.sample_id == "Africa01"

    def test_extract_profile_specific_sample(self, haplogrep_hsd: Path) -> None:
        """Test extracting a specific sample by ID."""
        adapter = HSDAdapter()

        # Extract Africa01 specifically
        profile = adapter.extract_profile(str(haplogrep_hsd), sample_id="Africa01")

        assert profile.sample_id == "Africa01"

    def test_extract_profile_variants(self, haplogrep_hsd: Path) -> None:
        """Test that variants are correctly extracted."""
        adapter = HSDAdapter()

        profile = adapter.extract_profile(str(haplogrep_hsd))

        # Africa01's polymorphisms, each against its rCRS base
        assert set(profile.get_variants()) == {
            (73, "A", "G"),
            (146, "T", "C"),
            (152, "T", "C"),
            (195, "T", "C"),
            (263, "A", "G"),
            (750, "A", "G"),
            (1438, "A", "G"),
            (2706, "A", "G"),
            (4769, "A", "G"),
            (7028, "C", "T"),
            (8860, "A", "G"),
            (15326, "A", "G"),
            (16223, "C", "T"),
        }

    def test_extract_profile_file_not_found(self) -> None:
        """Test FileNotFoundError for missing file."""
        adapter = HSDAdapter()

        with pytest.raises(FileNotFoundError):
            adapter.extract_profile("/nonexistent/file.hsd")

    def test_extract_profile_sample_not_found(self, haplogrep_hsd: Path) -> None:
        """Test ValueError for non-existent sample."""
        adapter = HSDAdapter()

        with pytest.raises(ValueError, match="Sample .* not found"):
            adapter.extract_profile(str(haplogrep_hsd), sample_id="NONEXISTENT")

    def test_list_samples(self, haplogrep_hsd: Path) -> None:
        """Test listing samples in HSD file."""
        adapter = HSDAdapter()

        samples = adapter.list_samples(str(haplogrep_hsd))

        assert isinstance(samples, list)
        assert len(samples) > 0
        # The fixture has Africa and Asia samples
        assert "Africa01" in samples
        assert "Asia01" in samples


def test_the_hsd_adapter_reads_no_reference_file() -> None:
    """An HSD line lists differences from rCRS within its range; nothing else is read."""
    assert "reference_path" not in inspect.signature(HSDAdapter).parameters
