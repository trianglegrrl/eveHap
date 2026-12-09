"""Tests for evehap.adapters.fasta module."""

from pathlib import Path

import pytest

from evehap.adapters.fasta import FASTAAdapter
from tests.truth.haplotype import haplotype
from tests.truth.writers import variant_alleles, write_fasta


class TestFASTAAdapter:
    """Tests for FASTAAdapter class."""

    def test_can_handle_fasta(self) -> None:
        """Test can_handle returns True for .fasta files."""
        adapter = FASTAAdapter(reference_path="/path/to/ref.fa")
        assert adapter.can_handle("sample.fasta") is True
        assert adapter.can_handle("/path/to/sample.fasta") is True

    def test_can_handle_fa(self) -> None:
        """Test can_handle returns True for .fa files."""
        adapter = FASTAAdapter(reference_path="/path/to/ref.fa")
        assert adapter.can_handle("sample.fa") is True
        assert adapter.can_handle("/path/to/sample.fa") is True

    def test_can_handle_fna(self) -> None:
        """Test can_handle returns True for .fna files."""
        adapter = FASTAAdapter(reference_path="/path/to/ref.fa")
        assert adapter.can_handle("sample.fna") is True

    def test_can_handle_other(self) -> None:
        """Test can_handle returns False for other files."""
        adapter = FASTAAdapter(reference_path="/path/to/ref.fa")
        assert adapter.can_handle("sample.bam") is False
        assert adapter.can_handle("sample.vcf") is False
        assert adapter.can_handle("sample.fastq") is False

    def test_format_name(self) -> None:
        """Test format_name returns 'FASTA'."""
        adapter = FASTAAdapter(reference_path="/path/to/ref.fa")
        assert adapter.format_name == "FASTA"

    def test_init(self) -> None:
        """Test initialization."""
        adapter = FASTAAdapter(reference_path="/path/to/ref.fa")
        assert adapter.reference_path == "/path/to/ref.fa"


class TestFASTAAdapterExtractProfile:
    """Tests for FASTAAdapter.extract_profile()."""

    @pytest.fixture
    def reference_fasta(self, evehap_data_dir: Path) -> Path:
        """Return reference FASTA."""
        ref_path = evehap_data_dir / "reference" / "rCRS.fasta"
        if not ref_path.exists():
            pytest.skip("Reference FASTA not available")
        return ref_path

    @pytest.fixture
    def sample_fasta(self, tmp_path: Path) -> Path:
        """A whole-genome FASTA of J1c2 (substitutions only), built from the rCRS tree."""
        return write_fasta(
            tmp_path / "j1c2.fasta", [("HG01", haplotype("rcrs", "J1c2").sequence())]
        )

    def test_extract_profile_basic(self, sample_fasta: Path, reference_fasta: Path) -> None:
        """Test basic profile extraction from FASTA."""
        adapter = FASTAAdapter(reference_path=str(reference_fasta))
        profile = adapter.extract_profile(str(sample_fasta))
        assert profile.source_format == "FASTA"

    def test_extract_profile_sample_id(self, sample_fasta: Path, reference_fasta: Path) -> None:
        """The sample ID is the FASTA header's name."""
        adapter = FASTAAdapter(reference_path=str(reference_fasta))
        assert adapter.extract_profile(str(sample_fasta)).sample_id == "HG01"

    def test_extract_profile_coverage(self, sample_fasta: Path, reference_fasta: Path) -> None:
        """A whole genome covers every position but 3107, rCRS's placeholder N."""
        adapter = FASTAAdapter(reference_path=str(reference_fasta))
        profile = adapter.extract_profile(str(sample_fasta))
        assert profile.covered_positions == set(range(1, 16570)) - {3107}

    def test_extract_profile_variants(self, sample_fasta: Path, reference_fasta: Path) -> None:
        """The variants are the haplotype's substitutions from rCRS, no more and no fewer."""
        adapter = FASTAAdapter(reference_path=str(reference_fasta))
        profile = adapter.extract_profile(str(sample_fasta))
        assert set(profile.get_variants()) == set(variant_alleles(haplotype("rcrs", "J1c2")))

    def test_extract_profile_file_not_found(self, reference_fasta: Path) -> None:
        """Test FileNotFoundError for missing file."""
        adapter = FASTAAdapter(reference_path=str(reference_fasta))

        with pytest.raises(FileNotFoundError):
            adapter.extract_profile("/nonexistent/file.fasta")

    def test_extract_profile_reference(self, reference_fasta: Path) -> None:
        """Test extracting reference FASTA gives no variants."""
        adapter = FASTAAdapter(reference_path=str(reference_fasta))

        # Extract reference against itself
        profile = adapter.extract_profile(str(reference_fasta))

        # Should have full coverage
        coverage = profile.coverage_fraction()
        assert coverage > 0.99

        # Should have no variants (sample = reference)
        variants = profile.get_variants()
        assert len(variants) == 0, f"Expected no variants, got {len(variants)}"

    def test_extract_profile_multi_sequence(self, tmp_path: Path, reference_fasta: Path) -> None:
        """A multi-record FASTA gives the first record's profile."""
        multi_fasta = write_fasta(
            tmp_path / "two.fasta",
            [(name, haplotype("rcrs", name).sequence()) for name in ("J1c2", "H1")],
        )
        profile = FASTAAdapter(reference_path=str(reference_fasta)).extract_profile(
            str(multi_fasta)
        )
        assert profile.sample_id == "J1c2"
        assert set(profile.get_variants()) == set(variant_alleles(haplotype("rcrs", "J1c2")))


class TestFASTAAdapterIUPAC:
    """Tests for IUPAC ambiguity code handling."""

    @pytest.fixture
    def reference_fasta(self, evehap_data_dir: Path) -> Path:
        """Return reference FASTA."""
        ref_path = evehap_data_dir / "reference" / "rCRS.fasta"
        if not ref_path.exists():
            pytest.skip("Reference FASTA not available")
        return ref_path

    def test_iupac_r_code(self, reference_fasta: Path, tmp_path: Path) -> None:
        """Test IUPAC R (A/G) code is a heteroplasmic site, left unobserved."""
        # Create test FASTA with R at position 73 (rCRS is A at 73)
        test_fasta = tmp_path / "test.fasta"

        # Read reference
        with open(reference_fasta) as f:
            lines = f.readlines()
            seq = "".join(line.strip() for line in lines[1:])

        # Modify position 73 (0-indexed: 72) to R
        seq_list = list(seq)
        seq_list[72] = "R"  # Position 73
        modified_seq = "".join(seq_list)

        # Write test FASTA
        with open(test_fasta, "w") as f:
            f.write(">test_sample\n")
            f.write(modified_seq + "\n")

        adapter = FASTAAdapter(reference_path=str(reference_fasta))
        profile = adapter.extract_profile(str(test_fasta))

        # Position 73 is a mixed site, A and G, and not a call
        assert 73 not in profile.observations
        assert profile.heteroplasmic_sites[73].alleles == {"A": 0.5, "G": 0.5}

    def test_iupac_n_code(self, reference_fasta: Path, tmp_path: Path) -> None:
        """Test IUPAC N (any base) code is handled as missing."""
        test_fasta = tmp_path / "test.fasta"

        # Read reference
        with open(reference_fasta) as f:
            lines = f.readlines()
            seq = "".join(line.strip() for line in lines[1:])

        # Modify position 100 to N
        seq_list = list(seq)
        seq_list[99] = "N"  # Position 100
        modified_seq = "".join(seq_list)

        with open(test_fasta, "w") as f:
            f.write(">test_sample\n")
            f.write(modified_seq + "\n")

        adapter = FASTAAdapter(reference_path=str(reference_fasta))
        profile = adapter.extract_profile(str(test_fasta))

        # Position 100 is not observed (N = unknown), and its neighbours are
        assert 100 not in profile.observations
        assert 100 not in profile.covered_positions
        assert {99, 101} <= profile.covered_positions
