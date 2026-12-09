"""Tests for evehap.adapters.vcf module."""

from pathlib import Path

import pytest

from evehap.adapters.vcf import VCFAdapter
from tests.truth.haplotype import haplotype
from tests.truth.writers import VcfRecord, index_vcf, variant_alleles, write_vcf


class TestVCFAdapter:
    """Tests for VCFAdapter class."""

    def test_can_handle_vcf(self) -> None:
        """Test can_handle returns True for .vcf files."""
        adapter = VCFAdapter(reference_path="/path/to/ref.fa")
        assert adapter.can_handle("sample.vcf") is True
        assert adapter.can_handle("/path/to/sample.vcf") is True

    def test_can_handle_vcf_gz(self) -> None:
        """Test can_handle returns True for .vcf.gz files."""
        adapter = VCFAdapter(reference_path="/path/to/ref.fa")
        assert adapter.can_handle("sample.vcf.gz") is True
        assert adapter.can_handle("/path/to/sample.vcf.gz") is True

    def test_can_handle_other(self) -> None:
        """Test can_handle returns False for other files."""
        adapter = VCFAdapter(reference_path="/path/to/ref.fa")
        assert adapter.can_handle("sample.bam") is False
        assert adapter.can_handle("sample.fasta") is False
        assert adapter.can_handle("sample.vcf.tbi") is False

    def test_format_name(self) -> None:
        """Test format_name returns 'VCF'."""
        adapter = VCFAdapter(reference_path="/path/to/ref.fa")
        assert adapter.format_name == "VCF"

    def test_init_defaults(self) -> None:
        """Test default initialization."""
        adapter = VCFAdapter(reference_path="/path/to/ref.fa")
        assert adapter.reference_path == "/path/to/ref.fa"
        assert adapter.sample_id is None
        assert adapter.mt_contig == "MT"

    def test_init_custom(self) -> None:
        """Test custom initialization."""
        adapter = VCFAdapter(
            reference_path="/path/to/ref.fa",
            sample_id="HG00096",
            mt_contig="chrM",
        )
        assert adapter.reference_path == "/path/to/ref.fa"
        assert adapter.sample_id == "HG00096"
        assert adapter.mt_contig == "chrM"


#: The samples of the two-sample VCF, each a node of the rCRS tree with substitutions only
SAMPLES = {"HG00096": "J1c2", "HG00097": "H1"}


def _substitutions(name: str) -> set[tuple[int, str, str]]:
    return set(variant_alleles(haplotype("rcrs", SAMPLES[name])))


@pytest.fixture(scope="module")
def two_sample_vcf(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A bgzipped, indexed VCF of two samples, each genotyped 1 at its own variants."""
    sites = sorted(set().union(*(_substitutions(name) for name in SAMPLES)))
    records = [
        VcfRecord(pos, ref, alt, tuple("1" if site in _substitutions(n) else "0" for n in SAMPLES))
        for site in sites
        for pos, ref, alt in (site,)
    ]
    path = tmp_path_factory.mktemp("vcf") / "two.vcf.gz"
    return index_vcf(write_vcf(path, tuple(SAMPLES), records))


@pytest.fixture
def reference_fasta(evehap_data_dir: Path) -> Path:
    """The rCRS reference FASTA in the checkout."""
    return evehap_data_dir / "reference" / "rCRS.fasta"


class TestVCFAdapterExtractProfile:
    """Tests for VCFAdapter.extract_profile(), on a two-sample VCF built from the tree."""

    def test_extract_profile_basic(self, two_sample_vcf: Path, reference_fasta: Path) -> None:
        adapter = VCFAdapter(reference_path=str(reference_fasta), sample_id="HG00096")
        profile = adapter.extract_profile(str(two_sample_vcf))
        assert profile.sample_id == "HG00096"
        assert profile.source_format == "VCF"

    def test_extract_profile_first_sample(
        self, two_sample_vcf: Path, reference_fasta: Path
    ) -> None:
        """With no sample_id the first sample in the VCF is read."""
        adapter = VCFAdapter(reference_path=str(reference_fasta), sample_id=None)
        profile = adapter.extract_profile(str(two_sample_vcf))
        assert profile.sample_id == "HG00096"
        assert set(profile.get_variants()) == _substitutions("HG00096")

    @pytest.mark.parametrize("name", list(SAMPLES))
    def test_extract_profile_variants(
        self, two_sample_vcf: Path, reference_fasta: Path, name: str
    ) -> None:
        """Each sample's variants are its own genotyped substitutions, not the other's."""
        adapter = VCFAdapter(reference_path=str(reference_fasta), sample_id=name)
        profile = adapter.extract_profile(str(two_sample_vcf))
        assert set(profile.get_variants()) == _substitutions(name)

    def test_extract_profile_file_not_found(self, reference_fasta: Path) -> None:
        """Test FileNotFoundError for missing file."""
        adapter = VCFAdapter(reference_path=str(reference_fasta))

        with pytest.raises(FileNotFoundError):
            adapter.extract_profile("/nonexistent/file.vcf")

    def test_extract_profile_sample_not_found(
        self, two_sample_vcf: Path, reference_fasta: Path
    ) -> None:
        """Test ValueError for non-existent sample."""
        adapter = VCFAdapter(reference_path=str(reference_fasta), sample_id="NONEXISTENT_SAMPLE")
        with pytest.raises(ValueError, match="Sample .* not found"):
            adapter.extract_profile(str(two_sample_vcf))

    def test_extract_profile_coverage(self, two_sample_vcf: Path, reference_fasta: Path) -> None:
        """A VCF says nothing of its other sites: they are not covered positions."""
        adapter = VCFAdapter(reference_path=str(reference_fasta), sample_id="HG00096")
        profile = adapter.extract_profile(str(two_sample_vcf))
        assert profile.covered_positions == {pos for pos, _, _ in _substitutions("HG00096")}


class TestVCFAdapterMultiSample:
    """Tests for multi-sample VCF operations."""

    def test_list_samples(self, two_sample_vcf: Path, reference_fasta: Path) -> None:
        """The samples are listed in the VCF's order."""
        adapter = VCFAdapter(reference_path=str(reference_fasta))
        assert adapter.list_samples(str(two_sample_vcf)) == list(SAMPLES)
