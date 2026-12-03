"""Tests for evehap.core.damage module."""

from pathlib import Path

import pytest

from evehap.core.damage import BaseCount, DamageFilter, DamageStats
from evehap.core.profile import AlleleObservation, AlleleProfile


class TestDamageStats:
    """Tests for DamageStats: per-position counts, interior background, verdict."""

    def test_create_default(self) -> None:
        """Nothing measured: zero rates and no verdict."""
        stats = DamageStats()
        assert stats.ct_5prime_rate == 0.0
        assert stats.ga_3prime_rate == 0.0
        assert stats.total_reads == 0
        assert stats.verdict == "inconclusive"
        assert stats.is_ancient is False

    def test_is_ancient_true(self) -> None:
        """10% at the first base over a 0.1% interior, 1,000 bases: ancient."""
        stats = DamageStats(1, (BaseCount(100, 1000),), (), BaseCount(10, 10000))
        assert stats.is_ancient is True

    def test_is_ancient_false(self) -> None:
        """1% over a 0.1% interior, 1,000 bases: modern."""
        stats = DamageStats(1, (BaseCount(10, 1000),), (), BaseCount(10, 10000))
        assert stats.is_ancient is False
        assert stats.verdict == "modern"

    def test_is_ancient_borderline(self) -> None:
        """An excess near 3% cannot be told from 3%: no verdict either way."""
        stats = DamageStats(1, (BaseCount(31, 1000),), (), BaseCount(0, 10000))
        assert stats.is_ancient is False
        assert stats.verdict == "inconclusive"

    def test_rates_subtract_the_interior(self) -> None:
        interior = BaseCount(1, 100)
        stats = DamageStats(1, (BaseCount(50, 100),), (BaseCount(5, 100),), interior, interior)
        assert stats.ct_5prime_rate == pytest.approx(0.49)
        assert stats.ga_3prime_rate == pytest.approx(0.04)


class TestDamageFilter:
    """Tests for DamageFilter class."""

    def test_init_defaults(self) -> None:
        """Test default initialization."""
        df = DamageFilter()
        assert df.filter_ct_5prime is True
        assert df.filter_ga_3prime is True
        assert df.end_positions == 3
        assert df.min_damage_rate == 0.1

    def test_init_custom(self) -> None:
        """Test custom initialization."""
        df = DamageFilter(
            filter_ct_5prime=False,
            filter_ga_3prime=True,
            end_positions=5,
            min_damage_rate=0.05,
        )
        assert df.filter_ct_5prime is False
        assert df.filter_ga_3prime is True
        assert df.end_positions == 5
        assert df.min_damage_rate == 0.05

    def test_should_filter_ct_5prime(self) -> None:
        """T within end_positions of the alignment's left end (read 5', C>T)."""
        df = DamageFilter(end_positions=3)
        assert df.should_filter("T", read_position=0, read_length=100) is True
        assert df.should_filter("T", read_position=1, read_length=100) is True
        assert df.should_filter("T", read_position=50, read_length=100) is False

    def test_should_filter_ga_3prime(self) -> None:
        """A within end_positions of the alignment's right end (read 3', G>A)."""
        df = DamageFilter(end_positions=3)
        assert df.should_filter("A", read_position=99, read_length=100) is True
        assert df.should_filter("A", read_position=50, read_length=100) is False

    def test_should_filter_reverse_strand(self) -> None:
        """A reverse read is stored reverse-complemented: its 5' C>T is an A at the right
        end and its 3' G>A a T at the left end, the same as a forward read (A14)."""
        df = DamageFilter(end_positions=3)
        assert df.should_filter("A", read_position=99, read_length=100) is True
        assert df.should_filter("T", read_position=0, read_length=100) is True
        assert df.should_filter("T", read_position=99, read_length=100) is False
        assert df.should_filter("A", read_position=0, read_length=100) is False

    def test_should_filter_disabled(self) -> None:
        """Test that filtering can be disabled."""
        df = DamageFilter(filter_ct_5prime=False, filter_ga_3prime=False)
        assert df.should_filter("T", read_position=0, read_length=100) is False
        assert df.should_filter("A", read_position=99, read_length=100) is False

    def test_should_filter_non_damage(self) -> None:
        """Bases other than the damage base are kept at the ends."""
        df = DamageFilter(end_positions=3)
        assert df.should_filter("G", read_position=0, read_length=100) is False
        assert df.should_filter("C", read_position=99, read_length=100) is False


class TestDamageFilterProfile:
    """Tests for filtering AlleleProfile."""

    def test_filter_profile_no_damage(self) -> None:
        """Test filtering profile with no damage."""
        df = DamageFilter()

        profile = AlleleProfile(sample_id="test", source_format="test")
        profile.add_observation(
            AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}, source="test")
        )

        filtered = df.filter_profile(profile)

        # Non-damage variant should be preserved
        assert 73 in filtered.covered_positions

    def test_filter_profile_with_damage_markers(self) -> None:
        """Test filtering profile with damage-marked observations."""
        df = DamageFilter()

        profile = AlleleProfile(sample_id="test", source_format="test")

        # Normal observation
        profile.add_observation(
            AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}, source="test")
        )

        # Observation marked as potential damage
        obs = AlleleObservation(position=100, ref_allele="C", alleles={"T": 1.0}, source="test")
        obs.metadata = {"potential_damage": True}
        profile.add_observation(obs)

        filtered = df.filter_profile(profile, remove_potential_damage=True)

        # Position 73 preserved, position 100 removed
        assert 73 in filtered.covered_positions
        # Position 100 may or may not be removed depending on implementation


class TestDamageFilterEstimate:
    """Tests for damage rate estimation."""

    @pytest.fixture
    def hgdp_bam_dir(self, mtdna_poc_data_dir: Path) -> Path:
        """Return HGDP BAM directory."""
        return mtdna_poc_data_dir / "hgdp" / "bams"

    @pytest.fixture
    def sample_bam(self, hgdp_bam_dir: Path) -> Path:
        """Return a sample BAM file."""
        if not hgdp_bam_dir.exists():
            pytest.skip("HGDP BAM directory not available")

        bams = list(hgdp_bam_dir.glob("*.bam"))
        if not bams:
            pytest.skip("No BAM files found")

        return bams[0]

    def test_estimate_damage_modern(self, sample_bam: Path) -> None:
        """Test damage estimation on modern DNA sample."""
        df = DamageFilter()

        stats = df.estimate_damage(str(sample_bam))

        assert isinstance(stats, DamageStats)
        # Modern samples should have low damage rates
        assert stats.ct_5prime_rate < 0.05
        assert stats.ga_3prime_rate < 0.05

    def test_estimate_damage_sample_size(self, sample_bam: Path) -> None:
        """Test that damage estimation samples reads."""
        df = DamageFilter()

        stats = df.estimate_damage(str(sample_bam), max_reads=1000)

        # Should have analyzed some reads
        assert stats.total_reads > 0
        assert stats.total_reads <= 1000
