"""Tests for evehap.core.damage module."""

import math
from pathlib import Path

import pysam
import pytest

from evehap.core.damage import BaseCount, DamageFilter, DamageStats
from tests.truth.bam_writer import write_damaged_bam
from tests.truth.haplotype import all_haplotypes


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
        """1% over a 0.1% interior, 1,000 bases: no damage."""
        stats = DamageStats(1, (BaseCount(10, 1000),), (), BaseCount(10, 10000))
        assert stats.is_ancient is False
        assert stats.verdict == "no damage"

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


class TestDamageFilterEstimate:
    """Tests for damage rate estimation, on a synthetic BAM with no damage."""

    @pytest.fixture(scope="class")
    def sample_bam(self, tmp_path_factory: pytest.TempPathFactory) -> Path:
        """Reads copied from H2a2a1 (rCRS) at depth 2 with no deamination: a modern sample."""
        hap = all_haplotypes("rcrs")["H2a2a1"]
        return write_damaged_bam(
            tmp_path_factory.mktemp("damage") / "modern.bam", hap, 2.0, rates=()
        )

    def test_estimate_damage_modern(self, sample_bam: Path) -> None:
        """Reads with no deamination show no C>T or G>A at their ends."""
        stats = DamageFilter().estimate_damage(str(sample_bam))
        assert stats.ct_5prime_rate == 0.0
        assert stats.ga_3prime_rate == 0.0
        assert stats.is_ancient is False

    def test_estimate_damage_sample_size(self, sample_bam: Path) -> None:
        """Without a cap every read is analysed; max_reads=100 takes every k-th read, k the
        smallest step that keeps to 100, so the reads are spread over the contig."""
        with pysam.AlignmentFile(str(sample_bam)) as bam:
            mapped = bam.mapped
        step = math.ceil(mapped / 100)
        assert step > 1
        assert DamageFilter().estimate_damage(str(sample_bam)).total_reads == mapped
        capped = DamageFilter().estimate_damage(str(sample_bam), max_reads=100)
        assert capped.total_reads == len(range(0, mapped, step))
