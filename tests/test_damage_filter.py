"""Tests for ancient DNA damage filtering.

These tests use real AADR BAM samples as fixtures to verify damage filtering
works correctly on actual ancient DNA data.

Fixtures:
- ERR1341839.chrM.bam: 30 reads, heavy damage (19/23 variants are C→T)
- ERR1341819.chrM.bam: 6 reads, minimal data

Test strategy:
1. Verify damage detection identifies C→T patterns
2. Verify damage filtering removes C→T transitions
3. Verify classification improves (or at least doesn't break) after filtering
"""

import sys
from pathlib import Path

import pytest

# Add project to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from evehap.adapters.bam import BAMAdapter
from evehap.core.damage import BaseCount, DamageFilter, DamageStats

# Fixtures directory
FIXTURES_DIR = Path(__file__).parent / "fixtures"

# rCRS reference (partial, for testing)
# Positions 660-670: CCTCCTCATG (C at 664)
# Positions 3168-3178: ACCCCTCCTA (C at 3171)


class TestDamageStats:
    """Test DamageStats dataclass."""

    def test_is_ancient_low_damage(self):
        """1% at the first base over the interior: not ancient."""
        stats = DamageStats(1, (BaseCount(10, 1000),), (BaseCount(10, 1000),))
        assert not stats.is_ancient

    def test_is_ancient_high_damage(self):
        """15% / 10% over the interior: ancient."""
        stats = DamageStats(1, (BaseCount(150, 1000),), (BaseCount(100, 1000),))
        assert stats.is_ancient

    def test_damage_rate(self):
        """Average of the two terminal excess rates."""
        stats = DamageStats(1, (BaseCount(20, 100),), (BaseCount(10, 100),))
        assert stats.damage_rate == pytest.approx(0.15)


class TestDamageFilter:
    """Test DamageFilter.should_filter, in reference orientation."""

    def test_should_filter_ct_5prime(self):
        """T at the left end (read 5', C>T) is filtered."""
        assert DamageFilter(end_positions=3).should_filter("T", 0, 50)

    def test_should_not_filter_ct_middle(self):
        """T in the middle of a read is kept."""
        assert not DamageFilter(end_positions=3).should_filter("T", 25, 50)

    def test_should_filter_ga_3prime(self):
        """A at the right end (read 3', G>A) is filtered."""
        assert DamageFilter(end_positions=3).should_filter("A", 49, 50)

    def test_should_not_filter_ga_5prime(self):
        """A at the left end is kept (wrong end)."""
        assert not DamageFilter(end_positions=3).should_filter("A", 0, 50)

    def test_should_filter_reverse_strand(self):
        """Strand does not change the ends: a reverse read stored reverse-complemented
        shows its 5' C>T as an A at the right end (A14)."""
        assert DamageFilter(end_positions=3).should_filter("A", 49, 50)


@pytest.mark.skipif(
    not (FIXTURES_DIR / "ERR1341839.chrM.bam").exists(), reason="Fixture BAM not available"
)
class TestDamageFilterWithRealData:
    """Test damage filtering with real AADR ancient DNA samples."""

    def test_estimate_damage_from_bam(self):
        """Test damage estimation from real BAM file."""
        bam_path = str(FIXTURES_DIR / "ERR1341839.chrM.bam")

        filt = DamageFilter(end_positions=3)
        stats = filt.estimate_damage(bam_path)

        # Should detect some damage in ancient DNA
        assert stats.total_reads > 0
        # This is an ancient sample, so expect some damage
        # (though with only 30 reads, rates may vary)
        print(f"C→T rate: {stats.ct_5prime_rate:.2%}")
        print(f"G→A rate: {stats.ga_3prime_rate:.2%}")
        print(f"Total reads: {stats.total_reads}")

    def test_extract_profile_shows_damage_pattern(self):
        """Verify the fixture BAM has the expected damage pattern."""
        bam_path = str(FIXTURES_DIR / "ERR1341839.chrM.bam")
        ref_path = str(
            Path(__file__).parent.parent / "evehap" / "data" / "reference" / "rCRS.fasta"
        )

        adapter = BAMAdapter(reference_path=ref_path)
        profile = adapter.extract_profile(bam_path)

        # Count T variants (likely C→T damage)
        t_variants = 0
        total_variants = 0
        for obs in profile.observations.values():
            if obs.is_variant and obs.major_allele:
                total_variants += 1
                if obs.major_allele == "T":
                    t_variants += 1

        print(f"Total variants: {total_variants}")
        print(f"T variants: {t_variants}")
        print(
            f"T variant fraction: {t_variants/total_variants:.1%}" if total_variants > 0 else "N/A"
        )

        # This sample should have high T variant fraction (damage)
        if total_variants > 5:
            assert (
                t_variants / total_variants > 0.5
            ), f"Expected >50% T variants in damaged sample, got {t_variants}/{total_variants}"

    def test_filter_reduces_variants(self):
        """The read-level damage filter leaves fewer variants in a damaged sample."""
        bam_path = str(FIXTURES_DIR / "ERR1341839.chrM.bam")

        adapter = BAMAdapter()
        before = sum(
            1 for obs in adapter.extract_profile(bam_path).observations.values() if obs.is_variant
        )
        filtered = adapter.extract_profile(bam_path, damage_filter=DamageFilter())
        after = sum(1 for obs in filtered.observations.values() if obs.is_variant)

        assert after < before, (before, after)
        assert filtered.metadata["damage_masked_bases"] > 0


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
