"""Tests for evehap.adapters.bam module."""

from pathlib import Path

from evehap.adapters.bam import BAMAdapter
from evehap.core.profile import AlleleProfile


class TestBAMAdapter:
    """Tests for BAMAdapter class."""

    def test_can_handle_bam(self) -> None:
        """Test can_handle returns True for .bam files."""
        adapter = BAMAdapter()
        assert adapter.can_handle("sample.bam") is True
        assert adapter.can_handle("/path/to/sample.bam") is True

    def test_can_handle_cram(self) -> None:
        """Test can_handle returns True for .cram files."""
        adapter = BAMAdapter()
        assert adapter.can_handle("sample.cram") is True

    def test_can_handle_other(self) -> None:
        """Test can_handle returns False for other files."""
        adapter = BAMAdapter()
        assert adapter.can_handle("sample.vcf") is False
        assert adapter.can_handle("sample.fasta") is False
        assert adapter.can_handle("sample.bam.bai") is False

    def test_format_name(self) -> None:
        """Test format_name returns 'BAM'."""
        adapter = BAMAdapter()
        assert adapter.format_name == "BAM"

    def test_init_defaults(self) -> None:
        """Test default initialization."""
        adapter = BAMAdapter()
        assert adapter.reference_path is None
        assert adapter.min_base_quality == 20
        assert adapter.min_mapping_quality == 20
        assert adapter.min_depth == 1
        assert adapter.filter_read_ends is False

    def test_init_custom(self) -> None:
        """Test custom initialization."""
        adapter = BAMAdapter(
            reference_path="/path/to/ref.fa",
            min_base_quality=30,
            min_mapping_quality=40,
            min_depth=2,
        )
        assert adapter.reference_path == "/path/to/ref.fa"
        assert adapter.min_base_quality == 30
        assert adapter.min_mapping_quality == 40
        assert adapter.min_depth == 2


#: An AADR BAM in the repository (MT contig, about 8% of the genome at depth 1-3)
FIXTURE_BAM = Path(__file__).parent.parent / "fixtures" / "ERR1341839.chrM.bam"


def _variants(profile: AlleleProfile) -> set[tuple[int, str, str]]:
    return set(profile.get_variants())


def _depths(profile: AlleleProfile) -> dict[int, int]:
    """Reads kept at each site, called or mixed (a mixed site is not a covered position)."""
    sites = {**profile.observations, **profile.heteroplasmic_sites}
    return {pos: obs.depth or 0 for pos, obs in sites.items()}


def _assert_fewer_reads(stricter: AlleleProfile, looser: AlleleProfile) -> None:
    """A stricter filter keeps a subset of the reads: no site gains depth, some lose it.
    (A two-read mixed site can become a one-read call, so covered positions may grow.)"""
    strict, loose = _depths(stricter), _depths(looser)
    assert set(strict) <= set(loose)
    assert [pos for pos, depth in strict.items() if depth > loose[pos]] == []
    assert sum(strict.values()) < sum(loose.values())


def _profile(**options: object) -> AlleleProfile:
    return BAMAdapter(**options).extract_profile(str(FIXTURE_BAM))  # type: ignore[arg-type]


def _damage_filtered(**options: object) -> AlleleProfile:
    from evehap.core.damage import DamageFilter

    damage_filter = DamageFilter(end_positions=3, **options)  # type: ignore[arg-type]
    return BAMAdapter().extract_profile(str(FIXTURE_BAM), damage_filter=damage_filter)


class TestBAMAdapterExtractProfile:
    """BAMAdapter.extract_profile() on a fixture BAM, each option against the default."""

    def test_extract_profile_basic(self) -> None:
        profile = _profile()
        assert profile.sample_id == "ERR1341839"
        assert profile.source_format == "BAM"

    def test_extract_profile_coverage(self) -> None:
        """The fixture covers a few percent of the genome, not none and not all."""
        coverage = _profile().coverage_fraction()
        assert coverage > 0.05
        assert coverage < 0.10

    def test_extract_profile_depth(self) -> None:
        depths = [obs.depth for obs in _profile().observations.values()]
        assert None not in depths
        assert min(depths) >= 1
        assert max(depths) >= 2

    def test_extract_profile_region_spelling_does_not_matter(self) -> None:
        """The mtDNA contig is found by length, whatever region name is asked for."""
        default = _profile().covered_positions
        adapter = BAMAdapter()
        for region in ("chrM", "MT", "chrMT"):
            profile = adapter.extract_profile(str(FIXTURE_BAM), region=region)
            assert profile.covered_positions == default, region

    def test_extract_profile_quality_filter(self) -> None:
        low = _profile(min_base_quality=5, min_mapping_quality=5)
        high = _profile(min_base_quality=35, min_mapping_quality=35)
        _assert_fewer_reads(high, low)

    def test_damage_filter_masks_read_end_transitions_only(self) -> None:
        """Both filters drop some read-end C>T and G>A calls and add none."""
        plain = _variants(_profile())
        filtered = _variants(_damage_filtered())
        assert filtered < plain
        assert {(ref, alt) for _, ref, alt in plain - filtered} <= {("C", "T"), ("G", "A")}

    def test_damage_filter_filters_ct_at_read_ends(self) -> None:
        plain = _variants(_profile())
        filtered = _variants(_damage_filtered(filter_ct_5prime=True, filter_ga_3prime=False))
        assert filtered < plain
        assert {(ref, alt) for _, ref, alt in plain - filtered} == {("C", "T")}

    def test_damage_filter_filters_ga_at_read_ends(self) -> None:
        plain = _variants(_profile())
        filtered = _variants(_damage_filtered(filter_ct_5prime=False, filter_ga_3prime=True))
        assert filtered < plain
        assert {(ref, alt) for _, ref, alt in plain - filtered} == {("G", "A")}

    def test_extract_profile_min_depth_filtering(self) -> None:
        depth2 = _profile(min_depth=2)
        assert depth2.covered_positions < _profile(min_depth=1).covered_positions
        assert min(obs.depth or 0 for obs in depth2.observations.values()) >= 2

    def test_extract_profile_min_depth_above_every_site_covers_nothing(self) -> None:
        assert _profile(min_depth=100).covered_positions == set()

    def test_all_features_combined(self) -> None:
        """Damage filter, min_depth, adaptive quality and read-end filtering together."""
        from evehap.core.damage import DamageFilter

        adapter = BAMAdapter(
            min_depth=2, adaptive_quality=True, filter_read_ends=True, read_end_length=3
        )
        profile = adapter.extract_profile(
            str(FIXTURE_BAM), damage_filter=DamageFilter(end_positions=3)
        )
        assert profile.covered_positions
        assert min(obs.depth or 0 for obs in profile.observations.values()) >= 2

    def test_adaptive_quality_lowers_the_thresholds_on_low_coverage(self) -> None:
        """At this depth adaptive quality keeps every base the fixed thresholds keep, and more."""
        fixed = _profile(adaptive_quality=False, min_base_quality=20, min_mapping_quality=20)
        adaptive = _profile(adaptive_quality=True)
        assert fixed.covered_positions < adaptive.covered_positions

    def test_extract_profile_read_end_filtering(self) -> None:
        unfiltered = _profile(filter_read_ends=False)
        filtered = _profile(filter_read_ends=True, read_end_length=3)
        _assert_fewer_reads(filtered, unfiltered)

    def test_read_end_filtering_different_lengths(self) -> None:
        one = _profile(filter_read_ends=True, read_end_length=1)
        five = _profile(filter_read_ends=True, read_end_length=5)
        _assert_fewer_reads(five, one)
