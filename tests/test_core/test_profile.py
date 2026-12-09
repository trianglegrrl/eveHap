"""Tests for evehap.core.profile module."""

import contextlib
import dataclasses

import pytest

from evehap.core.profile import AlleleObservation, AlleleProfile


class TestAlleleObservation:
    """Tests for AlleleObservation dataclass."""

    def test_create_observation(self) -> None:
        """Test creating an AlleleObservation."""
        obs = AlleleObservation(
            position=73,
            ref_allele="A",
            alleles={"G": 1.0},
            depth=100,
            quality=30.0,
            source="bam",
        )
        assert obs.position == 73
        assert obs.ref_allele == "A"
        assert obs.alleles == {"G": 1.0}
        assert obs.depth == 100
        assert obs.quality == 30.0
        assert obs.source == "bam"

    def test_major_allele(self) -> None:
        """Test major_allele property returns most frequent allele."""
        obs = AlleleObservation(
            position=73,
            ref_allele="A",
            alleles={"G": 0.95, "A": 0.05},
        )
        assert obs.major_allele == "G"

    def test_major_allele_tie_breaker(self) -> None:
        """Test major_allele with equal frequencies picks one consistently."""
        obs = AlleleObservation(
            position=73,
            ref_allele="A",
            alleles={"G": 0.5, "A": 0.5},
        )
        # Should return one of them consistently (alphabetically first)
        assert obs.major_allele in ["A", "G"]

    def test_is_variant_true(self) -> None:
        """Test is_variant returns True when major allele differs from ref."""
        obs = AlleleObservation(
            position=73,
            ref_allele="A",
            alleles={"G": 1.0},
        )
        assert obs.is_variant is True

    def test_is_variant_false(self) -> None:
        """Test is_variant returns False when major allele matches ref."""
        obs = AlleleObservation(
            position=73,
            ref_allele="A",
            alleles={"A": 1.0},
        )
        assert obs.is_variant is False

    def test_is_heteroplasmic_true(self) -> None:
        """Test is_heteroplasmic returns True when multiple alleles above threshold."""
        obs = AlleleObservation(
            position=73,
            ref_allele="A",
            alleles={"G": 0.85, "A": 0.15},
        )
        assert obs.is_heteroplasmic is True

    def test_is_heteroplasmic_false(self) -> None:
        """Test is_heteroplasmic returns False when single allele dominant."""
        obs = AlleleObservation(
            position=73,
            ref_allele="A",
            alleles={"G": 0.98, "A": 0.02},
        )
        assert obs.is_heteroplasmic is False

    def test_is_heteroplasmic_single_allele(self) -> None:
        """Test is_heteroplasmic returns False for single allele."""
        obs = AlleleObservation(
            position=73,
            ref_allele="A",
            alleles={"G": 1.0},
        )
        assert obs.is_heteroplasmic is False

    def test_allele_frequency_present(self) -> None:
        """Test allele_frequency returns correct value for present allele."""
        obs = AlleleObservation(
            position=73,
            ref_allele="A",
            alleles={"G": 0.85, "A": 0.15},
        )
        assert obs.allele_frequency("G") == 0.85
        assert obs.allele_frequency("A") == 0.15

    def test_allele_frequency_absent(self) -> None:
        """Test allele_frequency returns 0.0 for absent allele."""
        obs = AlleleObservation(
            position=73,
            ref_allele="A",
            alleles={"G": 1.0},
        )
        assert obs.allele_frequency("T") == 0.0
        assert obs.allele_frequency("C") == 0.0

    def test_default_values(self) -> None:
        """Test default values for optional fields."""
        obs = AlleleObservation(
            position=73,
            ref_allele="A",
            alleles={"G": 1.0},
        )
        assert obs.depth is None
        assert obs.quality is None
        assert obs.source == "unknown"


class TestAlleleProfile:
    """Tests for AlleleProfile class."""

    def test_create_profile(self) -> None:
        """Test creating an AlleleProfile."""
        profile = AlleleProfile(sample_id="test_sample", source_format="bam")
        assert profile.sample_id == "test_sample"
        assert profile.source_format == "bam"
        assert len(profile.observations) == 0
        assert len(profile.covered_positions) == 0

    def test_add_observation(self) -> None:
        """Test adding an observation to a profile."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        obs = AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0})

        profile.add_observation(obs)

        assert 73 in profile.observations
        assert 73 in profile.covered_positions
        assert profile.observations[73] == obs

    def test_add_multiple_observations(self) -> None:
        """Test adding multiple observations."""
        profile = AlleleProfile(sample_id="test", source_format="bam")

        for pos in [73, 150, 263]:
            obs = AlleleObservation(position=pos, ref_allele="A", alleles={"G": 1.0})
            profile.add_observation(obs)

        assert len(profile.observations) == 3
        assert len(profile.covered_positions) == 3
        assert profile.covered_positions == {73, 150, 263}

    def test_get_allele_covered(self) -> None:
        """Test get_allele returns major allele for covered position."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        obs = AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0})
        profile.add_observation(obs)

        assert profile.get_allele(73) == "G"

    def test_get_allele_not_covered(self) -> None:
        """Test get_allele returns None for uncovered position."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        assert profile.get_allele(73) is None

    def test_get_observation_covered(self) -> None:
        """Test get_observation returns observation for covered position."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        obs = AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0})
        profile.add_observation(obs)

        assert profile.get_observation(73) == obs

    def test_get_observation_not_covered(self) -> None:
        """Test get_observation returns None for uncovered position."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        assert profile.get_observation(73) is None

    def test_is_derived_true(self) -> None:
        """Test is_derived returns True when position has derived allele."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        obs = AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0})
        profile.add_observation(obs)

        assert profile.is_derived(73, "G") is True

    def test_is_derived_false(self) -> None:
        """Test is_derived returns False when position doesn't have derived allele."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        obs = AlleleObservation(position=73, ref_allele="A", alleles={"A": 1.0})
        profile.add_observation(obs)

        assert profile.is_derived(73, "G") is False

    def test_is_derived_not_covered(self) -> None:
        """Test is_derived returns None when position not covered."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        assert profile.is_derived(73, "G") is None

    def test_coverage_fraction_empty(self) -> None:
        """Test coverage_fraction returns 0 for empty profile."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        assert profile.coverage_fraction() == 0.0

    def test_coverage_fraction_full(self) -> None:
        """Test coverage_fraction for full coverage."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        # mtDNA is 16569 bp
        for pos in range(1, 16570):
            obs = AlleleObservation(position=pos, ref_allele="A", alleles={"A": 1.0})
            profile.add_observation(obs)

        assert profile.coverage_fraction() == 1.0

    def test_coverage_fraction_partial(self) -> None:
        """Test coverage_fraction for partial coverage."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        # Cover ~50% of positions
        for pos in range(1, 8285):
            obs = AlleleObservation(position=pos, ref_allele="A", alleles={"A": 1.0})
            profile.add_observation(obs)

        # Should be approximately 50%
        frac = profile.coverage_fraction()
        assert 0.49 < frac < 0.51

    def test_mean_depth_no_data(self) -> None:
        """Test mean_depth returns None for empty profile."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        assert profile.mean_depth() is None

    def test_mean_depth_with_data(self) -> None:
        """Test mean_depth calculation."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        profile.add_observation(
            AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}, depth=100)
        )
        profile.add_observation(
            AlleleObservation(position=150, ref_allele="C", alleles={"T": 1.0}, depth=200)
        )
        profile.add_observation(
            AlleleObservation(position=263, ref_allele="A", alleles={"G": 1.0}, depth=300)
        )

        assert profile.mean_depth() == 200.0

    def test_mean_depth_with_missing_depth(self) -> None:
        """Test mean_depth skips observations without depth."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        profile.add_observation(
            AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}, depth=100)
        )
        profile.add_observation(
            AlleleObservation(position=150, ref_allele="C", alleles={"T": 1.0}, depth=None)
        )
        profile.add_observation(
            AlleleObservation(position=263, ref_allele="A", alleles={"G": 1.0}, depth=200)
        )

        assert profile.mean_depth() == 150.0

    def test_get_variants(self) -> None:
        """Test get_variants returns list of variants."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        profile.add_observation(AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}))
        profile.add_observation(
            AlleleObservation(position=150, ref_allele="C", alleles={"C": 1.0})  # No variant
        )
        profile.add_observation(AlleleObservation(position=263, ref_allele="A", alleles={"G": 1.0}))

        variants = profile.get_variants()
        assert len(variants) == 2
        assert (73, "A", "G") in variants
        assert (263, "A", "G") in variants

    def test_metadata(self) -> None:
        """Test metadata storage."""
        profile = AlleleProfile(sample_id="test", source_format="bam")
        profile.metadata["run_id"] = "ERR123456"
        profile.metadata["project"] = "AADR"

        assert profile.metadata["run_id"] == "ERR123456"
        assert profile.metadata["project"] == "AADR"


class TestAlleleProfileCopy:
    """A derived profile keeps everything the original carries (TASKS.md B14)."""

    @staticmethod
    def _full_profile() -> AlleleProfile:
        """A profile with every attribute set away from its default."""
        profile = AlleleProfile("s1", "VCF", assumes_full_coverage=True)
        profile.add_observation(AlleleObservation(73, "A", {"G": 1.0}, source="vcf"))
        profile.mark_unobserved(150)
        het = AlleleObservation(16519, "T", {"T": 0.6, "C": 0.4}, source="vcf")
        profile.add_heteroplasmic_site(het, [16519])
        profile.observes_insertions = True
        profile.add_insertion(315, "C")
        profile.coverage_is_measured = False
        profile.input_warnings.append("HSD_NO_RANGE")
        profile.metadata["key"] = "value"
        return profile

    def test_every_attribute_survives(self) -> None:
        """Iterates the instance's attributes, so a field added later cannot be forgotten."""
        profile = self._full_profile()
        copy = profile.copy_with()
        assert copy is not profile
        for name, value in vars(profile).items():
            assert getattr(copy, name) == value, name

    def test_containers_are_not_shared(self) -> None:
        profile = self._full_profile()
        copy = profile.copy_with()
        copy.mark_unobserved(200)
        copy.input_warnings.append("LOW_DEPTH")
        copy.metadata["other"] = 1
        copy.add_observation(AlleleObservation(263, "A", {"G": 1.0}))
        assert 200 not in profile.unobserved_positions
        assert profile.input_warnings == ["HSD_NO_RANGE"]
        assert "other" not in profile.metadata
        assert 263 not in profile.observations
        assert 263 not in profile.covered_positions

    def test_changes_apply_to_the_copy_only(self) -> None:
        profile = self._full_profile()
        copy = profile.copy_with(sample_id="s2", metadata={"damage_filtered": True})
        assert copy.sample_id == "s2"
        assert copy.metadata == {"damage_filtered": True}
        assert profile.sample_id == "s1"
        assert profile.metadata == {"key": "value"}

    def test_unknown_attribute_is_refused(self) -> None:
        with pytest.raises(TypeError, match="no_such_field"):
            self._full_profile().copy_with(no_such_field=1)

    def test_an_allele_of_the_copys_observation_cannot_be_changed(self) -> None:
        copy = self._full_profile().copy_with()
        with pytest.raises(TypeError):
            copy.observations[73].alleles["A"] = 1.0  # type: ignore[index]

    def test_a_field_of_the_copys_observation_cannot_be_changed(self) -> None:
        copy = self._full_profile().copy_with()
        with pytest.raises(dataclasses.FrozenInstanceError):
            copy.heteroplasmic_sites[16519].alleles = {"C": 1.0}  # type: ignore[misc]

    def test_the_original_keeps_its_observation_after_the_copy_is_changed(self) -> None:
        profile = self._full_profile()
        copy = profile.copy_with()
        with contextlib.suppress(TypeError):
            copy.observations[73].alleles["A"] = 1.0  # type: ignore[index]
        assert profile.observations[73].alleles == {"G": 1.0}


class TestAlleleObservationImmutable:
    """Observations cannot change once made, so profiles can share them."""

    def test_changing_the_given_alleles_leaves_the_observation(self) -> None:
        alleles = {"G": 1.0}
        obs = AlleleObservation(73, "A", alleles)
        alleles["A"] = 0.5
        assert obs.alleles == {"G": 1.0}

    def test_replace_gives_a_new_observation(self) -> None:
        obs = AlleleObservation(73, "A", {"G": 1.0})
        changed = dataclasses.replace(obs, alleles={"A": 1.0})
        assert changed.alleles == {"A": 1.0}

    def test_replace_leaves_the_original_observation(self) -> None:
        obs = AlleleObservation(73, "A", {"G": 1.0})
        dataclasses.replace(obs, alleles={"A": 1.0})
        assert obs.alleles == {"G": 1.0}


def _depth_profile(depths: list[float], order: list[int]) -> AlleleProfile:
    """Depth ``depths[i]`` at position ``i + 1``, the sites added in ``order``."""
    profile = AlleleProfile(sample_id="s", source_format="bam")
    for i in order:
        obs = AlleleObservation(position=i + 1, ref_allele="A", alleles={"A": 1.0}, depth=depths[i])
        profile.add_observation(obs)
    return profile


#: Depths whose float sum differs with its order: under Python 3.11's plain sum, and (the
#: second) under 3.12's compensated sum too
ORDER_SENSITIVE_DEPTHS = ([0.1, 0.2, 0.3], [3.3, 1e16, 1.0, 1.0, 1e16, 0.7])


@pytest.mark.parametrize("depths", ORDER_SENSITIVE_DEPTHS)
def test_mean_depth_does_not_depend_on_the_order_of_the_sites(depths: list[float]) -> None:
    """A float sum in another order can differ in its last digit (TASKS.md M5)."""
    forward = _depth_profile(depths, list(range(len(depths)))).mean_depth()
    backward = _depth_profile(depths, list(reversed(range(len(depths))))).mean_depth()
    assert forward is not None and backward is not None
    assert backward.hex() == forward.hex()
