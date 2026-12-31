"""What classification reads from every observation of a profile is read once, and is what
each reader found on its own pass (TASKS.md R15).

The expected values are the profile's own methods and the functions as they are without
the facts: ``get_variants``, ``mean_depth``, ``mixed_site_counts``, ``mixed_site_list`` and
``low_depth_positions``.
"""

from __future__ import annotations

from typing import Any

import pytest

from evehap.core import hotspots
from evehap.core.classifier import Classifier
from evehap.core.hotspots import HAPLOGREP_HOTSPOTS, exclude_hotspots
from evehap.core.minor_haplotype import mixed_site_list
from evehap.core.mixed_sites import low_depth_positions, mixed_site_counts
from evehap.core.profile import READS_FORMAT, AlleleObservation, AlleleProfile
from evehap.core.profile_facts import profile_facts
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from tests.test_scoring_once import SAMPLES, _profile, _scorer, _tree


def _sequence() -> AlleleProfile:
    """A complete sequence: every position observed, L0a1's variants, two codes."""
    profile = _profile("rcrs", ("L0a1", 1, True))
    profile.source_format = "FASTA"
    for position, alleles in ((150, {"C": 0.5, "T": 0.5}), (9000, {"A": 0.5, "G": 0.5})):
        profile.add_observation(AlleleObservation(position, rcrs_sequence()[position - 1], alleles))
    return profile


def _reads() -> AlleleProfile:
    """Reads: every third position, depths 4 to 23, a deep and a shallow mixed site called,
    a stray read that is no mixture, and a mixed site left out of scoring."""
    rcrs = rcrs_sequence()
    profile = AlleleProfile("s", READS_FORMAT)
    for position in range(3, 16569, 3):
        depth = 4 + position % 20
        profile.add_observation(
            AlleleObservation(position, rcrs[position - 1], {rcrs[position - 1]: 1.0}, depth)
        )
    profile.add_observation(AlleleObservation(300, rcrs[299], {"A": 0.7, "G": 0.3}, 40))
    profile.add_observation(AlleleObservation(600, rcrs[599], {"A": 0.5, "G": 0.5}, 4))
    profile.add_observation(AlleleObservation(900, rcrs[899], {"A": 0.95, "G": 0.05}, 40))
    profile.add_observation(AlleleObservation(1200, rcrs[1199], {"T": 1.0}, 12))
    left_out = AlleleObservation(1500, rcrs[1499], {"A": 0.6, "G": 0.4}, 30)
    profile.add_heteroplasmic_site(left_out, [1500])
    return profile


def _variants_only() -> AlleleProfile:
    return _profile("rcrs", ("F1b", 0, False))


PROFILES = {"sequence": _sequence, "reads": _reads, "variants only": _variants_only}
EACH = pytest.mark.parametrize("name", PROFILES)


@EACH
def test_the_variants_are_get_variants(name: str) -> None:
    profile = PROFILES[name]()
    assert list(profile_facts(profile).variants) == profile.get_variants()


@EACH
def test_the_mixed_sites_called_are_the_heteroplasmic_observations(name: str) -> None:
    profile = PROFILES[name]()
    expected = [obs for obs in profile.observations.values() if obs.is_heteroplasmic]
    assert list(profile_facts(profile).mixed) == expected


@EACH
def test_the_mean_depth_is_the_profile_s(name: str) -> None:
    profile = PROFILES[name]()
    assert profile_facts(profile).mean_depth == profile.mean_depth()


@EACH
def test_the_mixed_site_counts_are_the_same_from_the_facts(name: str) -> None:
    profile = PROFILES[name]()
    assert mixed_site_counts(profile, profile_facts(profile)) == mixed_site_counts(profile)


@EACH
def test_the_mixed_site_list_is_the_same_from_the_facts(name: str) -> None:
    profile = PROFILES[name]()
    assert mixed_site_list(profile, profile_facts(profile)) == mixed_site_list(profile)


@EACH
def test_the_low_depth_positions_are_the_same_from_the_facts(name: str) -> None:
    profile = PROFILES[name]()
    assert low_depth_positions(profile, profile_facts(profile)) == low_depth_positions(profile)


def test_the_profiles_have_something_of_each_kind() -> None:
    """The comparisons above are of something. By hand: 900 and 1200 are called with
    another base than the rCRS's (300 and 600 with its A); 300 and 600 list a second allele
    at 10% or more (900's is at 5%); 5,522 positions are a multiple of 3."""
    facts = profile_facts(_reads())
    assert (len(facts.variants), len(facts.mixed), len(facts.depths)) == (2, 2, 5522)


def test_the_reads_profile_counts_one_mixed_site_of_each_kind() -> None:
    """300 is deep and mixed; 1500 was left out and is deep; 600 is too shallow."""
    counts = mixed_site_counts(_reads())
    assert (counts.mixed, counts.unresolved) == (2, 0)


def test_the_facts_of_another_profile_are_refused() -> None:
    with pytest.raises(ValueError, match="another profile"):
        mixed_site_counts(_sequence(), profile_facts(_reads()))


@pytest.mark.parametrize("sample", SAMPLES, ids=[s[0] for s in SAMPLES])
def test_the_sample_s_weight_is_the_same_from_the_facts(sample: tuple) -> None:
    """Equal as floats, so to the bit, and the variants in the same order."""
    scorer, profile = _scorer("rcrs"), _profile("rcrs", sample)
    from_facts = scorer.precompute_sample_info(profile, profile_facts(profile).variants)
    assert (list(from_facts[0].items()), from_facts[1]) == _sample_info_by_two_passes(
        scorer, profile
    )


def _sample_info_by_two_passes(
    scorer: KulczynskiScorer, profile: AlleleProfile
) -> tuple[list, float]:
    """``precompute_sample_info`` for a sample without insertions as it was before R15:
    every observation asked whether it is a variant, twice, in position order."""
    from evehap.core.indel_events import deletion_run_lengths, shared

    runs = deletion_run_lengths(
        pos
        for pos, obs in profile.observations.items()
        if obs.is_variant and obs.major_allele == "-"
    )
    informative = scorer._informative_states()
    variants: dict[tuple[int, str], float] = {}
    weight = 0.0
    for pos, obs in sorted(profile.observations.items()):
        if obs.is_variant:
            allele = obs.major_allele
            own = scorer._get_mutation_weight(pos, allele)
            if allele == "-":
                own = shared(own, 1, runs[pos])
            variants[pos, allele] = own
            if (pos, allele) in informative:
                weight += own
    for anchor, carried in sorted(scorer._sample_insertions(profile).items()):
        weight += scorer._add_insertion(variants, profile, anchor, carried)
    return list(variants.items()), weight


def _property_asked(monkeypatch: pytest.MonkeyPatch, name: str) -> list[int]:
    """Classify a complete sequence; the positions whose observation was asked ``name``."""
    asked: list[int] = []
    inner = getattr(AlleleObservation, name).fget

    def counting(self: AlleleObservation) -> bool:
        asked.append(self.position)
        return bool(inner(self))

    monkeypatch.setattr(AlleleObservation, name, property(counting))
    classifier = Classifier(_tree("rcrs"), reference=rcrs_sequence())
    assert classifier.classify(_sequence()).haplogroup == "L0a1"
    return asked


@pytest.mark.parametrize("name", ["is_variant", "is_heteroplasmic"])
def test_classifying_asks_no_observation_the_same_thing_over_and_over(
    name: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Before R15 each of a sequence's 16,569 observations was asked whether it is a
    variant three times and whether it is mixed three times. Now each is read once, and
    only one that lists two alleles is asked whether it is mixed."""
    assert len(_property_asked(monkeypatch, name)) < 16569


def test_classifying_works_out_the_mean_depth_once(monkeypatch: pytest.MonkeyPatch) -> None:
    """It was worked out three times a sample, each a pass over every observation; the
    one pass that is left is in the facts, so the profile's own method is not asked."""
    asked: list[str] = []
    monkeypatch.setattr(AlleleProfile, "mean_depth", lambda self: asked.append("asked"))
    classifier = Classifier(_tree("rcrs"), reference=rcrs_sequence())
    classifier.classify(_sequence())
    assert asked == []


def test_a_tree_s_hotspot_polys_are_read_once(monkeypatch: pytest.MonkeyPatch) -> None:
    """The polys are the tree's: 13 of them, read for every sample before R15."""
    exclude_hotspots(_sequence(), HAPLOGREP_HOTSPOTS)
    matched: list[str] = []
    pattern = hotspots._HOTSPOT

    class Counting:
        def match(self, poly: str) -> Any:
            matched.append(poly)
            return pattern.match(poly)

    monkeypatch.setattr(hotspots, "_HOTSPOT", Counting())
    exclude_hotspots(_sequence(), HAPLOGREP_HOTSPOTS)
    assert matched == []
