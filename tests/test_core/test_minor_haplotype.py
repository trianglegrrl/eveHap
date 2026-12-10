"""The mixed-site list and the minor haplotype built from it (TASKS.md H3).

Expected values are worked by hand from the reads given: a site of 14 G and 6 A reads has
major G (0.7) and minor A (0.3); the minor haplotype carries A there.
"""

from __future__ import annotations

from dataclasses import replace

from evehap.core.hotspots import HAPLOGREP_HOTSPOTS, hotspot_positions
from evehap.core.minor_haplotype import (
    MIN_MINOR_SITES,
    MIN_MINOR_SUPPORT,
    MIXED_WITHOUT_FRACTIONS,
    NOT_MEASURED,
    NOT_SHOWN,
    SECOND_HAPLOTYPE,
    TOO_FEW_SITES,
    MinorTree,
    MixedSite,
    minor_profile,
    minor_support,
    mixed_site_list,
    summarize,
    verdict,
)
from evehap.core.mixed_sites import MIN_HETEROPLASMY_DEPTH
from evehap.core.profile import READS_FORMAT, AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence

RCRS = rcrs_sequence()
#: Positions used below; rCRS has A at 73, 263 and 2706, C at 7028, G at 11719
MIXED, THIN, STRAY, SHALLOW, CLEAN = 73, 2706, 263, 7028, 11719


def _obs(pos: int, reads: dict) -> AlleleObservation:
    depth = sum(reads.values())
    alleles = {b: n / depth for b, n in reads.items()}
    return AlleleObservation(pos, RCRS[pos - 1], alleles, depth=depth, source="bam")


def _reads_profile() -> AlleleProfile:
    """A mixed site (14 G, 6 A), a thin mixture (18 G, 2 A, not called), a called site
    with one stray read, a shallow called site and a clean deep one."""
    profile = AlleleProfile("s", READS_FORMAT)
    profile.add_heteroplasmic_site(_obs(MIXED, {"G": 14, "A": 6}), [MIXED])
    profile.add_heteroplasmic_site(_obs(THIN, {"G": 8, "A": 2}), [THIN])
    profile.add_observation(_obs(STRAY, {"G": 19, "A": 1}))
    profile.add_observation(_obs(SHALLOW, {"T": MIN_HETEROPLASMY_DEPTH - 1}))
    profile.add_observation(_obs(CLEAN, {"G": 20}))
    return profile


def test_a_deep_mixture_is_listed_with_its_major_allele_first() -> None:
    (site,) = mixed_site_list(_reads_profile())
    assert site.alleles == ("G", "A")


def test_a_listed_mixture_has_its_fractions() -> None:
    (site,) = mixed_site_list(_reads_profile())
    assert site.fractions == (0.7, 0.3)


def test_a_listed_mixture_has_its_depth() -> None:
    (site,) = mixed_site_list(_reads_profile())
    assert site.depth == 20


def test_a_thin_mixture_is_not_listed() -> None:
    positions = [site.position for site in mixed_site_list(_reads_profile())]
    assert THIN not in positions


def test_an_ambiguity_code_lists_its_alleles_without_fractions() -> None:
    profile = AlleleProfile("s", "FASTA")
    profile.add_heteroplasmic_site(
        AlleleObservation(MIXED, "G", {"A": 0.5, "G": 0.5}, source="fasta"), [MIXED]
    )
    (site,) = mixed_site_list(profile)
    assert site.fractions is None


def test_a_bare_vcf_genotype_lists_its_alleles_without_fractions() -> None:
    profile = AlleleProfile("s", "VCF")
    profile.add_heteroplasmic_site(
        AlleleObservation(MIXED, "G", {"G": 0.5, "A": 0.5}, source="vcf"), [MIXED]
    )
    profile.metadata[MIXED_WITHOUT_FRACTIONS] = frozenset({MIXED})
    (site,) = mixed_site_list(profile)
    assert site.minor is None


def test_a_tie_has_no_minor_allele() -> None:
    assert MixedSite(MIXED, ("A", "G"), (0.5, 0.5), 20).minor is None


def test_the_minor_haplotype_carries_the_minor_allele() -> None:
    profile = _reads_profile()
    minor = minor_profile(profile, mixed_site_list(profile))
    assert minor.called_allele(MIXED, None) == "A"


def test_a_site_with_a_stray_read_says_nothing_of_the_minor_haplotype() -> None:
    profile = _reads_profile()
    minor = minor_profile(profile, mixed_site_list(profile))
    assert minor.called_allele(STRAY, None) is None


def test_a_shallow_site_says_nothing_of_the_minor_haplotype() -> None:
    profile = _reads_profile()
    minor = minor_profile(profile, mixed_site_list(profile))
    assert minor.called_allele(SHALLOW, None) is None


def test_a_deep_site_with_one_allele_stands_for_the_minor_haplotype() -> None:
    profile = _reads_profile()
    minor = minor_profile(profile, mixed_site_list(profile))
    assert minor.called_allele(CLEAN, None) == "G"


def test_building_the_minor_haplotype_leaves_the_sample_as_it_was() -> None:
    profile = _reads_profile()
    minor_profile(profile, mixed_site_list(profile))
    assert profile.called_allele(MIXED, None) is None


def test_minor_bases_are_counted_against_a_haplogroups_states() -> None:
    sites = [
        MixedSite(73, ("G", "A"), (0.8, 0.2), 20),  # minor A: rCRS, the haplogroup has no 73G
        MixedSite(263, ("A", "G"), (0.8, 0.2), 20),  # minor G: the haplogroup's 263G
        MixedSite(7028, ("C", "T"), (0.8, 0.2), 20),  # minor T: the haplogroup has 7028C
    ]
    assert minor_support(sites, {(263, "G")}) == (2, 1)


def test_the_verdict_names_a_second_haplotype_the_minor_bases_support() -> None:
    assert verdict(True, 10, 1) == SECOND_HAPLOTYPE


def test_the_verdict_needs_the_minor_call_off_the_calls_path() -> None:
    assert verdict(False, 10, 0) == NOT_SHOWN


def test_the_verdict_refuses_minor_bases_mostly_against_the_haplogroup() -> None:
    assert verdict(True, 3, 9) == NOT_SHOWN


def _never(_: AlleleProfile) -> str:
    raise AssertionError("classified")


#: A tree of H1 > H1a beside L2a1, for ``summarize``
_PATHS = {"H1": ("H1",), "H1a": ("H1", "H1a"), "L2a1": ("L2a1",)}


def _tree(minor_call: str = "L2a1", classify: object = None) -> MinorTree:
    def call_or_ancestor(called: str, minor: str) -> bool:
        return minor in _PATHS.get(called, ())

    return MinorTree(
        classify=classify or (lambda _: minor_call),  # type: ignore[arg-type]
        expected_of=lambda _: frozenset(),
        call_or_ancestor=call_or_ancestor,
        no_call="NA",
    )


def _four_minor_rcrs_bases() -> tuple:
    """Four sites whose minor base is rCRS's, which any haplogroup that leaves them
    unchanged (expected_of gives none) carries."""
    return tuple(
        MixedSite(pos, ("G" if RCRS[pos - 1] != "G" else "A", RCRS[pos - 1]), (0.8, 0.2), 20)
        for pos in (1000, 2000, 4000, 5000)
    )


def test_a_minor_call_off_the_path_is_a_second_haplotype() -> None:
    profile = AlleleProfile("s", READS_FORMAT)
    summary = summarize(profile, "H1", _four_minor_rcrs_bases(), _tree("L2a1"))
    assert summary.verdict == SECOND_HAPLOTYPE


def test_a_minor_call_below_the_samples_call_is_a_second_haplotype() -> None:
    """A mixture of sisters: the sample's call backs off to their parent (H1, the mixed
    sites left out of scoring) and the minor call is the sister below it (H1a)."""
    profile = AlleleProfile("s", READS_FORMAT)
    summary = summarize(profile, "H1", _four_minor_rcrs_bases(), _tree("H1a"))
    assert summary.verdict == SECOND_HAPLOTYPE


def test_the_samples_own_call_is_not_a_second_haplotype() -> None:
    profile = AlleleProfile("s", READS_FORMAT)
    summary = summarize(profile, "H1a", _four_minor_rcrs_bases(), _tree("H1a"))
    assert summary.verdict == NOT_SHOWN


def test_a_minor_call_above_the_samples_call_is_not_a_second_haplotype() -> None:
    profile = AlleleProfile("s", READS_FORMAT)
    summary = summarize(profile, "H1a", _four_minor_rcrs_bases(), _tree("H1"))
    assert summary.verdict == NOT_SHOWN


def test_no_minor_call_is_not_a_second_haplotype() -> None:
    profile = AlleleProfile("s", READS_FORMAT)
    summary = summarize(profile, "H1", _four_minor_rcrs_bases(), _tree("NA"))
    assert summary.verdict == NOT_SHOWN


def test_input_without_fractions_is_not_classified() -> None:
    profile = AlleleProfile("s", "HSD")
    summary = summarize(profile, "H1", (), _tree(classify=_never))
    assert summary.verdict == NOT_MEASURED


def test_too_few_mixed_sites_are_not_classified() -> None:
    sites = tuple(MixedSite(pos, ("G", "A"), (0.8, 0.2), 20) for pos in range(1, MIN_MINOR_SITES))
    profile = AlleleProfile("s", READS_FORMAT)
    summary = summarize(profile, "H1", sites, _tree(classify=_never))
    assert summary.verdict == TOO_FEW_SITES


def test_an_indel_sites_padded_allele_is_not_a_minor_base() -> None:
    assert MixedSite(302, ("AC", "A"), (0.6, 0.4), None).minor_base is None


def test_mixed_sites_none_of_them_measured_are_not_measured() -> None:
    sites = tuple(MixedSite(pos, ("A", "G"), None, None) for pos in (73, 263, 3010))
    profile = AlleleProfile("s", "VCF")
    summary = summarize(profile, "H1", sites, _tree(classify=_never))
    assert summary.verdict == NOT_MEASURED


def test_minor_bases_at_hotspot_positions_are_not_used() -> None:
    """Three minor bases at Haplogrep's hotspot sites (16182, 16183, 16519) and one
    elsewhere: one usable site, too few."""
    sites = tuple(MixedSite(pos, ("T", "C"), (0.8, 0.2), 20) for pos in (16182, 16183, 16519)) + (
        MixedSite(1000, ("C", "T"), (0.8, 0.2), 20),
    )
    profile = AlleleProfile("s", READS_FORMAT)
    tree = replace(_tree(classify=_never), hotspots=hotspot_positions(HAPLOGREP_HOTSPOTS))
    assert summarize(profile, "H1", sites, tree).verdict == TOO_FEW_SITES


def test_hotspot_positions_are_the_hotspot_sites_not_insertions() -> None:
    assert hotspot_positions(["16519C", "523d", "315.1C"]) == frozenset({16519, 523})


def test_an_insertion_after_a_site_says_nothing_of_its_base() -> None:
    """A haplogroup with 310.1C (an insertion after 310) keeps rCRS's T at 310."""
    site = MixedSite(310, ("C", "T"), (0.8, 0.2), 20)
    assert minor_support([site], {(310, ".1C")}) == (1, 0)


def test_the_minor_haplotype_does_not_inherit_the_samples_insertions() -> None:
    """The reads show 2232.1A for the sample; whether the minor haplotype has it is not
    known (a 15% minority without it would still call it)."""
    profile = _reads_profile()
    profile.observes_insertions = True
    profile.add_insertion(2232, "A")
    minor = minor_profile(profile, mixed_site_list(profile))
    assert minor.has_insertion(2232, 1, "A") is None


def test_the_sample_keeps_its_insertions() -> None:
    profile = _reads_profile()
    profile.observes_insertions = True
    profile.add_insertion(2232, "A")
    minor_profile(profile, mixed_site_list(profile))
    assert profile.has_insertion(2232, 1, "A") is True


def test_a_tie_lists_no_minor_allele() -> None:
    assert MixedSite(MIXED, ("A", "G"), (0.5, 0.5), 20).to_dict()["minor"] is None


def test_a_tie_lists_no_major_allele() -> None:
    assert MixedSite(MIXED, ("A", "G"), (0.5, 0.5), 20).to_dict()["major"] is None


def test_exactly_the_fewest_sites_are_classified() -> None:
    profile = AlleleProfile("s", READS_FORMAT)
    sites = _four_minor_rcrs_bases()[:MIN_MINOR_SITES]
    assert summarize(profile, "H1", sites, _tree("L2a1")).haplogroup == "L2a1"


def test_exactly_the_fewest_supporting_bases_make_a_second_haplotype() -> None:
    assert verdict(True, MIN_MINOR_SUPPORT, 0) == SECOND_HAPLOTYPE


def test_one_supporting_base_fewer_does_not() -> None:
    assert verdict(True, MIN_MINOR_SUPPORT - 1, 0) == NOT_SHOWN


def test_exactly_the_share_makes_a_second_haplotype() -> None:
    """3 of 4 is 75%."""
    assert verdict(True, 3, 1) == SECOND_HAPLOTYPE


def test_under_the_share_does_not() -> None:
    """3 of 5 is 60%."""
    assert verdict(True, 3, 2) == NOT_SHOWN
