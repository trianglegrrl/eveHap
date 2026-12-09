"""Tests for evehap.core.indels: one 3' placement for indels in repeats (TASKS.md A13)."""

import pytest

from evehap.adapters.vcf import VCFAdapter
from evehap.adapters.vcf_calls import allele_observations, inserted_bases
from evehap.core.indels import (
    deletion_runs,
    right_align_deletion,
    right_align_insertion,
    trim_alleles,
)
from evehap.core.roots import RCRS_FASTA, rcrs_sequence
from tests.truth.writers import VcfRecord, write_vcf

R = rcrs_sequence()
# rCRS 8272-8289 is two copies of CCCCCTCTA; PhyloTree deletes the second (8281-8289d)
B4_DELETION = (8281, 8289)


def test_insertion_moves_to_the_end_of_its_run():
    reference = "CTAAAAAATCCC"
    assert right_align_insertion(2, "A", reference) == (8, "A")
    assert right_align_insertion(8, "A", reference) == (8, "A")
    assert right_align_insertion(1, "TA", "CTATAG") == (5, "TA")  # CTATA+TA+G


def test_two_base_insertion_in_the_309_run_keeps_phylotree_placement():
    """309.1CC: rCRS 303-309 is C7 then T at 310, so 309 is already the 3' end."""
    assert right_align_insertion(302, "CC", R) == (309, "CC")
    assert right_align_insertion(309, "CC", R) == (309, "CC")


def test_nine_base_deletion_written_at_the_first_copy_moves_to_8281():
    assert right_align_deletion(8272, 8280, R) == B4_DELETION
    assert right_align_deletion(*B4_DELETION, R) == B4_DELETION


def test_runs_of_deleted_positions_are_aligned_as_one_event():
    assert deletion_runs([8274, 8272, 8273, 9000]) == ((8272, 8274), (9000, 9000))


def test_trim_alleles_drops_padding_on_both_sides():
    assert trim_alleles(100, "ACGT", "AT") == (101, "CG", "")
    assert trim_alleles(2232, "A", "AA") == (2233, "", "A")
    assert trim_alleles(73, "a", "g") == (73, "A", "G")


def _vcf_profile(tmp_path, records):
    path = write_vcf(tmp_path / "s.vcf", ("s",), records)
    return VCFAdapter(str(RCRS_FASTA)).extract_profile(str(path))


def _deleted(profile):
    return tuple(sorted(p for p, o in profile.observations.items() if o.major_allele == "-"))


@pytest.mark.parametrize(
    ("pos", "ref", "alt"),
    [
        (8280, R[8279:8289], R[8279]),  # PhyloTree placement, padding base before
        (8271, R[8270:8280], R[8270]),  # left-aligned, as bcftools norm writes it
        (8270, R[8269:8281], R[8269:8271] + R[8280]),  # padding on both sides
    ],
    ids=["phylotree", "left-aligned", "padded"],
)
def test_vcf_deletion_is_read_at_its_3prime_placement(tmp_path, pos, ref, alt):
    profile = _vcf_profile(tmp_path, [VcfRecord(pos, ref, alt, ("1",))])
    assert _deleted(profile) == tuple(range(8281, 8290))
    assert [profile.observations[p].ref_allele for p in range(8281, 8290)] == list(R[8280:8289])


def test_vcf_deletion_does_not_move_across_the_samples_own_substitution(tmp_path):
    """N9b4: 16187d beside 16188T. rCRS 16187-16188 is CC, the sample's is C-T."""
    records = [
        VcfRecord(16186, R[16185:16187], R[16185], ("1",)),
        VcfRecord(16188, "C", "T", ("1",)),
    ]
    profile = _vcf_profile(tmp_path, records)
    assert _deleted(profile) == (16187,)
    assert profile.get_allele(16188) == "T"


def test_left_aligned_vcf_deletion_moves_up_to_the_samples_own_substitution(tmp_path):
    """N9b4 as bcftools norm writes it: the C deleted at 16184, the first of the sample's
    C run 16184-16187. It moves to 16187, where the tree has it, and no further."""
    records = [
        VcfRecord(16183, R[16182:16184], R[16182], ("1",)),
        VcfRecord(16188, "C", "T", ("1",)),
    ]
    profile = _vcf_profile(tmp_path, records)
    assert _deleted(profile) == (16187,)
    assert profile.get_allele(16188) == "T"


def test_vcf_insertion_is_read_at_its_3prime_placement():
    assert inserted_bases(56, "A", "AT") == (60, "T")  # 60.1T written left-aligned
    assert inserted_bases(302, "A", "ACC") == (309, "CC")
    assert inserted_bases(2231, "AA", "AAA") == (2232, "A")  # padding on both sides
    assert inserted_bases(73, "A", "G") is None
    assert allele_observations(56, "A", "AT", 1.0, None, None, "VCF") == ()
