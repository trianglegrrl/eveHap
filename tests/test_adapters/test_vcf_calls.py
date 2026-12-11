"""How a VCF record's genotype, allele depths, allele fractions and FILTER become a call
(TASKS.md A4)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.vcf import VCFAdapter
from evehap.adapters.vcf_calls import MIN_MAJOR_ALLELE_FRACTION
from evehap.cli import main
from evehap.core.profile import AlleleProfile
from evehap.output.result import HETEROPLASMY
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import VcfRecord, haplotype_records, write_vcf

REFERENCE = Path(__file__).resolve().parents[2] / "evehap" / "data" / "reference" / "rCRS.fasta"
POS, REF, ALT = 73, "A", "G"  # rCRS 73A; 73G is on the path to most non-H haplogroups


def _profile(tmp_path: Path, records, **adapter_args) -> AlleleProfile:
    path = write_vcf(tmp_path / "s.vcf", ("s",), records)
    return VCFAdapter(str(REFERENCE), **adapter_args).extract_profile(str(path))


def _one(tmp_path: Path, sample: str, fmt: str = "GT:AD", alt: str = ALT, **record_args):
    record = VcfRecord(POS, REF, alt, (sample,), format=fmt, **record_args)
    return _profile(tmp_path, [record])


def test_threshold_matches_the_heteroplasmy_threshold():
    assert MIN_MAJOR_ALLELE_FRACTION == pytest.approx(0.9)


def test_minor_alt_allele_is_a_reference_call(tmp_path):
    profile = _one(tmp_path, "0/1:970,30")
    assert profile.get_observation(POS) is None
    assert POS not in profile.unobserved_positions
    assert not profile.heteroplasmic_sites


def test_majority_alt_allele_is_called_with_its_fraction(tmp_path):
    profile = _one(tmp_path, "0/1:30,970")
    obs = profile.get_observation(POS)
    assert obs is not None
    assert obs.major_allele == ALT
    assert obs.alleles[ALT] == pytest.approx(0.97)


def test_ad_overrides_gt(tmp_path):
    """GT says ALT, AD says almost all reads are REF: the reads win."""
    profile = _one(tmp_path, "1/1:990,10")
    assert profile.get_observation(POS) is None
    assert POS not in profile.unobserved_positions


@pytest.mark.parametrize("sample", ["0/1:600,400", "0/1:400,600"])
def test_sixty_forty_site_is_heteroplasmic_and_unobserved(tmp_path, sample):
    profile = _one(tmp_path, sample)
    assert profile.get_observation(POS) is None
    assert POS in profile.unobserved_positions
    site = profile.heteroplasmic_sites[POS]
    assert site.is_heteroplasmic
    assert set(site.alleles) == {REF, ALT}


def _is_a_mixed_site(profile: AlleleProfile, alleles: set[str]) -> None:
    """Unobserved and unscored, kept as a mixed site to report (owner, 2026-12-09), as an
    ambiguity code in FASTA or HSD is."""
    assert profile.get_observation(POS) is None
    assert POS in profile.unobserved_positions
    assert set(profile.heteroplasmic_sites[POS].alleles) == alleles


def _row_with(tmp_path: Path, sample: str, alt: str) -> dict:
    """The JSON row of an H1 sample (rCRS at POS) with one more record at POS."""
    records = [
        *haplotype_records(all_haplotypes("rcrs")["H1"]),
        VcfRecord(POS, REF, alt, (sample,)),
    ]
    path = write_vcf(tmp_path / "h1.vcf", ("s",), records)
    args = ["classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args, catch_exceptions=False)
    rows: list[dict] = json.loads(result.stdout)
    (row,) = rows
    return row


#: (GT, ALT) of a genotype of two or more base alleles, no depths
MIXED_GENOTYPES = [
    ("0/1", ALT),
    ("1|0", ALT),
    ("1/2", "G,T"),
    ("0/1/2", "G,T"),
    ("0/1", "G,<NON_REF>"),
]


@pytest.mark.parametrize(("sample", "alt"), MIXED_GENOTYPES)
def test_mixed_genotype_without_depths_is_a_mixed_site(tmp_path, sample, alt):
    profile = _one(tmp_path, sample, fmt="GT", alt=alt)
    bases = {"0": REF, "1": "G", "2": alt.split(",")[-1]}
    _is_a_mixed_site(profile, {bases[i] for i in sample.replace("|", "/").split("/")})


@pytest.mark.parametrize(("sample", "alt"), MIXED_GENOTYPES)
def test_a_mixed_genotype_is_counted_and_warned_heteroplasmy(tmp_path, sample, alt):
    """Counted in ``mixed_sites`` and warned HETEROPLASMY (owner, 2026-12-07: a VCF
    genotype's warning; an ambiguity code in FASTA or HSD is AMBIGUOUS_BASE)."""
    row = _row_with(tmp_path, sample, alt)
    assert row["haplogroup"] == "H1"
    assert row["mixed_sites"] == 1
    assert HETEROPLASMY in row["warnings"]
    assert "AMBIGUOUS_BASE" not in row["warnings"]


@pytest.mark.parametrize(
    ("sample", "alt"), [("./1", ALT), ("0/1", "*"), ("0/1", "<NON_REF>"), ("0/2", ALT)]
)
def test_a_genotype_with_an_unknown_allele_is_unobserved(tmp_path, sample, alt):
    """One allele missing, not a base, or not in the record: no mixture can be named."""
    profile = _one(tmp_path, sample, fmt="GT", alt=alt)
    assert profile.get_observation(POS) is None
    assert POS in profile.unobserved_positions
    assert not profile.heteroplasmic_sites


@pytest.mark.parametrize("sample", ["1", "1/1"])
def test_single_alt_genotype_without_depths_is_called(tmp_path, sample):
    profile = _one(tmp_path, sample, fmt="GT")
    assert profile.get_allele(POS) == ALT


@pytest.mark.parametrize("alt", ["*", "<NON_REF>", "<DEL>"])
def test_spanning_deletion_and_symbolic_alleles_never_become_mutations(tmp_path, alt):
    profile = _one(tmp_path, "1", fmt="GT", alt=alt)
    assert profile.observations == {}
    assert POS in profile.unobserved_positions


def test_base_allele_next_to_non_ref_is_called(tmp_path):
    profile = _one(tmp_path, "1:0,1000,0", alt=f"{ALT},<NON_REF>")
    assert profile.get_allele(POS) == ALT


def test_filtered_record_is_skipped_counted_and_unobserved(tmp_path):
    profile = _one(tmp_path, "1", fmt="GT", filter="LowQual")
    assert profile.observations == {}
    assert POS in profile.unobserved_positions
    assert profile.metadata["vcf_filtered_records"] == 1


def test_missing_filter_passes(tmp_path):
    profile = _one(tmp_path, "1", fmt="GT", filter=".")
    assert profile.get_allele(POS) == ALT
    assert profile.metadata["vcf_filtered_records"] == 0


def test_include_filtered_reads_filtered_records(tmp_path):
    record = VcfRecord(POS, REF, ALT, ("1",), filter="LowQual")
    profile = _profile(tmp_path, [record], include_filtered=True)
    assert profile.get_allele(POS) == ALT
    assert profile.metadata["vcf_filtered_records"] == 0


def _write_af_vcf(path: Path, af: str, source: str) -> Path:
    header = [
        "##fileformat=VCFv4.2",
        source,
        "##contig=<ID=chrM,length=16569>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fraction">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts",
    ]
    line = f"chrM\t{POS}\t.\t{REF}\t{ALT}\t.\tPASS\t.\tGT:AF\t0/1:{af}"
    path.write_text("\n".join(header + [line]) + "\n")
    return path


@pytest.mark.parametrize(
    ("af", "called", "heteroplasmic"),
    [("0.97", ALT, False), ("0.03", None, False), ("0.4", None, True)],
)
def test_format_af_of_a_known_caller_is_used_when_ad_is_absent(tmp_path, af, called, heteroplasmic):
    path = _write_af_vcf(tmp_path / "s.vcf", af, "##source=Mutect2")
    profile = VCFAdapter(str(REFERENCE)).extract_profile(str(path))
    assert profile.get_allele(POS) == called
    assert (POS in profile.heteroplasmic_sites) is heteroplasmic
    # A mixed site is not a call, so it is unobserved; a called or absent site is not
    assert (POS in profile.unobserved_positions) is heteroplasmic


@pytest.mark.parametrize("af", ["0.97", "0.03", "0.4"])
def test_format_af_of_an_unknown_caller_leaves_a_mixed_genotype_a_mixed_site(tmp_path, af):
    path = _write_af_vcf(tmp_path / "s.vcf", af, "##source=SomeCaller")
    profile = VCFAdapter(str(REFERENCE)).extract_profile(str(path))
    _is_a_mixed_site(profile, {REF, ALT})


def test_heteroplasmic_site_raises_the_warning_and_leaves_the_call(tmp_path):
    from tests.truth.cli import classify

    j1c2 = all_haplotypes("rcrs")["J1c2"]
    own = {r.pos for r in haplotype_records(j1c2)}
    extra = next(r for r in haplotype_records(all_haplotypes("rcrs")["U5a1a1"]) if r.pos not in own)
    records = list(haplotype_records(j1c2, "1:0,1000")) + [
        VcfRecord(extra.pos, extra.ref, extra.alt, ("0/1:600,400",), format="GT:AD")
    ]
    records = [VcfRecord(r.pos, r.ref, r.alt, r.samples, format="GT:AD") for r in records]
    path = write_vcf(tmp_path / "s.vcf", ("s",), records)
    row = classify([path], "rcrs").rows[0]
    assert row.haplogroup == "J1c2"
    assert "HETEROPLASMY" in row.warnings.split(";")
    assert "AMBIGUOUS_BASE" not in row.warnings.split(";")


def test_include_filtered_flag_reaches_the_adapter(tmp_path):
    from tests.truth.cli import classify

    records = [
        VcfRecord(r.pos, r.ref, r.alt, ("1",), filter="LowQual")
        for r in haplotype_records(all_haplotypes("rcrs")["J1c2"])
    ]
    path = write_vcf(tmp_path / "s.vcf", ("s",), records)
    assert classify([path], "rcrs", ["--include-filtered"]).rows[0].haplogroup == "J1c2"
    # Every record is filtered: nothing called, so no haplogroup
    assert classify([path], "rcrs").rows[0].haplogroup == "NA"


def test_conflicting_duplicate_records_leave_the_position_unobserved(tmp_path):
    records = [VcfRecord(POS, REF, "G", ("1",)), VcfRecord(POS, REF, "T", ("1",))]
    profile = _profile(tmp_path, records)
    assert profile.get_observation(POS) is None
    assert POS in profile.unobserved_positions
    assert not profile.heteroplasmic_sites
    assert profile.metadata["vcf_conflicting_positions"] == 1


def test_snp_inside_a_called_deletion_conflicts(tmp_path):
    # 72-74 rCRS TAT: deleting 73-74 and calling 73G disagree at 73
    records = [VcfRecord(72, "TAT", "T", ("1",)), VcfRecord(POS, REF, "G", ("1",))]
    profile = _profile(tmp_path, records)
    assert POS in profile.unobserved_positions
    assert profile.get_allele(74) == "-"
    assert profile.metadata["vcf_conflicting_positions"] == 1


def test_identical_duplicate_records_are_a_normal_call(tmp_path):
    records = [VcfRecord(POS, REF, ALT, ("1",)), VcfRecord(POS, REF, ALT, ("1",))]
    profile = _profile(tmp_path, records)
    assert profile.get_allele(POS) == ALT
    assert POS not in profile.unobserved_positions
    assert profile.metadata["vcf_conflicting_positions"] == 0


def test_conflicting_duplicates_do_not_raise_heteroplasmy(tmp_path):
    from tests.truth.cli import classify

    records = list(haplotype_records(all_haplotypes("rcrs")["J1c2"]))
    first = records[0]
    other = next(b for b in "ACGT" if b not in (first.ref, first.alt))
    records.append(VcfRecord(first.pos, first.ref, other, ("1",)))
    path = write_vcf(tmp_path / "s.vcf", ("s",), records)
    row = classify([path], "rcrs").rows[0]
    assert "HETEROPLASMY" not in row.warnings.split(";")


def test_multiallelic_gt_2_with_three_depths_calls_the_second_alt(tmp_path):
    profile = _one(tmp_path, "2:0,10,990", alt="G,T")
    assert profile.get_allele(POS) == "T"
    assert profile.get_observation(POS).alleles["T"] == pytest.approx(0.99)


def test_mnp_with_depths_calls_each_differing_base(tmp_path):
    # rCRS 73-74 is AT
    record = VcfRecord(POS, "AT", "GC", ("1:10,990",), format="GT:AD")
    profile = _profile(tmp_path, [record])
    assert profile.get_allele(73) == "G"
    assert profile.get_allele(74) == "C"


def test_deletion_with_depths_is_called(tmp_path):
    # rCRS 72-74 is TAT: delete 73-74
    record = VcfRecord(72, "TAT", "T", ("1:5,995",), format="GT:AD")
    profile = _profile(tmp_path, [record])
    assert profile.get_allele(73) == "-"
    assert profile.get_allele(74) == "-"


def test_insertion_with_depths_is_called(tmp_path):
    record = VcfRecord(POS, REF, "AC", ("1:5,995",), format="GT:AD")
    profile = _profile(tmp_path, [record])
    assert profile.inserted_bases(POS) == "C"


@pytest.mark.parametrize("ad", [".,30", "0,0"])
def test_unusable_depths_fall_back_to_the_genotype(tmp_path, ad):
    assert _one(tmp_path, f"1:{ad}").get_allele(POS) == ALT


@pytest.mark.parametrize("ad", [".,30", "0,0"])
def test_unusable_depths_with_a_mixed_genotype_are_a_mixed_site(tmp_path, ad):
    _is_a_mixed_site(_one(tmp_path, f"0/1:{ad}"), {REF, ALT})


@pytest.mark.parametrize("order", ["reference first", "alt first"])
def test_reference_and_alt_records_at_one_position_conflict(tmp_path, order):
    """TASKS.md A23: a GT 0 record and a GT 1 record at 73 used to give 73G."""
    records = [VcfRecord(POS, REF, ALT, ("0",)), VcfRecord(POS, REF, ALT, ("1",))]
    if order == "alt first":
        records.reverse()
    profile = _profile(tmp_path, records)
    assert profile.get_observation(POS) is None
    assert POS in profile.unobserved_positions
    assert profile.metadata["vcf_conflicting_positions"] == 1


def test_reference_and_alt_deletion_records_conflict(tmp_path):
    # 72-74 rCRS TAT: one record says 73-74 are deleted, another that they are not
    records = [VcfRecord(72, "TAT", "T", ("0",)), VcfRecord(72, "TAT", "T", ("1",))]
    profile = _profile(tmp_path, records)
    assert {73, 74} <= profile.unobserved_positions
    assert profile.metadata["vcf_conflicting_positions"] == 2


def test_split_multiallelic_site_calls_the_alt_with_gt_1(tmp_path):
    """bcftools norm -m- splits 73 A>G,T with GT 2 into A>G GT 0 and A>T GT 1: T."""
    records = [VcfRecord(POS, REF, "G", ("0",)), VcfRecord(POS, REF, "T", ("1",))]
    profile = _profile(tmp_path, records)
    assert profile.get_allele(POS) == "T"
    assert profile.metadata["vcf_conflicting_positions"] == 0


@pytest.mark.parametrize(
    "mnp, snp",
    [
        # 1000 Genomes phase 3 chrMT writes overlapping records: a sample with 16189C
        # alone is GT 0 at the 16183 MNP that also changes 16189
        (VcfRecord(16183, "ACCCCCT", "CCCCCCC", ("0",)), VcfRecord(16189, "T", "C", ("1",))),
        (VcfRecord(63, "TC", "CT", ("0",)), VcfRecord(64, "C", "T", ("1",))),
    ],
)
def test_reference_call_at_an_overlapping_mnp_does_not_refuse_one_of_its_bases(tmp_path, mnp, snp):
    """A GT 0 record for a multi-base ALT says the sample lacks that haplotype, not
    each of its bases: an SNP called by its own record is kept."""
    profile = _profile(tmp_path, [mnp, snp])
    assert profile.get_allele(snp.pos) == snp.alt
    assert profile.metadata["vcf_conflicting_positions"] == 0


def test_reference_and_alt_records_for_one_mnp_conflict(tmp_path):
    records = [VcfRecord(63, "TC", "CT", ("0",)), VcfRecord(63, "TC", "CT", ("1",))]
    profile = _profile(tmp_path, records)
    assert {63, 64} <= profile.unobserved_positions
    assert profile.metadata["vcf_conflicting_positions"] == 2


@pytest.mark.parametrize(
    "mnp, snp",
    [
        # The other way round: 16189C carried by the 16183 MNP record, GT 0 at 16189 T>C
        (VcfRecord(16183, "ACCCCCT", "CCCCCCC", ("1",)), VcfRecord(16189, "T", "C", ("0",))),
        (VcfRecord(151, "CTA", "TCA", ("1",)), VcfRecord(152, "T", "C", ("0",))),
    ],
)
def test_reference_call_at_an_snp_does_not_refuse_it_inside_a_called_mnp(tmp_path, mnp, snp):
    """A GT 0 record conflicts only with a call of that same ALT; an overlapping record
    calling a longer ALT that includes it is not a call of it."""
    profile = _profile(tmp_path, [mnp, snp])
    assert profile.get_allele(snp.pos) == snp.alt
    assert profile.metadata["vcf_conflicting_positions"] == 0


def test_reference_call_at_an_alt_that_also_inserts_does_not_refuse_the_shorter_alt(tmp_path):
    """16183 ACCCCCT>CCCCCCCC (16183C, 16189C and an inserted C) is another ALT than
    ACCCCCT>CCCCCCC (16183C, 16189C): a split multi-allelic site, no conflict."""
    records = [
        VcfRecord(16183, "ACCCCCT", "CCCCCCCC", ("0",)),
        VcfRecord(16183, "ACCCCCT", "CCCCCCC", ("1",)),
    ]
    profile = _profile(tmp_path, records)
    assert profile.get_allele(16183) == "C"
    assert profile.get_allele(16189) == "C"
    assert profile.metadata["vcf_conflicting_positions"] == 0


@pytest.mark.parametrize("order", ["reference first", "alt first"])
def test_reference_and_alt_records_for_one_insertion_conflict(tmp_path, order):
    records = [VcfRecord(310, "T", "TC", ("0",)), VcfRecord(310, "T", "TC", ("1",))]
    if order == "alt first":
        records.reverse()
    profile = _profile(tmp_path, records)
    # 310 T>TC is stored as 315.1C (rCRS 311-315 CCCCC), where the tree's is compared
    assert not profile.insertions
    assert profile.inserted_bases(315) is None
    assert profile.metadata["vcf_conflicting_positions"] == 1


def test_reference_and_alt_records_for_one_deletion_written_apart_conflict(tmp_path):
    """302 AC>A and 303 CC>C both delete one C of rCRS 303-309: the same ALT."""
    records = [VcfRecord(302, "AC", "A", ("0",)), VcfRecord(303, "CC", "C", ("1",))]
    profile = _profile(tmp_path, records)
    assert all(profile.get_allele(p) != "-" for p in range(303, 310))
    assert profile.metadata["vcf_conflicting_positions"] >= 1
