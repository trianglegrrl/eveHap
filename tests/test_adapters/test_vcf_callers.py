"""FORMAT allele fractions as each mtDNA caller writes them (TASKS.md A4).

Headers and records are modelled on each caller's own output; the sources are cited in
evehap/adapters/vcf_calls.py.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from evehap.adapters.vcf import VCFAdapter
from evehap.core.profile import AlleleProfile

REFERENCE = Path(__file__).resolve().parents[2] / "evehap" / "data" / "reference" / "rCRS.fasta"
POS, REF = 73, "A"
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts"

# mutserve VcfWriter.generateHeader, as in its test-data/mtdna/cram/output/variants.vcf
MUTSERVE_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="Variants passed mtDNA-Server">',
    "##FORMAT=<ID=AF,Number=1,Type=String,"
    'Description="Inferred Allele Frequency of top (non-reference) allele">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    "##Mutserve=call --reference rCRS.fasta --output s.vcf.gz s.bam",
    "##contig=<ID=chrM,length=16569>",
]

# GATK Mutect2 (GATKVCFHeaderLines, GATKVariantContextUtils.getDefaultVCFHeaderLines)
MUTECT2_HEADER = [
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,"
    'Description="Allelic depths for the ref and alt alleles in the order listed">',
    "##FORMAT=<ID=AF,Number=A,Type=Float,"
    'Description="Allele fractions of alternate alleles in the tumor">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    "##MutectVersion=2.2",
    "##source=Mutect2",
    "##contig=<ID=chrM,length=16569>",
]

# mity call (freebayes, ##source renamed) then mity normalise (VAF)
MITY_HEADER = [
    "##fileformat=VCFv4.2",
    "##freebayesSource=freeBayes v1.3.6",
    '##mityCommandline="mity call --reference hs37d5 --prefix s --region MT:1-16569"',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Number of observation for each allele">',
    '##FORMAT=<ID=VAF,Number=A,Type=Float,Description="Allele frequency in the range (0,1] - '
    'the ratio of the number of alternate reads to reference reads">',
    "##contig=<ID=chrM,length=16569>",
]


def _profile(tmp_path: Path, header: list, alt: str, fmt: str, sample: str) -> AlleleProfile:
    line = f"chrM\t{POS}\t.\t{REF}\t{alt}\t.\tPASS\t.\t{fmt}\t{sample}"
    path = tmp_path / "s.vcf"
    path.write_text("\n".join(header + [COLUMNS, line]) + "\n")
    return VCFAdapter(str(REFERENCE)).extract_profile(str(path))


def _is_reference_call(profile: AlleleProfile) -> bool:
    return profile.get_observation(POS) is None and POS not in profile.unobserved_positions


# mutserve: AF is the level of the non-reference allele; GT lists the major allele first
@pytest.mark.parametrize("sample", ["1:0.999:1106", "1/0:0.98:244"])
def test_mutserve_major_alt_is_called(tmp_path, sample):
    profile = _profile(tmp_path, MUTSERVE_HEADER, "G", "GT:AF:DP", sample)
    assert profile.get_allele(POS) == "G"
    observation = profile.get_observation(POS)
    assert observation is not None
    assert observation.alleles["G"] == pytest.approx(float(sample.split(":")[1]))


def test_mutserve_minor_alt_is_a_reference_call(tmp_path):
    profile = _profile(tmp_path, MUTSERVE_HEADER, "G", "GT:AF:DP", "0/1:0.024:247")
    assert _is_reference_call(profile)


@pytest.mark.parametrize("sample", ["0/1:0.4:300", "1/0:0.6:300"])
def test_mutserve_heteroplasmy_is_reported_not_scored(tmp_path, sample):
    profile = _profile(tmp_path, MUTSERVE_HEADER, "G", "GT:AF:DP", sample)
    assert profile.get_observation(POS) is None
    assert POS in profile.heteroplasmic_sites


@pytest.mark.parametrize(
    ("sample", "major"), [("2/1:0.95,0.04:34", "T"), ("1/2:0.95,0.04:34", "G")]
)
def test_mutserve_two_alt_levels_follow_the_genotype_order(tmp_path, sample, major):
    """Neither allele is REF: AF holds both levels and GT names the major allele first."""
    profile = _profile(tmp_path, MUTSERVE_HEADER, "G,T", "GT:AF:DP", sample)
    assert profile.get_allele(POS) == major
    observation = profile.get_observation(POS)
    assert observation is not None
    assert observation.alleles[major] == pytest.approx(0.95)


def test_mutserve_record_split_by_bcftools_norm_is_unobserved(tmp_path):
    """bcftools norm -m-any (mtDNA-Server 2) keeps both levels on a one-ALT record."""
    profile = _profile(tmp_path, MUTSERVE_HEADER, "G", "GT:AF:DP", "0/1:0.95,0.04:34")
    assert profile.get_observation(POS) is None
    assert POS in profile.unobserved_positions


# Mutect2: AD (Number=R) and AF (Number=A, ALT fractions); AD wins when both are present
@pytest.mark.parametrize(
    ("sample", "called"),
    [
        ("0/1:30,970:0.969:1000", "G"),
        ("0/1:970,30:0.031:1000", None),
        ("0/1:30,970:0.031:1000", "G"),
    ],
)
def test_mutect2_depths_decide(tmp_path, sample, called):
    profile = _profile(tmp_path, MUTECT2_HEADER, "G", "GT:AD:AF:DP", sample)
    assert profile.get_allele(POS) == called


def test_mutect2_af_without_depths_is_the_alt_fraction(tmp_path):
    profile = _profile(tmp_path, MUTECT2_HEADER, "G", "GT:AF", "0/1:0.97")
    assert profile.get_allele(POS) == "G"


def test_filter_mutect_calls_output_is_recognised(tmp_path):
    header = [line for line in MUTECT2_HEADER if line != "##source=Mutect2"]
    header += ["##source=FilterMutectCalls"]
    profile = _profile(tmp_path, header, "G", "GT:AF", "0/1:0.97")
    assert profile.get_allele(POS) == "G"


# mity: AD from freebayes; VAF (Number=A) = ALT reads / DP
def test_mity_depths_decide(tmp_path):
    profile = _profile(tmp_path, MITY_HEADER, "G", "GT:DP:AD:VAF", "0/1:1000:970,30:0.03")
    assert _is_reference_call(profile)


@pytest.mark.parametrize(("vaf", "called"), [("0.97", "G"), ("0.03", None)])
def test_mity_vaf_without_depths_is_the_alt_fraction(tmp_path, vaf, called):
    profile = _profile(tmp_path, MITY_HEADER, "G", "GT:DP:VAF", f"0/1:1000:{vaf}")
    assert profile.get_allele(POS) == called
    assert POS not in profile.unobserved_positions


def test_vaf_of_an_unknown_caller_is_not_read(tmp_path):
    header = [line for line in MITY_HEADER if not line.startswith("##mityCommandline")]
    profile = _profile(tmp_path, header, "G", "GT:DP:VAF", "0/1:1000:0.97")
    assert profile.get_observation(POS) is None
    assert POS in profile.unobserved_positions


@pytest.mark.parametrize("header", [MUTSERVE_HEADER, MUTECT2_HEADER, MITY_HEADER])
def test_haploid_genotype_without_fractions_is_trusted(tmp_path, header):
    assert _profile(tmp_path, header, "G", "GT", "1").get_allele(POS) == "G"
