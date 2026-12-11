"""The minor-allele summary of VCF input (TASKS.md H3).

A VCF record of an indel lists REF and ALT padded with the base before it (``A`` and
``AC`` at 302): neither allele is a base at the record's position, so the site cannot
put a base into the minor haplotype. A bare ``0/1`` measures nothing.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap import AlleleObservation, AlleleProfile
from evehap.cli import main
from evehap.run import _load_classifier, _reference_path

HEADER = (
    "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)
#: Two indel heteroplasmies in the C-tracts with the insertion major (302 A>AC and 310 T>TC,
#: 60%), so the padded REF (``A``, ``T``) is the minor allele, and one point heteroplasmy
#: (3010 G>A, 40%): one measured minor base, not three
INDELS_AND_ONE_BASE = (
    "chrM\t302\t.\tA\tAC\t.\tPASS\t.\tGT:AD\t0/1:40,60\n"
    "chrM\t310\t.\tT\tTC\t.\tPASS\t.\tGT:AD\t0/1:40,60\n"
    "chrM\t3010\t.\tG\tA\t.\tPASS\t.\tGT:AD\t0/1:60,40\n"
)
#: Three bare heterozygous genotypes: alleles present, shares unknown
BARE = (
    "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
    "chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
    "chrM\t3010\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\n"
)


def _row(tmp_path: Path, records: str) -> dict:
    path = tmp_path / "s.vcf"
    path.write_text(HEADER + records)
    args = ["classify", str(path), "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args, catch_exceptions=False)
    row: dict = json.loads(result.stdout)[0]
    return row


def test_indel_alleles_are_not_minor_bases(tmp_path: Path) -> None:
    assert _row(tmp_path, INDELS_AND_ONE_BASE)["minor_verdict"] == "too_few_sites"


def test_indel_sites_are_still_listed(tmp_path: Path) -> None:
    sites = _row(tmp_path, INDELS_AND_ONE_BASE)["mixed_site_list"]
    assert [site["position"] for site in sites] == [302, 310, 3010]


def test_a_padded_snv_lists_its_bases_at_the_position(tmp_path: Path) -> None:
    padded = "chrM\t3010\t.\tGA\tAA\t.\tPASS\t.\tGT:AD\t0/1:60,40\n"
    (site,) = _row(tmp_path, padded)["mixed_site_list"]
    assert site["alleles"] == ["G", "A"]


def test_a_vcf_with_only_bare_genotypes_is_not_measured(tmp_path: Path) -> None:
    assert _row(tmp_path, BARE)["minor_verdict"] == "not_measured"


def test_a_measured_vcf_site_has_its_allele_depths_summed_as_its_depth(tmp_path: Path) -> None:
    (site,) = _row(tmp_path, "chrM\t3010\t.\tG\tA\t.\tPASS\t.\tGT:AD\t0/1:60,40\n")[
        "mixed_site_list"
    ]
    assert site["depth"] == 100


#: Three homoplasmic ALT calls, GT only: no record measures an allele share
GT_ONLY = (
    "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"
    "chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"
    "chrM\t3010\t.\tG\tA\t.\tPASS\t.\tGT\t1\n"
)
#: The same calls with allele depths: shares measured, and no mixed site among them
WITH_DEPTHS = (
    "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT:AD\t1:0,30\n"
    "chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT:AD\t1:0,30\n"
    "chrM\t3010\t.\tG\tA\t.\tPASS\t.\tGT:AD\t1:0,30\n"
)
#: mutserve's header line and its FORMAT AF, the level of the ALT allele (vcf_callers)
MUTSERVE_HEADER = HEADER.replace(
    "#CHROM",
    "##Mutserve=call --reference rCRS.fasta --output s.vcf.gz s.bam\n"
    '##FORMAT=<ID=AF,Number=1,Type=String,Description="Inferred Allele Frequency">\n'
    "#CHROM",
)
#: The same calls as mutserve writes them: AF counts, so shares are measured
MUTSERVE_CALLS = (
    "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT:AF\t1:1.0\n"
    "chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT:AF\t1:1.0\n"
    "chrM\t3010\t.\tG\tA\t.\tPASS\t.\tGT:AF\t1:1.0\n"
)


def test_a_vcf_of_genotypes_alone_without_mixed_sites_is_not_measured(tmp_path: Path) -> None:
    """docs/method.md and the skill's classify.md: a VCF without allele fractions is
    not_measured, as FASTA and HSD are, whether or not it has mixed sites (K5)."""
    assert _row(tmp_path, GT_ONLY)["minor_verdict"] == "not_measured"


def test_a_vcf_with_allele_depths_and_no_mixed_site_has_too_few_sites(tmp_path: Path) -> None:
    assert _row(tmp_path, WITH_DEPTHS)["minor_verdict"] == "too_few_sites"


def test_a_known_callers_vcf_with_no_mixed_site_has_too_few_sites(tmp_path: Path) -> None:
    path = tmp_path / "s.vcf"
    path.write_text(MUTSERVE_HEADER + MUTSERVE_CALLS)
    args = ["classify", str(path), "-q", "--output-format", "json"]
    row = json.loads(CliRunner().invoke(main, args, catch_exceptions=False).stdout)[0]
    assert row["minor_verdict"] == "too_few_sites"


def _rows(tmp_path: Path, text: str, *extra: str) -> list[dict]:
    path = tmp_path / "s.vcf"
    path.write_text(text)
    args = ["classify", str(path), "-q", "--output-format", "json", *extra]
    rows: list[dict] = json.loads(CliRunner().invoke(main, args, catch_exceptions=False).stdout)
    return rows


#: Two samples: the first with allele depths, the second with none on any record
TWO_SAMPLES = HEADER.replace("\tS1\n", "\tS1\tS2\n") + (
    "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT:AD\t1:0,30\t1:.\n"
    "chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT:AD\t1:0,30\t1:.\n"
    "chrM\t3010\t.\tG\tA\t.\tPASS\t.\tGT:AD\t1:0,30\t1:.\n"
)


def test_whether_a_vcf_sample_measures_is_decided_per_sample(tmp_path: Path) -> None:
    verdicts = [row["minor_verdict"] for row in _rows(tmp_path, TWO_SAMPLES)]
    assert verdicts == ["too_few_sites", "not_measured"]


#: FORMAT AF from a caller the header does not name: not read (vcf_callers)
UNKNOWN_CALLER_AF = HEADER.replace(
    "#CHROM", '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fraction">\n#CHROM'
) + (
    "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT:AF\t1:1.0\n"
    "chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT:AF\t1:1.0\n"
    "chrM\t3010\t.\tG\tA\t.\tPASS\t.\tGT:AF\t1:1.0\n"
)


def test_an_unknown_callers_af_measures_nothing(tmp_path: Path) -> None:
    assert _rows(tmp_path, UNKNOWN_CALLER_AF)[0]["minor_verdict"] == "not_measured"


#: Allele depths that sum to zero give no shares
ZERO_DEPTHS = HEADER + (
    "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT:AD\t1:0,0\n"
    "chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT:AD\t1:0,0\n"
    "chrM\t3010\t.\tG\tA\t.\tPASS\t.\tGT:AD\t1:0,0\n"
)


def test_allele_depths_of_zero_measure_nothing(tmp_path: Path) -> None:
    assert _rows(tmp_path, ZERO_DEPTHS)[0]["minor_verdict"] == "not_measured"


#: The one record with allele depths is FILTERed; the others are genotypes alone
FILTERED_DEPTHS = HEADER.replace(
    "#CHROM", '##FILTER=<ID=LowQual,Description="Low quality">\n#CHROM'
) + (
    "chrM\t73\t.\tA\tG\t.\tLowQual\t.\tGT:AD\t1:0,30\n"
    "chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"
    "chrM\t3010\t.\tG\tA\t.\tPASS\t.\tGT\t1\n"
)


def test_a_filtered_record_with_allele_depths_measures_nothing(tmp_path: Path) -> None:
    assert _rows(tmp_path, FILTERED_DEPTHS)[0]["minor_verdict"] == "not_measured"


def test_a_filtered_record_read_with_include_filtered_measures(tmp_path: Path) -> None:
    row = _rows(tmp_path, FILTERED_DEPTHS, "--include-filtered")[0]
    assert row["minor_verdict"] == "too_few_sites"


#: One record with allele depths, at 73; genotypes alone at the others
DEPTHS_AT_73_ONLY = HEADER + (
    "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT:AD\t1:0,30\n"
    "chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"
    "chrM\t3010\t.\tG\tA\t.\tPASS\t.\tGT\t1\n"
)


def test_allele_depths_outside_the_callable_bed_measure_nothing(tmp_path: Path) -> None:
    """The call does not read a record outside --callable-bed, so neither does the minor
    summary (owner, 2026-12-10, L4): the BED (0-based, half-open) is 101-16569."""
    bed = tmp_path / "callable.bed"
    bed.write_text("chrM\t100\t16569\n")
    row = _rows(tmp_path, DEPTHS_AT_73_ONLY, "--callable-bed", str(bed))[0]
    assert row["minor_verdict"] == "not_measured"


def test_allele_depths_inside_the_callable_bed_measure(tmp_path: Path) -> None:
    bed = tmp_path / "callable.bed"
    bed.write_text("chrM\t0\t16569\n")
    row = _rows(tmp_path, DEPTHS_AT_73_ONLY, "--callable-bed", str(bed))[0]
    assert row["minor_verdict"] == "too_few_sites"


def _hand_built(measures: bool | None) -> AlleleProfile:
    """A VCF profile built by hand (the skill's python-api.md), three ALT calls; its
    ``metadata["measures_allele_shares"]`` set to ``measures`` unless None."""
    profile = AlleleProfile("s", "VCF", assumes_full_coverage=True)
    for position, ref, alt in ((73, "A", "G"), (263, "A", "G"), (3010, "G", "A")):
        profile.add_observation(AlleleObservation(position, ref, {alt: 1.0}, source="VCF"))
    if measures is not None:
        profile.metadata["measures_allele_shares"] = measures
    return profile


@pytest.mark.parametrize(
    ("measures", "verdict"),
    [(None, "not_measured"), (False, "not_measured"), (True, "too_few_sites")],
)
def test_a_hand_built_vcf_profile_measures_only_when_its_metadata_says(
    measures: bool | None, verdict: str
) -> None:
    classifier = _load_classifier(None, "rcrs", _reference_path(None, "rcrs"), "kulczynski", True)
    assert classifier.classify(_hand_built(measures)).minor_verdict == verdict
