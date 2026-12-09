"""A contig on the RSRS is refused, not read as rCRS (review of TASKS.md B9).

The length fallback took the only 16,569-bp contig whatever its name, so a VCF on the
RSRS (same length) was read with rCRS bases at every unlisted position: ``RSRS 3594 T>C``
gave H2a2a1, status ok. A contig named RSRS is refused; the length fallback is for BAM and
CRAM only (their contig is checked by M5 when it has one); and a VCF record whose REF is
not rCRS's base refuses the file.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.contigs import mtdna_candidates
from evehap.adapters.vcf import VCFAdapter
from evehap.cli import main
from evehap.errors import InputError
from tests.test_adapters.test_contig_choice import _two_contig_bam

BUNDLED_RCRS = str(Path(__file__).parents[2] / "evehap" / "data" / "reference" / "rCRS.fasta")
HEADER = '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n"


def _vcf(path: Path, contigs: str, records: str) -> str:
    path.write_text("##fileformat=VCFv4.2\n" + contigs + HEADER + COLUMNS + records)
    return str(path)


@pytest.mark.parametrize("name", ["RSRS", "rsrs"])
def test_a_vcf_on_the_rsrs_is_refused(tmp_path: Path, name: str) -> None:
    vcf = _vcf(
        tmp_path / "s.vcf",
        f"##contig=<ID={name},length=16569>\n",
        f"{name}\t3594\t.\tT\tC\t.\tPASS\t.\tGT\t1\n",
    )
    with pytest.raises(InputError, match="RSRS"):
        VCFAdapter(BUNDLED_RCRS).extract_profile(vcf)
    result = CliRunner().invoke(main, ["classify", vcf, "-q"])
    assert result.exit_code == 1
    assert "\terror\t" in result.stdout
    assert "H2a2a1" not in result.stdout


def test_a_vcf_contig_of_another_name_is_not_taken_by_length(tmp_path: Path) -> None:
    assert mtdna_candidates({"mito": 16569}, by_length=False) == []
    assert mtdna_candidates({"RSRS": 16569}) == []


def test_a_vcf_ref_that_is_not_rcrs_refuses_the_file(tmp_path: Path) -> None:
    """3594 is C in rCRS and T in the RSRS: a REF of T says the VCF is on another sequence."""
    vcf = _vcf(
        tmp_path / "s.vcf",
        "##contig=<ID=MT,length=16569>\n",
        "MT\t3594\t.\tT\tC\t.\tPASS\t.\tGT\t1\n",
    )
    with pytest.raises(InputError, match=r"REF.*3594.*rCRS"):
        VCFAdapter(BUNDLED_RCRS).extract_profile(vcf)


def test_a_vcf_ref_matching_rcrs_is_read(tmp_path: Path) -> None:
    vcf = _vcf(
        tmp_path / "s.vcf",
        "##contig=<ID=MT,length=16569>\n",
        "MT\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\nMT\t3107\t.\tN\tC\t.\tPASS\t.\tGT\t0\n",
    )
    assert VCFAdapter(BUNDLED_RCRS).extract_profile(vcf).get_allele(73) == "G"


@pytest.mark.parametrize("name", ["RSRS", "rsrs"])
def test_a_bam_on_the_rsrs_is_refused(tmp_path: Path, name: str) -> None:
    bam = _two_contig_bam(tmp_path / "s.bam", sq=({"SN": name, "LN": 16569},), on=(0,))
    with pytest.raises(InputError, match="RSRS"):
        BAMAdapter().extract_profile(bam)


def test_the_ref_refusal_names_the_first_mismatch_and_counts_them(tmp_path: Path) -> None:
    """One mismatched REF still refuses the file (the RSRS case); the message names the
    first record and how many differ, and says how to fix it (final review of B9)."""
    vcf = _vcf(
        tmp_path / "s.vcf",
        "##contig=<ID=MT,length=16569>\n",
        "MT\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"
        "MT\t3594\t.\tT\tC\t.\tPASS\t.\tGT\t1\n"
        "MT\t7146\t.\tG\tA\t.\tPASS\t.\tGT\t1\n",
    )
    with pytest.raises(InputError) as refused:
        VCFAdapter(BUNDLED_RCRS).extract_profile(vcf)
    message = str(refused.value)
    assert "MT:3594" in message
    assert "7146" not in message
    assert "2 records" in message
    assert "lift the calls over from hg19/Yoruba chrM to rCRS" in message
