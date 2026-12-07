"""One mtDNA contig resolver for BAM, CRAM, VCF and ``evehap damage`` (TASKS.md B9).

Each reader had its own list of names: ``rCRS`` was mtDNA to the VCF reader only, and a
contig with any other name was not found by any. A known name, or else the only contig of
rCRS's length, is the mtDNA everywhere; a header with neither is refused, naming the file.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.contigs import mtdna_candidates
from evehap.adapters.vcf import VCFAdapter
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from tests.test_adapters.test_contig_choice import _two_contig_bam

BUNDLED_RCRS = str(Path(__file__).parents[2] / "evehap" / "data" / "reference" / "rCRS.fasta")


def _bam(path: Path, *contigs: tuple[str, int]) -> str:
    """Reads of rCRS sequence on the first of ``contigs``."""
    sq = tuple({"SN": name, "LN": length} for name, length in contigs)
    return _two_contig_bam(path, sq=sq, on=(0,))


def _vcf(path: Path, *contigs: tuple[str, int]) -> str:
    """One sample with 73G on the first of ``contigs``."""
    header = "".join(f"##contig=<ID={name},length={length}>\n" for name, length in contigs)
    path.write_text(
        "##fileformat=VCFv4.2\n"
        + header
        + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + f"{contigs[0][0]}\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"
    )
    return str(path)


def test_names_and_the_only_rcrs_length_contig_are_candidates() -> None:
    assert mtdna_candidates({"chr1": 1000, "rCRS": 16569}) == ["rCRS"]
    assert mtdna_candidates({"chr1": 1000, "mito": 16569}) == ["mito"]
    assert mtdna_candidates({"a": 16569, "b": 16569}) == []
    assert mtdna_candidates({"chr1": 1000}) == []


@pytest.mark.parametrize("name", ["rCRS", "NC_012920", "mito"])
def test_a_bam_contig_of_another_name_is_read(tmp_path: Path, name: str) -> None:
    bam = _bam(tmp_path / "s.bam", (name, 16569), ("chr1", 1000))
    profile = BAMAdapter().extract_profile(bam)
    assert len(profile.covered_positions) > 16000


@pytest.mark.parametrize("name", ["rCRS", "mito"])
def test_damage_reads_a_contig_of_another_name(tmp_path: Path, name: str) -> None:
    bam = _bam(tmp_path / "s.bam", (name, 16569))
    result = CliRunner().invoke(main, ["damage", bam])
    assert result.exit_code == 0, result.stderr


def test_a_bam_with_no_mtdna_contig_is_refused_naming_it(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "s.bam", ("a", 16569), ("b", 16569))
    with pytest.raises(ValueError, match=r"no mtDNA contig") as refused:
        BAMAdapter().extract_profile(bam)
    assert str(refused.value).startswith(f"{bam}: ")


def test_a_vcf_contig_named_nc_012920_is_read(tmp_path: Path) -> None:
    vcf = _vcf(tmp_path / "s.vcf", ("NC_012920", 16569), ("chr1", 1000))
    profile = VCFAdapter(BUNDLED_RCRS).extract_profile(vcf)
    assert profile.get_allele(73) == "G"


def test_a_vcf_contig_is_not_taken_by_its_length(tmp_path: Path) -> None:
    """A VCF header has no checksum to tell rCRS from another 16,569-bp sequence (the
    RSRS), so only a known name is the mtDNA in a VCF (review of B9)."""
    vcf = _vcf(tmp_path / "s.vcf", ("mito", 16569), ("chr1", 1000))
    with pytest.raises(ValueError, match="no mtDNA contig"):
        VCFAdapter(BUNDLED_RCRS).extract_profile(vcf)


def test_a_vcf_with_no_mtdna_contig_is_refused_naming_it(tmp_path: Path) -> None:
    vcf = _vcf(tmp_path / "s.vcf", ("chr1", 1000), ("chr2", 2000))
    with pytest.raises(ValueError, match=r"no mtDNA contig") as refused:
        VCFAdapter(BUNDLED_RCRS).extract_profile(vcf)
    assert str(refused.value).startswith(f"{vcf}: ")


def test_rcrs_sequence_is_the_test_reads(tmp_path: Path) -> None:
    """The reads above are rCRS, so the profile has no variant."""
    bam = _bam(tmp_path / "s.bam", ("mito", 16569))
    profile = BAMAdapter().extract_profile(bam)
    assert all(profile.get_allele(p) == rcrs_sequence()[p - 1] for p in (73, 263, 8000))


# Final review of B9: a VCF contig is matched by name in any case (chrm, mt), and a name
# holding the accession NC_012920 (as NCBI writes it, gi|251831106|ref|NC_012920.1|) is
# the mtDNA too.

GI_NAME = "gi|251831106|ref|NC_012920.1|"


@pytest.mark.parametrize("name", ["chrm", "mt", "Chrmt", GI_NAME])
def test_a_vcf_contig_in_another_case_or_with_the_accession_is_read(
    tmp_path: Path, name: str
) -> None:
    declared = _vcf(tmp_path / "declared.vcf", (name, 16569), ("chr1", 1000))
    assert VCFAdapter(BUNDLED_RCRS).extract_profile(declared).get_allele(73) == "G"


@pytest.mark.parametrize("name", ["chrm", GI_NAME])
def test_records_on_such_a_contig_are_read_without_a_header_line(tmp_path: Path, name: str) -> None:
    path = tmp_path / "s.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"{name}\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"
    )
    assert VCFAdapter(BUNDLED_RCRS).extract_profile(str(path)).get_allele(73) == "G"


def test_names_in_another_case_are_candidates() -> None:
    assert mtdna_candidates({"chr1": 1000, "chrm": 16569}, by_length=False) == ["chrm"]
    assert mtdna_candidates({GI_NAME: 16569}, by_length=False) == [GI_NAME]
