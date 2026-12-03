"""How the VCF adapter reads its input, through the CLI (TASKS.md A2)."""

from __future__ import annotations

from pathlib import Path

import pytest

from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import VcfRecord, haplotype_records, index_vcf, write_vcf

TRUTH = "J1c2"


def _records(contig: str = "chrM", genotype: str = "1") -> list:
    hap = all_haplotypes("rcrs")[TRUTH]
    return [
        VcfRecord(r.pos, r.ref, r.alt, (genotype,), contig=contig) for r in haplotype_records(hap)
    ]


def _three_forms(tmp_path: Path, records: list, contigs: tuple) -> list:
    plain = write_vcf(tmp_path / "plain.vcf", ("s",), records, contigs=contigs)
    bgzipped = write_vcf(tmp_path / "bgz.vcf.gz", ("s",), records, contigs=contigs)
    indexed = index_vcf(write_vcf(tmp_path / "idx.vcf.gz", ("s",), records, contigs=contigs))
    return [plain, bgzipped, indexed]


def test_plain_bgzipped_and_indexed_forms_give_identical_output(tmp_path):
    records = _records() + [VcfRecord(100, "G", "A", ("1",), contig="chr1")]
    paths = _three_forms(tmp_path, records, ("chrM", "chr1"))
    runs = [classify([path], "rcrs") for path in paths]
    assert [run.exit_code for run in runs] == [0, 0, 0]
    assert len({run.stdout for run in runs}) == 1, [run.stdout for run in runs]
    assert runs[0].rows[0].haplogroup == TRUTH


@pytest.mark.parametrize("contig", ["MT", "rCRS", "NC_012920.1"])
def test_other_mtdna_contig_names_are_read(tmp_path, contig):
    path = write_vcf(tmp_path / "s.vcf", ("s",), _records(contig), contigs=(contig,))
    run = classify([path], "rcrs")
    assert run.exit_code == 0, run.stderr
    assert run.rows[0].haplogroup == TRUTH


def test_header_without_contig_lines_is_matched_by_record_name(tmp_path):
    path = write_vcf(tmp_path / "s.vcf", ("s",), _records("MT"), contigs=())
    run = classify([path], "rcrs")
    assert run.exit_code == 0, run.stderr
    assert run.rows[0].haplogroup == TRUTH


@pytest.mark.parametrize("indexed", [False, True])
def test_header_without_an_mtdna_contig_is_an_error(tmp_path, indexed):
    path = write_vcf(tmp_path / "s.vcf.gz", ("s",), _records("chr1"), contigs=("chr1",))
    if indexed:
        index_vcf(path)
    run = classify([path], "rcrs")
    assert run.exit_code != 0
    assert run.rows == ()
    assert "No mtDNA contig" in run.stderr


def test_records_on_no_mtdna_contig_without_header_contigs_is_an_error(tmp_path):
    path = write_vcf(tmp_path / "s.vcf", ("s",), _records("chr1"), contigs=())
    run = classify([path], "rcrs")
    assert run.exit_code != 0
    assert run.rows == ()
    assert "No mtDNA records" in run.stderr


def test_requested_sample_missing_is_an_error(tmp_path):
    path = write_vcf(tmp_path / "s.vcf", ("s",), _records())
    run = classify([path], "rcrs", ["--sample-id", "other"])
    assert run.exit_code != 0
    assert run.rows == ()
    assert "not found" in run.stderr
