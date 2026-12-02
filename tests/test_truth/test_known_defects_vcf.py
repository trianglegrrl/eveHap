"""One strict expected-failure test per known wrong VCF result (TASKS.md A2-A4, A8, A10, A13, B3).

Each asserts the correct behaviour, so it fails today; the fix flips it to XPASS, which strict
mode reports as a failure until the marker is removed.
"""

from __future__ import annotations

from typing import Sequence

import pytest

from tests.truth.cli import CallRow, classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import (
    VcfRecord,
    haplotype_records,
    index_vcf,
    left_aligned_deletion,
    variant_alleles,
    write_indexed_vcf,
    write_vcf,
)

TRUTH = "J1c2"


def only_row(paths: Sequence, tree_type: str = "rcrs") -> CallRow:
    run = classify(paths, tree_type)
    assert len(run.rows) == 1, run.stdout + run.stderr
    return run.rows[0]


def rcrs_haplotype(node: str):
    return all_haplotypes("rcrs")[node]


@pytest.mark.xfail(strict=True, reason="TASKS.md A2: plain .vcf is read as all-reference (H77)")
def test_plain_vcf_gives_the_indexed_call(tmp_path):
    path = write_vcf(tmp_path / "s.vcf", ("s",), haplotype_records(rcrs_haplotype(TRUTH)))
    assert only_row([path]).haplogroup == TRUTH


@pytest.mark.xfail(strict=True, reason="TASKS.md A2: unindexed .vcf.gz is read as all-reference")
def test_unindexed_vcf_gz_gives_the_indexed_call(tmp_path):
    path = write_vcf(tmp_path / "s.vcf.gz", ("s",), haplotype_records(rcrs_haplotype(TRUTH)))
    assert only_row([path]).haplogroup == TRUTH


def test_indexed_vcf_control_is_called_correctly(tmp_path):
    """Control for the A2 tests: the same records, indexed, are called correctly today."""
    path = write_indexed_vcf(tmp_path / "s.vcf.gz", "s", rcrs_haplotype(TRUTH))
    assert only_row([path]).haplogroup == TRUTH


@pytest.mark.xfail(strict=True, reason="TASKS.md A3: an all-./. sample is read as rCRS (H77)")
def test_all_no_call_vcf_is_not_called(tmp_path):
    records = [
        VcfRecord(r.pos, r.ref, r.alt, ("./.",)) for r in haplotype_records(rcrs_haplotype(TRUTH))
    ]
    path = index_vcf(write_vcf(tmp_path / "s.vcf.gz", ("s",), records))
    assert only_row([path]).haplogroup == "NA"


@pytest.mark.xfail(strict=True, reason="TASKS.md A3: a VCF with no chrM records is read as rCRS")
def test_vcf_without_chrm_records_is_not_called(tmp_path):
    records = [
        VcfRecord(r.pos, r.ref, r.alt, ("1",), contig="chr1")
        for r in haplotype_records(rcrs_haplotype(TRUTH))
    ]
    path = write_vcf(tmp_path / "s.vcf.gz", ("s",), records, contigs=("chrM", "chr1"))
    assert only_row([index_vcf(path)]).haplogroup == "NA"


def _u5a1a1_with_j1c2_extras(extra_genotype: str, extra_filter: str, fmt: str):
    """U5a1a1 homoplasmic, plus the J1c2 variants U5a1a1 lacks as minor or filtered records."""
    u5 = rcrs_haplotype("U5a1a1")
    own = frozenset(pos for pos, _ in u5.substitutions)
    major = "1/1:0,1000" if fmt == "GT:AD" else "1"
    records = [VcfRecord(r.pos, r.ref, r.alt, (major,), format=fmt) for r in haplotype_records(u5)]
    extras = [
        VcfRecord(pos, ref, alt, (extra_genotype,), filter=extra_filter, format=fmt)
        for pos, ref, alt in variant_alleles(rcrs_haplotype(TRUTH))
        if pos not in own
    ]
    assert extras
    return records + extras


@pytest.mark.xfail(strict=True, reason="TASKS.md A4: a 3% ALT allele (AD 970,30) becomes the call")
def test_minor_alt_alleles_do_not_change_the_call(tmp_path):
    records = _u5a1a1_with_j1c2_extras("0/1:970,30", "PASS", "GT:AD")
    path = index_vcf(write_vcf(tmp_path / "s.vcf.gz", ("s",), records))
    assert only_row([path]).haplogroup == "U5a1a1"


@pytest.mark.xfail(strict=True, reason="TASKS.md A4: FILTER is never read; LowQual ALTs are used")
def test_lowqual_records_are_ignored(tmp_path):
    records = _u5a1a1_with_j1c2_extras("1", "LowQual", "GT")
    path = index_vcf(write_vcf(tmp_path / "s.vcf.gz", ("s",), records))
    assert only_row([path]).haplogroup == "U5a1a1"


@pytest.mark.xfail(strict=True, reason="TASKS.md A8: back mutations are dropped; parent is called")
@pytest.mark.parametrize(
    ("tree_type", "node"),
    [("rcrs", "V+@72"), ("rsrs", "T2e1a1b")],  # own branches: 72C!, 16189T!
)
def test_node_defined_by_a_back_mutation_is_recovered(tmp_path, tree_type, node):
    path = write_indexed_vcf(tmp_path / "s.vcf.gz", "s", all_haplotypes(tree_type)[node])
    assert only_row([path], tree_type).haplogroup == node


@pytest.mark.xfail(strict=True, reason="TASKS.md A10: insertion matched on its anchor base")
@pytest.mark.parametrize(
    ("tree_type", "node"),
    # children defined by an insertion alone: C4a'b'c (2232.1A), H1c15 (12310.1A)
    [("rcrs", "C4"), ("rcrs", "H1c"), ("rsrs", "C4"), ("rsrs", "H1c")],
)
def test_parent_of_insertion_defined_node_is_called_as_itself(tmp_path, tree_type, node):
    path = write_indexed_vcf(tmp_path / "s.vcf.gz", "s", all_haplotypes(tree_type)[node])
    assert only_row([path], tree_type).haplogroup == node


@pytest.mark.xfail(strict=True, reason="TASKS.md A13: a left-aligned 8281-8289d is not B4")
@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_left_aligned_b4_deletion_is_still_b4(tmp_path, tree_type):
    hap = all_haplotypes(tree_type)["B4"]
    assert hap.deletions == tuple(range(8281, 8290))
    records = [r for r in haplotype_records(hap) if len(r.ref) == len(r.alt)]
    records.append(left_aligned_deletion(8281, 8289))
    path = index_vcf(write_vcf(tmp_path / "s.vcf.gz", ("s",), records))
    assert only_row([path], tree_type).haplogroup == "B4"


@pytest.mark.xfail(strict=True, reason="TASKS.md B3: only the first VCF sample is classified")
def test_two_sample_vcf_gives_two_rows(tmp_path):
    truths = {"a": TRUTH, "b": "H1"}
    genotypes: dict = {}
    for column, node in enumerate(truths.values()):
        for allele in variant_alleles(rcrs_haplotype(node)):
            calls = genotypes.get(allele, ("0", "0"))
            genotypes[allele] = tuple("1" if i == column else g for i, g in enumerate(calls))
    records = [VcfRecord(pos, ref, alt, gts) for (pos, ref, alt), gts in genotypes.items()]
    path = index_vcf(write_vcf(tmp_path / "s.vcf.gz", tuple(truths), records))
    rows = classify([path], "rcrs").rows
    assert {row.sample_id: row.haplogroup for row in rows} == truths
