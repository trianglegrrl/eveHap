"""scripts/benchmark.py (TASKS.md R1): it splits inputs between workers without losing or
repeating a sample, and compares runs on the call alone."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pysam
import pytest

# Loaded by path: scripts/ is not a package, and mypy reads it as top-level modules
_SPEC = importlib.util.spec_from_file_location(
    "benchmark", Path(__file__).parent.parent / "scripts" / "benchmark.py"
)
assert _SPEC is not None and _SPEC.loader is not None
benchmark = importlib.util.module_from_spec(_SPEC)
sys.modules["benchmark"] = benchmark  # dataclasses look their module up by name
_SPEC.loader.exec_module(benchmark)
calls, chunks, differing = benchmark.calls, benchmark.chunks, benchmark.differing
fasta_records, split_fasta, split_vcf = (
    benchmark.fasta_records,
    benchmark.split_fasta,
    benchmark.split_vcf,
)

VCF = """##fileformat=VCFv4.2
##contig=<ID=chrM,length=16569>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc
chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\t0\t1
chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT\t1\t1\t0
"""


def test_chunks_deal_every_item_once_in_order() -> None:
    assert chunks(list("abcdefg"), 3) == [["a", "b", "c"], ["d", "e"], ["f", "g"]]


def test_chunks_make_no_empty_list_for_more_workers_than_items() -> None:
    assert chunks(["a", "b"], 20) == [["a"], ["b"]]


def test_split_vcf_gives_each_part_its_samples(tmp_path: Path) -> None:
    source = tmp_path / "all.vcf"
    source.write_text(VCF)
    parts = split_vcf(source, 2, tmp_path)
    samples = [list(pysam.VariantFile(str(p)).header.samples) for p in parts]
    assert samples == [["a", "b"], ["c"]]


def test_split_vcf_keeps_every_record(tmp_path: Path) -> None:
    source = tmp_path / "all.vcf"
    source.write_text(VCF)
    part = split_vcf(source, 2, tmp_path)[1]
    genotypes = [r.samples["c"]["GT"] for r in pysam.VariantFile(str(part))]
    assert genotypes == [(1,), (0,)]


def test_split_fasta_keeps_every_record_once(tmp_path: Path) -> None:
    source = tmp_path / "all.fasta"
    source.write_text(">x\nACGT\n>y\nGG\n>z\nT\n")
    parts = split_fasta(source, 2, tmp_path)
    assert [r for p in parts for r in fasta_records(p)] == [">x\nACGT\n", ">y\nGG\n", ">z\nT\n"]


def write_rows(path: Path, rows: list[str]) -> Path:
    path.write_text("input\tsample_id\thaplogroup\ttied_nodes\tevehap_version\n" + "".join(rows))
    return path


def test_calls_leave_out_input_and_provenance(tmp_path: Path) -> None:
    one = write_rows(tmp_path / "1.tsv", ["p1.vcf\ta\tH2a\t1\t1.3.0\n"])
    two = write_rows(tmp_path / "2.tsv", ["all.vcf\ta\tH2a\t1\t1.3.1\n"])
    assert differing(calls([one]), calls([two])) == 0


def test_differing_counts_a_changed_call_and_a_missing_sample(tmp_path: Path) -> None:
    one = write_rows(tmp_path / "1.tsv", ["x\ta\tH2a\t1\tv\n", "x\tb\tL3\t1\tv\n"])
    two = write_rows(tmp_path / "2.tsv", ["x\ta\tH2a2\t1\tv\n"])
    assert differing(calls([one]), calls([two])) == 2


def test_calls_refuse_a_sample_seen_twice(tmp_path: Path) -> None:
    one = write_rows(tmp_path / "1.tsv", ["x\ta\tH2a\t1\tv\n"])
    with pytest.raises(SystemExit, match="sample a twice"):
        calls([one, one])
