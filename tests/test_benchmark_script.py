"""scripts/benchmark.py (TASKS.md R1, R4): it splits inputs between workers without losing or
repeating a sample, compares runs on the call alone, and refuses to time a workload in which
no sample was called."""

from __future__ import annotations

import importlib.util
import subprocess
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


# R4: the 1000 Genomes chrMT VCF marks every record FILTER "fa", and evehap skips a record
# that is not PASS unless given --include-filtered. R1's benchmark ran without it, called no
# sample, and reported the time.

#: Every record filtered, as the 1000 Genomes chrMT VCF is
FILTERED_VCF = VCF.replace("PASS", "fa").replace(
    "##FORMAT", '##FILTER=<ID=fa,Description="Fails a filter">\n##FORMAT'
)


def write_calls(path: Path, haplogroups: list[str]) -> Path:
    rows = [f"x\ts{i}\t{h}\t1\tv\n" for i, h in enumerate(haplogroups)]
    return write_rows(path, rows)


def test_evehap_command_puts_its_options_before_the_inputs(tmp_path: Path) -> None:
    command = benchmark.evehap_command(["a.vcf"], tmp_path / "o.tsv", ("--include-filtered",))
    assert command[-2:] == ("--include-filtered", "a.vcf")


def test_evehap_command_takes_no_option_by_default(tmp_path: Path) -> None:
    command = benchmark.evehap_command(["a.vcf"], tmp_path / "o.tsv")
    assert command[-3:] == ("-o", str(tmp_path / "o.tsv"), "a.vcf")


def test_no_calls_counts_the_samples_without_a_haplogroup(tmp_path: Path) -> None:
    output = write_calls(tmp_path / "1.tsv", ["H2a", "NA", "NA"])
    assert benchmark.no_calls([output]) == 2


def test_a_workload_with_no_sample_called_is_refused() -> None:
    with pytest.raises(SystemExit, match="vcf: none of 3 samples was called"):
        benchmark.refuse_if_none_called("vcf", samples=3, uncalled=3)


def test_a_workload_with_some_samples_called_is_timed() -> None:
    benchmark.refuse_if_none_called("vcf", samples=3, uncalled=2)


def test_only_the_vcf_workload_gets_the_vcf_options() -> None:
    args = benchmark.parse(["--out", "o", "--vcf-option=--include-filtered"])
    assert [benchmark.options_for(args, w) for w in ("vcf", "fasta")] == [
        ("--include-filtered",),
        (),
    ]


def run_benchmark(tmp_path: Path, *options: str) -> subprocess.CompletedProcess[str]:
    """The benchmark from the command line on a VCF whose every record is filtered."""
    source = tmp_path / "filtered.vcf"
    source.write_text(FILTERED_VCF)
    script = Path(__file__).parent.parent / "scripts" / "benchmark.py"
    command = [sys.executable, str(script), "--out", str(tmp_path / "out"), "--vcf", str(source)]
    return subprocess.run(
        [*command, "--workers", "1", "--no-profile", *options],
        capture_output=True,
        text=True,
        cwd=Path(__file__).parent.parent,
    )


@pytest.mark.slow
def test_the_benchmark_fails_on_a_vcf_it_called_nothing_from(tmp_path: Path) -> None:
    done = run_benchmark(tmp_path)
    assert "vcf: none of 3 samples was called" in done.stderr


@pytest.mark.slow
def test_the_benchmark_exits_non_zero_on_a_vcf_it_called_nothing_from(tmp_path: Path) -> None:
    assert run_benchmark(tmp_path).returncode != 0


@pytest.mark.slow
def test_the_benchmark_records_no_calls_with_filtered_records_included(tmp_path: Path) -> None:
    run_benchmark(tmp_path, "--vcf-option=--include-filtered")
    rows = (tmp_path / "out" / "timings.tsv").read_text().splitlines()
    by_name = [dict(zip(rows[0].split("\t"), r.split("\t"), strict=True)) for r in rows[1:]]
    vcf = next(row for row in by_name if row["workload"] == "vcf")
    assert (vcf["samples"], vcf["no_calls"]) == ("3", "0")
