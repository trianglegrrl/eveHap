"""How the VCF adapter reads its input, through the CLI (TASKS.md A2)."""

from __future__ import annotations

import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import pysam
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
    # Identical but for each row's input, its own path
    rows = {tuple(replace(row, input="") for row in run.rows) for run in runs}
    assert len(rows) == 1, [run.stdout for run in runs]
    assert runs[0].rows[0].haplogroup == TRUTH


@pytest.mark.parametrize("contig", ["MT", "rCRS", "NC_012920.1", "chrMT", "M"])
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
    assert [row.status for row in run.rows] == ["error"]  # its row says why (B6)
    assert "no mtDNA contig" in run.stderr


def test_records_on_no_mtdna_contig_without_header_contigs_is_an_error(tmp_path):
    path = write_vcf(tmp_path / "s.vcf", ("s",), _records("chr1"), contigs=())
    run = classify([path], "rcrs")
    assert run.exit_code != 0
    assert [row.status for row in run.rows] == ["error"]  # its row says why (B6)
    assert "no mtDNA contig" in run.stderr


def test_requested_sample_missing_is_an_error(tmp_path):
    path = write_vcf(tmp_path / "s.vcf", ("s",), _records())
    run = classify([path], "rcrs", ["--sample-id", "other"])
    assert run.exit_code != 0
    assert [row.status for row in run.rows] == ["error"]  # its row says why (B6)
    assert "not found" in run.stderr


def _write_raw_vcf(path: Path, lines: list, contig_length: int = 16569) -> Path:
    header = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=chrM,length={contig_length}>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts",
    ]
    rows = [f"chrM\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}" for pos, ref, alt, gt in lines]
    path.write_text("\n".join(header + rows) + "\n")
    return path


def _truth_lines() -> list:
    return [(r.pos, r.ref, r.alt, "1") for r in _records()]


# Records outside rCRS 1-16569: before the genome, after it, and a deletion running past it
OUT_OF_RANGE = [
    (0, "N", "A", "1"),
    (16600, "G", "A", "1"),
    (16601, "G", "A", "./."),
    (16565, "CACGATG", "C", "1"),
]


def test_out_of_range_records_are_skipped_counted_and_warned(tmp_path):
    path = _write_raw_vcf(tmp_path / "s.vcf", sorted(_truth_lines() + OUT_OF_RANGE))
    run = classify([path], "rcrs")
    assert run.exit_code == 0, run.stderr
    row = run.rows[0]
    assert row.haplogroup == TRUTH
    assert "OUT_OF_RANGE_RECORDS" in row.warnings.split(";")


def test_out_of_range_records_leave_the_profile_alone(tmp_path):
    from evehap.adapters.vcf import VCFAdapter
    from evehap.cli import BUNDLED_REFERENCE

    path = _write_raw_vcf(tmp_path / "s.vcf", sorted(_truth_lines() + OUT_OF_RANGE))
    profile = VCFAdapter(str(BUNDLED_REFERENCE)).extract_profile(str(path))
    assert profile.metadata["vcf_out_of_range_records"] == len(OUT_OF_RANGE)
    assert not profile.unobserved_positions
    assert all(1 <= pos <= 16569 for pos in profile.observations)
    assert profile.metadata["vcf_called_records"] == len(_truth_lines())


def test_in_range_vcf_has_no_out_of_range_warning(tmp_path):
    path = _write_raw_vcf(tmp_path / "s.vcf", _truth_lines())
    assert "OUT_OF_RANGE_RECORDS" not in classify([path], "rcrs").rows[0].warnings


@pytest.mark.parametrize("length", [16571, 16568])
def test_mtdna_contig_of_another_length_is_an_error(tmp_path, length):
    path = _write_raw_vcf(tmp_path / "s.vcf", _truth_lines(), contig_length=length)
    run = classify([path], "rcrs")
    assert run.exit_code != 0
    assert [row.status for row in run.rows] == ["error"]  # its row says why (B6)
    assert str(length) in run.stderr
    assert "NC_001807" in run.stderr
    assert "rCRS" in run.stderr


@pytest.mark.parametrize("name", ["s.vcf", "s.vcf.gz"])
def test_mtdna_records_missing_from_declared_contigs_are_matched_by_name(tmp_path, name):
    path = write_vcf(tmp_path / name, ("s",), _records("chrM"), contigs=("chr1",))
    run = classify([path], "rcrs")
    assert run.exit_code == 0, run.stderr
    assert run.rows[0].haplogroup == TRUTH


def test_declared_contigs_without_mtdna_and_no_records_is_an_error(tmp_path):
    path = write_vcf(tmp_path / "s.vcf", ("s",), [], contigs=("chr1",))
    run = classify([path], "rcrs")
    assert run.exit_code != 0
    assert "no mtDNA contig" in run.stderr


def test_csi_index_is_used(tmp_path):
    path = write_vcf(tmp_path / "s.vcf.gz", ("s",), _records())
    pysam.tabix_index(str(path), preset="vcf", force=True, keep_original=True, csi=True)
    assert Path(f"{path}.csi").exists()
    assert not Path(f"{path}.tbi").exists()
    run = classify([path], "rcrs")
    assert run.exit_code == 0, run.stderr
    assert run.rows[0].haplogroup == TRUTH


def _bcf(tmp_path: Path) -> Path:
    vcf = write_vcf(tmp_path / "s.vcf", ("s",), _records())
    bcf = tmp_path / "s.bcf"
    with pysam.VariantFile(str(vcf)) as source:
        with pysam.VariantFile(str(bcf), "wb", header=source.header) as sink:
            for record in source:
                sink.write(record)
    return bcf


def _bgz(tmp_path: Path) -> Path:
    path = write_vcf(tmp_path / "s.vcf.gz", ("s",), _records())
    return path.rename(tmp_path / "s.vcf.bgz")


@pytest.mark.parametrize(("write", "suffix"), [(_bcf, ".bcf"), (_bgz, ".vcf.bgz")])
def test_bcf_and_vcf_bgz_are_detected_and_read(tmp_path, write, suffix):
    from evehap.cli import detect_format

    path = write(tmp_path)
    assert path.name.endswith(suffix)
    assert detect_format(str(path)) == "vcf"
    run = classify([path], "rcrs")
    assert run.exit_code == 0, run.stderr
    assert run.rows[0].haplogroup == TRUTH


def _run_cli(path: Path) -> subprocess.CompletedProcess:
    """Run the CLI in a child process: htslib writes to the real stderr, not click's."""
    code = "from evehap.cli import main; main()"
    args = [sys.executable, "-c", code, "classify", str(path), "--tree-type", "rcrs", "-q"]
    return subprocess.run(args, capture_output=True, text=True, check=False)


@pytest.mark.parametrize(
    "write", [_bcf, lambda tmp: write_vcf(tmp / "s.vcf.gz", ("s",), _records())]
)
def test_unindexed_compressed_vcf_prints_no_index_error(tmp_path, write):
    result = _run_cli(write(tmp_path))
    assert result.returncode == 0, result.stderr
    assert TRUTH in result.stdout
    assert "idx_find_and_load" not in result.stderr
    assert result.stderr == ""


def test_htslib_verbosity_is_restored(tmp_path):
    from evehap.adapters.vcf import VCFAdapter
    from evehap.cli import BUNDLED_REFERENCE

    path = write_vcf(tmp_path / "s.vcf.gz", ("s",), _records())
    before = pysam.get_verbosity()
    VCFAdapter(str(BUNDLED_REFERENCE)).extract_profile(str(path))
    VCFAdapter(str(BUNDLED_REFERENCE)).list_samples(str(path))
    assert pysam.get_verbosity() == before


def test_a_corrupt_compressed_vcf_is_still_an_error(tmp_path):
    path = write_vcf(tmp_path / "s.vcf.gz", ("s",), _records())
    path.write_bytes(path.read_bytes()[:40])
    result = _run_cli(path)
    assert result.returncode != 0
    assert "Error" in result.stderr
