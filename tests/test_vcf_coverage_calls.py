"""gVCF blocks and a callable-regions BED from the command line, on both bundled trees
(TASKS.md H1). The expected calls are the tree's own nodes: a haplotype written from the
tree's path to a node is that node's sequence."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.adapters import vcf_coverage
from evehap.cli import main
from evehap.core.profile import MTDNA_LENGTH
from evehap.output.result import QC_WARNINGS
from tests.gvcf import Line, block, blocks_except, ref_span, write_bed, write_gvcf
from tests.truth.haplotype import haplotype
from tests.truth.writers import VcfRecord, haplotype_records, write_fasta, write_vcf

TREES = ("rcrs", "rsrs")
#: A node with substitutions, an insertion and a deletion on its path on both trees
NODE = "J1c2"
SUBSTITUTION = re.compile(r"^(\d+)([ACGT])$")


def _run(*args: str) -> Result:
    return CliRunner().invoke(main, ["classify", "-q", *args])


def _row(*args: str) -> dict:
    result = _run("--output-format", "json", *args)
    assert result.exit_code == 0, result.output
    row: dict = json.loads(result.stdout)[0]
    return row


def _lines(tree: str, left_out: int | None = None) -> list[Line]:
    """NODE's records as 1/1 gVCF lines, and blocks over every other position; the
    record at ``left_out`` and its position are left out."""
    records = [
        Line(r.pos, r.ref, r.alt, ("1/1",))
        for r in haplotype_records(haplotype(tree, NODE))
        if r.pos != left_out
    ]
    spanned = set().union(*(ref_span(line) for line in records))
    skip = spanned | ({left_out} if left_out else set())
    return [*records, *blocks_except(skip)]


def _gvcf(tmp_path: Path, tree: str, left_out: int | None = None) -> str:
    return str(write_gvcf(tmp_path / "s.g.vcf", ("S1",), _lines(tree, left_out)))


@pytest.mark.parametrize("tree", TREES)
def test_a_complete_gvcf_is_called_as_its_node(tmp_path: Path, tree: str) -> None:
    row = _row(_gvcf(tmp_path, tree), "--tree-type", tree)
    assert row["haplogroup"] == NODE


@pytest.mark.parametrize("tree", TREES)
def test_a_complete_gvcf_reports_full_coverage(tmp_path: Path, tree: str) -> None:
    row = _row(_gvcf(tmp_path, tree), "--tree-type", tree)
    assert row["coverage_fraction"] == 1.0


_LEFT_OUT: dict[str, tuple[int, str]] = {}


def _left_out_state(tmp_path: Path, tree: str) -> tuple[int, str]:
    """A substitution the complete gVCF's call is found to carry, (position, name)."""
    if tree not in _LEFT_OUT:
        _LEFT_OUT[tree] = _found_state(tmp_path / "complete", tree)
    return _LEFT_OUT[tree]


def _found_state(directory: Path, tree: str) -> tuple[int, str]:
    directory.mkdir()
    found = _row(_gvcf(directory, tree), "--tree-type", tree)["found_mutations"]
    names = [n for n in found if SUBSTITUTION.match(n)]
    subs = set(haplotype(tree, NODE).substitutions)
    for name in names:
        match = SUBSTITUTION.match(name)
        assert match is not None
        if (int(match.group(1)), match.group(2)) in subs:
            return int(match.group(1)), name
    raise AssertionError(f"no substitution of {NODE} among {found}")


@pytest.mark.parametrize("tree", TREES)
def test_a_state_in_no_block_is_not_missing(tmp_path: Path, tree: str) -> None:
    """Without a block or a record, the position is unobserved, not read as the reference
    (where a plain VCF reads it so, and lists the state as missing, TASKS.md G10)."""
    position, name = _left_out_state(tmp_path, tree)
    row = _row(_gvcf(tmp_path, tree, position), "--tree-type", tree)
    assert name not in row["missing_mutations"]


@pytest.mark.parametrize("tree", TREES)
def test_a_state_in_no_block_is_not_found(tmp_path: Path, tree: str) -> None:
    position, name = _left_out_state(tmp_path, tree)
    row = _row(_gvcf(tmp_path, tree, position), "--tree-type", tree)
    assert name not in row["found_mutations"]


@pytest.mark.parametrize("tree", TREES)
def test_the_same_state_left_out_of_a_plain_vcf_is_missing(tmp_path: Path, tree: str) -> None:
    """The contrast: a plain VCF reads the unlisted position as the reference."""
    position, name = _left_out_state(tmp_path, tree)
    records = [r for r in haplotype_records(haplotype(tree, NODE)) if r.pos != position]
    vcf = write_vcf(tmp_path / "p.vcf", ["S1"], records)
    assert name in _row(str(vcf), "--tree-type", tree)["missing_mutations"]


@pytest.mark.parametrize("tree", TREES)
def test_a_gvcf_of_no_called_block_is_na_with_no_data(tmp_path: Path, tree: str) -> None:
    path = write_gvcf(tmp_path / "s.g.vcf", ("S1",), [block(1, MTDNA_LENGTH, ("./.:0:0:0",))])
    row = _row(str(path), "--tree-type", tree)
    assert row["warnings"] == ["NO_DATA"]


def test_the_text_output_prints_a_gvcfs_coverage(tmp_path: Path) -> None:
    path = write_gvcf(tmp_path / "s.g.vcf", ("S1",), [block(1, 8000)])
    result = _run("--output-format", "text", str(path))
    assert f"Coverage: {8000 / MTDNA_LENGTH:.5f}" in result.stdout


def test_info_counts_a_gvcfs_blocks_as_covered(tmp_path: Path) -> None:
    path = write_gvcf(tmp_path / "s.g.vcf", ("S1",), [block(1, 8000)])
    result = CliRunner().invoke(main, ["info", str(path)])
    assert "Positions covered: 8,000" in result.stdout


# ---------------------------------------------------------------- --callable-bed


def _plain(tmp_path: Path, tree: str) -> str:
    records = haplotype_records(haplotype(tree, NODE))
    return str(write_vcf(tmp_path / "p.vcf", ["S1"], records))


def _whole_bed(tmp_path: Path) -> str:
    return str(write_bed(tmp_path / "c.bed", [("chrM", 0, MTDNA_LENGTH)]))


@pytest.mark.parametrize("tree", TREES)
def test_a_plain_vcf_with_a_whole_genome_bed_is_called_as_its_node(
    tmp_path: Path, tree: str
) -> None:
    bed = _whole_bed(tmp_path)
    row = _row(_plain(tmp_path, tree), "--tree-type", tree, "--callable-bed", bed)
    assert row["haplogroup"] == NODE


@pytest.mark.parametrize("tree", TREES)
def test_a_plain_vcf_with_a_bed_reports_its_coverage(tmp_path: Path, tree: str) -> None:
    bed = _whole_bed(tmp_path)
    row = _row(_plain(tmp_path, tree), "--tree-type", tree, "--callable-bed", bed)
    assert row["coverage_fraction"] == 1.0


@pytest.mark.parametrize("tree", TREES)
def test_a_state_outside_the_bed_is_not_missing(tmp_path: Path, tree: str) -> None:
    position, name = _left_out_state(tmp_path, tree)
    records = [r for r in haplotype_records(haplotype(tree, NODE)) if r.pos != position]
    vcf = write_vcf(tmp_path / "p.vcf", ["S1"], records)
    intervals = [("chrM", 0, position - 1), ("chrM", position, MTDNA_LENGTH)]
    bed = write_bed(tmp_path / "c.bed", intervals)
    row = _row(str(vcf), "--tree-type", tree, "--callable-bed", str(bed))
    assert name not in row["missing_mutations"]


def test_the_bed_is_named_in_the_provenance(tmp_path: Path) -> None:
    bed = _whole_bed(tmp_path)
    row = _row(_plain(tmp_path, "rcrs"), "--callable-bed", bed)
    assert f"callable_bed={bed}" in row["provenance"]["options"]


def test_a_run_without_a_bed_does_not_name_one(tmp_path: Path) -> None:
    row = _row(_plain(tmp_path, "rcrs"))
    assert "callable_bed" not in row["provenance"]["options"]


def test_a_bed_with_a_non_vcf_input_is_refused(tmp_path: Path) -> None:
    fasta = write_fasta(tmp_path / "s.fasta", [("S1", "ACGT" * 10)])
    result = _run(str(fasta), "--callable-bed", _whole_bed(tmp_path))
    assert result.exit_code == 2


def test_a_bed_with_no_mtdna_interval_is_refused(tmp_path: Path) -> None:
    bed = write_bed(tmp_path / "c.bed", [("chr1", 0, 100)])
    result = _run(_plain(tmp_path, "rcrs"), "--callable-bed", str(bed))
    assert result.exit_code == 2


def test_the_refusal_says_why(tmp_path: Path) -> None:
    bed = write_bed(tmp_path / "c.bed", [("chr1", 0, 100)])
    result = _run(_plain(tmp_path, "rcrs"), "--callable-bed", str(bed))
    assert "no interval on the mtDNA" in result.output


def test_a_bed_with_no_called_record_in_it_gives_no_called_records(tmp_path: Path) -> None:
    vcf = write_vcf(tmp_path / "p.vcf", ["S1"], [VcfRecord(16519, "T", "C", ("1",))])
    bed = write_bed(tmp_path / "c.bed", [("chrM", 0, 8000)])
    assert _row(str(vcf), "--callable-bed", str(bed))["warnings"] == ["NO_CALLED_RECORDS"]


def test_no_called_records_says_a_bed_does_not_stand_in_for_a_gvcf() -> None:
    assert "callable-regions BED does not" in QC_WARNINGS["NO_CALLED_RECORDS"]


def test_the_bed_is_read_once_per_run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    reads = []
    original = vcf_coverage.text_lines

    def counted(path: str):
        reads.append(path)
        return original(path)

    monkeypatch.setattr(vcf_coverage, "text_lines", counted)
    first = _plain(tmp_path, "rcrs")
    second = str(write_vcf(tmp_path / "q.vcf", ["S2"], [VcfRecord(73, "A", "G", ("1",))]))
    _row(first, second, "--callable-bed", _whole_bed(tmp_path))
    assert len(reads) == 1
