"""``coverage`` means one thing for every input (TASKS.md G3).

It was positions/16,569 for BAM and FASTA, 1.0 for any VCF and variants/16,569 for HSD.
Now it is the share of the 16,569 rCRS positions the input gives a base or deletion for,
as the adapter read it; a variant-only VCF, which cannot say, reports none. The share of
the call's own defining sites seen is ``path_observed / path_sites`` (G2).
"""

from __future__ import annotations

import json
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from evehap.output.result import format_coverage
from tests.test_adapters.test_bam_consensus import _bam
from tests.truth.haplotype import haplotype
from tests.truth.writers import haplotype_records, write_fasta, write_vcf

GENOME = 16569
#: rCRS's own N
RCRS_N = 1


def _row(path: Path) -> dict:
    result = CliRunner().invoke(main, ["classify", str(path), "-q", "--output-format", "json"])
    assert result.exit_code == 0, result.output
    rows: list[dict] = json.loads(result.stdout)
    (row,) = rows
    return row


def _coverage(positions: int) -> float:
    return float(format_coverage(positions / GENOME))


def test_fasta_counts_the_bases_it_shows(tmp_path: Path) -> None:
    """Not an N, and not an ambiguity code (left out, AMBIGUOUS_BASE)."""
    sequence = list(rcrs_sequence())
    sequence[5000:6000] = "N" * 1000
    sequence[8000] = "R"
    path = write_fasta(tmp_path / "s.fasta", [("s", "".join(sequence))])
    assert _row(path)["coverage_fraction"] == _coverage(GENOME - 1000 - 1 - RCRS_N)


def test_bam_counts_the_positions_its_reads_call(tmp_path: Path) -> None:
    """Two 100-base reads that disagree at one site: 99 positions; the mixed one is not."""
    assert _row(Path(_bam(tmp_path / "r.bam", "AG")))["coverage_fraction"] == _coverage(99)


def test_hsd_counts_its_range_and_the_polys_listed_outside_it(tmp_path: Path) -> None:
    """Haplogrep reads a listed poly as observed wherever it is: 73G adds one position."""
    path = tmp_path / "s.hsd"
    path.write_text("s\t16024-16569\t?\t16069T\t16126C\t73G\n")
    assert _row(path)["coverage_fraction"] == _coverage(16569 - 16024 + 1 + 1)


def test_a_variant_only_vcf_reports_no_coverage(tmp_path: Path) -> None:
    path = write_vcf(tmp_path / "s.vcf", ["s"], haplotype_records(haplotype("rcrs", "J1c2f")))
    row = _row(path)
    assert row["coverage_fraction"] is None
    assert row["path_observed"] == row["path_sites"]  # assumed reference where unlisted
