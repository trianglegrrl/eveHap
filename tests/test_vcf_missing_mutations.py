"""A variant-only VCF reads a position it has no record for as the reference, for the
report as for the score (TASKS.md G10): a sample on the path to R that lacks 15326G was
called R with ``missing_mutations`` empty, while the score counted 15326G as missing."""

from __future__ import annotations

import json
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import main
from tests.truth.haplotype import haplotype
from tests.truth.writers import VcfRecord, variant_alleles, write_vcf

#: R's state left out of the sample, read as rCRS's A
LEFT_OUT = 15326


def _row(path: Path) -> dict:
    result = CliRunner().invoke(main, ["classify", str(path), "-q", "--output-format", "json"])
    assert result.exit_code == 0, result.output
    row: dict = json.loads(result.stdout)[0]
    return row


def test_an_expected_state_a_vcf_has_no_record_for_is_missing(tmp_path: Path) -> None:
    alleles = [a for a in variant_alleles(haplotype("rcrs", "R")) if a[0] != LEFT_OUT]
    records = [VcfRecord(pos, ref, alt, ("1",)) for pos, ref, alt in alleles]
    row = _row(write_vcf(tmp_path / "r.vcf", ["S1"], records))
    assert row["haplogroup"] == "R"
    assert row["missing_mutations"] == [f"{LEFT_OUT}G"]
    assert f"{LEFT_OUT}G" not in row["found_mutations"]


def test_a_no_call_at_an_expected_state_is_neither_found_nor_missing(tmp_path: Path) -> None:
    alleles = variant_alleles(haplotype("rcrs", "R"))
    records = [
        VcfRecord(pos, ref, alt, ("." if pos == LEFT_OUT else "1",)) for pos, ref, alt in alleles
    ]
    row = _row(write_vcf(tmp_path / "r.vcf", ["S1"], records))
    assert f"{LEFT_OUT}G" not in row["missing_mutations"] + row["found_mutations"]
