"""Output details (TASKS.md G7).

A sample id starting with ``=``, ``+``, ``-`` or ``@`` reached a TSV opened in a
spreadsheet as a formula; ``info`` on a VCF printed "Positions covered: 30" beside
"Coverage: unknown"; an ``NA`` row from reads left its depth empty.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.output.result import HaplogroupResult
from tests.truth.haplotype import haplotype
from tests.truth.writers import haplotype_records, write_vcf

NA_BAM = Path(__file__).parent / "fixtures" / "ERR1341819.chrM.bam"


def _tsv_fields(result: HaplogroupResult) -> dict:
    header = HaplogroupResult.tsv_header().split("\t")
    return dict(zip(header, result.to_tsv_row().split("\t"), strict=True))


@pytest.mark.parametrize("name", ["=1+1", "@SUM(A1)", "+cmd|'/C calc'!A0", "-2+(3)", "=x"])
def test_a_field_a_spreadsheet_would_run_is_quoted(name: str) -> None:
    fields = _tsv_fields(HaplogroupResult(sample_id=name, haplogroup="H1", input=name))
    assert fields["sample_id"] == fields["input"] == f"'{name}"


@pytest.mark.parametrize("name", ["-1", "-x", "+ctrl", "+1.5", "-sample_2"])
def test_a_name_starting_with_a_sign_but_no_formula_is_kept(name: str) -> None:
    """Quoting -1 or +ctrl broke joins on sample_id; a spreadsheet does not run them as
    anything but a number or text."""
    fields = _tsv_fields(HaplogroupResult(sample_id=name, haplogroup="H1", input=name))
    assert fields["sample_id"] == fields["input"] == name


def test_json_keeps_the_name_as_it_is() -> None:
    assert HaplogroupResult(sample_id="=1+1", haplogroup="H1").to_dict()["sample_id"] == "=1+1"


def test_other_fields_are_not_quoted() -> None:
    fields = _tsv_fields(HaplogroupResult(sample_id="s-1", haplogroup="L3'4'6"))
    assert fields["sample_id"] == "s-1"
    assert fields["haplogroup"] == "L3'4'6"


def test_info_on_a_vcf_does_not_call_its_records_coverage(tmp_path: Path) -> None:
    path = write_vcf(tmp_path / "s.vcf", ["s"], haplotype_records(haplotype("rcrs", "J1c2f")))
    lines = CliRunner().invoke(main, ["info", str(path)]).stdout.splitlines()
    assert not any(line.startswith("Positions covered") for line in lines)
    assert any(line.startswith("Positions with a record: ") for line in lines)
    assert "Coverage: unknown (variant-only VCF)" in lines


def test_a_no_call_from_reads_reports_its_depth() -> None:
    result = CliRunner().invoke(main, ["classify", str(NA_BAM), "-q", "--output-format", "json"])
    (row,) = json.loads(result.stdout)
    assert row["haplogroup"] == "NA"
    assert row["mean_depth"] is not None
    assert row["mean_depth"] > 0
