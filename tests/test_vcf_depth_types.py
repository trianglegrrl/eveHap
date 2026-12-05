"""A VCF's FORMAT DP is used whether the header declares it Integer or Float (review-u:
a Float DP was dropped without a word, a regression from 0.1.x). A DP that is not a
number (declared String) is ignored, with one warning per file naming the value."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.cli import main

COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
SITES = [(73, "A", "G"), (263, "A", "G"), (750, "A", "G"), (1438, "A", "G")]


def _vcf(tmp_path: Path, dp_type: str, depths: tuple[str, str]) -> Path:
    head = (
        "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        f'##FORMAT=<ID=DP,Number=1,Type={dp_type},Description="Depth">\n'
    )
    records = "".join(
        f"chrM\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT:DP\t1:{depths[0]}\t1:{depths[1]}\n"
        for pos, ref, alt in SITES
    )
    path = tmp_path / "depth.vcf"
    path.write_text(head + COLUMNS + records)
    return path


def _classify(path: Path, output_format: str = "json") -> Result:
    args = ["classify", str(path), "-q", "--output-format", output_format]
    return CliRunner().invoke(main, args)


@pytest.mark.parametrize(
    ("dp_type", "depths", "expected"),
    [("Integer", ("30", "12"), [30.0, 12.0]), ("Float", ("30.5", "12"), [30.5, 12.0])],
)
def test_a_numeric_dp_of_either_type_is_the_depth(
    tmp_path: Path, dp_type: str, depths: tuple[str, str], expected: list
) -> None:
    result = _classify(_vcf(tmp_path, dp_type, depths))
    assert result.exit_code == 0, result.stderr
    assert [row["mean_depth"] for row in json.loads(result.stdout)] == expected
    assert result.stderr == ""


def test_a_float_dp_prints_in_the_tsv_depth_column(tmp_path: Path) -> None:
    lines = _classify(_vcf(tmp_path, "Float", ("30.5", "12")), "tsv").stdout.splitlines()
    header, *rows = (line.split("\t") for line in lines)
    assert [row[header.index("depth")] for row in rows] == ["30.50", "12.00"]


def test_a_dp_that_is_not_a_number_is_ignored_with_one_warning(tmp_path: Path) -> None:
    result = _classify(_vcf(tmp_path, "String", ("deep", "high")))
    assert result.exit_code == 0, result.stderr
    rows = json.loads(result.stdout)
    assert [(row["status"], row["mean_depth"]) for row in rows] == [("ok", None), ("ok", None)]
    warnings = [line for line in result.stderr.splitlines() if "DP" in line]
    assert len(warnings) == 1
    assert "'deep'" in warnings[0] and "not one number" in warnings[0]
    assert "Type=String" in warnings[0]
    assert "depth.vcf" in warnings[0]
