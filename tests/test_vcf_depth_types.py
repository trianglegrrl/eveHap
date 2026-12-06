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
    assert "'deep'" in warnings[0] and "is not a depth" in warnings[0]
    assert "Type=String" in warnings[0]
    assert "depth.vcf" in warnings[0]


def _strict_json(text: str) -> list:
    """Parse ``text`` as JSON refusing NaN and Infinity, which JSON does not have."""

    def refuse(constant: str) -> None:
        raise ValueError(f"not JSON: {constant}")

    return json.loads(text, parse_constant=refuse)


@pytest.mark.parametrize("value", ["inf", "-inf", "nan", "-5.5"])
def test_a_float_dp_that_is_not_a_depth_is_ignored_with_one_warning(
    tmp_path: Path, value: str
) -> None:
    result = _classify(_vcf(tmp_path, "Float", (value, value)))
    assert result.exit_code == 0, result.stderr
    rows = _strict_json(result.stdout)
    assert [(row["status"], row["mean_depth"]) for row in rows] == [("ok", None), ("ok", None)]
    warnings = [line for line in result.stderr.splitlines() if "DP" in line]
    assert len(warnings) == 1, result.stderr
    assert "depth.vcf" in warnings[0] and "is not a depth" in warnings[0]


def test_an_infinite_dp_in_one_file_loses_no_other_files_row(tmp_path: Path) -> None:
    bad_dir, good_dir = tmp_path / "bad", tmp_path / "good"
    bad_dir.mkdir()
    good_dir.mkdir()
    bad = _vcf(bad_dir, "Float", ("inf", "inf"))
    good = _vcf(good_dir, "Integer", ("30", "12"))
    result = CliRunner().invoke(
        main, ["classify", str(bad), str(good), "-q", "--output-format", "tsv"]
    )
    assert result.exit_code == 0, result.stderr
    header, *rows = (line.split("\t") for line in result.stdout.splitlines())
    depths = [(row[header.index("input")], row[header.index("depth")]) for row in rows]
    assert depths == [(str(bad), ""), (str(bad), ""), (str(good), "30.00"), (str(good), "12.00")]


def _vcf_number_dot(tmp_path: Path, depths: tuple[str, str]) -> Path:
    path = _vcf(tmp_path, "Integer", depths)
    path.write_text(path.read_text().replace("ID=DP,Number=1", "ID=DP,Number=."))
    return path


def test_a_single_dp_declared_number_dot_is_the_depth(tmp_path: Path) -> None:
    result = _classify(_vcf_number_dot(tmp_path, ("30", "12")))
    assert result.exit_code == 0, result.stderr
    assert [row["mean_depth"] for row in json.loads(result.stdout)] == [30.0, 12.0]
    assert result.stderr == ""


def test_several_dp_values_are_named_as_written_not_as_a_python_tuple(tmp_path: Path) -> None:
    result = _classify(_vcf_number_dot(tmp_path, ("30,40", "12,13")))
    assert result.exit_code == 0, result.stderr
    assert [row["mean_depth"] for row in json.loads(result.stdout)] == [None, None]
    warnings = [line for line in result.stderr.splitlines() if "DP" in line]
    assert len(warnings) == 1
    assert "FORMAT DP 30,40 is not a depth" in warnings[0]
    assert "(30, 40)" not in warnings[0]


def test_an_undeclared_dp_is_warned_of_once_not_also_as_an_unusable_depth(
    tmp_path: Path,
) -> None:
    """The undeclared-field warning already says DP is not used; the depth warning must
    not repeat it (review-w's surviving mutant)."""
    path = _vcf(tmp_path, "Integer", ("30", "12"))
    path.write_text(
        "".join(line for line in path.read_text().splitlines(True) if "ID=DP" not in line)
    )
    result = _classify(path)
    assert result.exit_code == 0, result.stderr
    warnings = [line for line in result.stderr.splitlines() if "DP" in line]
    assert len(warnings) == 1, result.stderr
    assert "not declared in the header" in warnings[0]


@pytest.mark.parametrize(
    ("dp_type", "number", "value", "named"),
    [
        ("String", "1", "a'b\"c", "FORMAT DP 'a'b\"c' is not a depth"),
        ("Float", ".", "30,40", "FORMAT DP 30,40 is not a depth"),
        ("Float", "1", "-5", "FORMAT DP -5 is not a depth"),
    ],
    ids=["text-with-quotes", "float-values", "float-below-zero"],
)
def test_a_dp_that_is_not_a_depth_is_named_as_the_file_wrote_it(
    tmp_path: Path, dp_type: str, number: str, value: str, named: str
) -> None:
    """review-y: text was named as a Python repr (``'a\\'b"c'``), a Float as Python
    prints it (``30.0,40.0``, ``-5.0``)."""
    path = _vcf(tmp_path, dp_type, (value, value))
    path.write_text(path.read_text().replace("ID=DP,Number=1", f"ID=DP,Number={number}"))
    result = _classify(path)
    assert result.exit_code == 0, result.stderr
    warnings = [line for line in result.stderr.splitlines() if "DP" in line]
    assert len(warnings) == 1, result.stderr
    assert named in warnings[0]


def test_info_warns_of_a_dp_that_is_not_a_depth_as_classify_does(tmp_path: Path) -> None:
    """review-y: ``info`` dropped it without a word."""
    path = _vcf(tmp_path, "Float", ("inf", "30"))
    result = CliRunner().invoke(main, ["info", str(path)])
    assert result.exit_code == 0, result.output
    warnings = [line for line in result.stderr.splitlines() if "DP" in line]
    assert len(warnings) == 1, result.stderr
    assert "FORMAT DP inf is not a depth" in warnings[0]
    assert "Mean depth" not in result.stdout


def test_a_dp_of_zero_is_a_depth(tmp_path: Path) -> None:
    """Zero reads is a count, the lowest: kept as a depth, as the rest of the code keeps
    an observation's depth 0 (the mean counts it; back-off reads it as too few reads to
    support a damage-like change), not dropped with a warning as a negative one is
    (review-y's surviving mutant dropped it)."""
    result = _classify(_vcf(tmp_path, "Integer", ("0", "30")))
    assert result.exit_code == 0, result.stderr
    assert [row["mean_depth"] for row in json.loads(result.stdout)] == [0.0, 30.0]
    assert result.stderr == ""


def test_the_second_sample_s_dp_is_named_as_it_writes_it(tmp_path: Path) -> None:
    """The warning quotes the sample's own DP, not the first sample's (review-aa's
    surviving mutant read column 9 for every sample)."""
    result = _classify(_vcf_number_dot(tmp_path, ("30", "12,13")))
    assert result.exit_code == 0, result.stderr
    assert [row["mean_depth"] for row in json.loads(result.stdout)] == [30.0, None]
    warnings = [line for line in result.stderr.splitlines() if "DP" in line]
    assert len(warnings) == 1
    assert "FORMAT DP 12,13 is not a depth" in warnings[0]


def test_a_depth_of_zero_is_printed_as_measured_in_every_format(tmp_path: Path) -> None:
    """review-aa: TSV printed an empty depth and ``info`` no depth line for a mean depth
    of 0, which is measured: empty means not measured."""
    path = _vcf(tmp_path, "Integer", ("0", "0"))
    assert [row["mean_depth"] for row in json.loads(_classify(path).stdout)] == [0.0, 0.0]
    header, *rows = (line.split("\t") for line in _classify(path, "tsv").stdout.splitlines())
    assert [row[header.index("depth")] for row in rows] == ["0.00", "0.00"]
    info = CliRunner().invoke(main, ["info", str(path)])
    assert info.exit_code == 0, info.output
    assert "Mean depth: 0.00x" in info.output.splitlines()


def test_a_depth_not_measured_is_empty_in_every_format(tmp_path: Path) -> None:
    path = _vcf(tmp_path, "Integer", ("30", "12"))
    path.write_text(path.read_text().replace("GT:DP", "GT").replace(":30", "").replace(":12", ""))
    assert [row["mean_depth"] for row in json.loads(_classify(path).stdout)] == [None, None]
    header, *rows = (line.split("\t") for line in _classify(path, "tsv").stdout.splitlines())
    assert [row[header.index("depth")] for row in rows] == ["", ""]
    info = CliRunner().invoke(main, ["info", str(path)])
    assert info.exit_code == 0, info.output
    assert "Mean depth" not in info.output
