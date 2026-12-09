"""``evehap classify`` exit codes and failure rows (TASKS.md B6).

0: every input and sample was classified (an ``NA`` call is a classified sample);
1: at least one input or sample could not be read or classified; 2: usage error (click);
3: the tree or reference cannot be read; 130: interrupted. Every input, and every sample
of a multi-sample input, has a row: ``status`` is ``ok`` or ``error``, and ``error`` says
why, naming the file.
"""

from __future__ import annotations

import dataclasses
import json
import re
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.cli import main
from tests.truth.haplotype import haplotype
from tests.truth.writers import haplotype_records, write_hsd, write_vcf

H1 = haplotype("rcrs", "H1")
J1C2 = haplotype("rcrs", "J1c2")


def _run(*args: str, output_format: str = "json") -> Result:
    command = ["classify", *args, "--tree-type", "rcrs", "-q", "--output-format", output_format]
    return CliRunner().invoke(main, command)


def _good_hsd(tmp_path: Path) -> Path:
    return write_hsd(tmp_path / "good.hsd", [("s1", H1)])


def _unreadable_vcf(tmp_path: Path) -> Path:
    path = tmp_path / "bad.vcf"
    path.write_text("this is not a VCF\n")
    return path


def test_all_classified_exits_0_with_status_ok(tmp_path: Path) -> None:
    result = _run(str(_good_hsd(tmp_path)))
    assert result.exit_code == 0, result.stderr
    (row,) = json.loads(result.stdout)
    assert row["status"] == "ok"
    assert row["error"] is None
    assert row["haplogroup"] == "H1"


def test_a_no_call_is_classified_and_exits_0(tmp_path: Path) -> None:
    """A VCF without a called record gives NA (NO_CALLED_RECORDS): a result, not a failure."""
    records = [dataclasses.replace(r, samples=(".",)) for r in haplotype_records(H1)]
    path = write_vcf(tmp_path / "nocall.vcf", ("s",), records)
    result = _run(str(path))
    assert result.exit_code == 0, result.stderr
    (row,) = json.loads(result.stdout)
    assert row["haplogroup"] == "NA"
    assert row["status"] == "ok"


def test_partial_failure_exits_1_with_a_row_for_the_failed_input(tmp_path: Path) -> None:
    good, bad = _good_hsd(tmp_path), _unreadable_vcf(tmp_path)
    result = _run(str(good), str(bad))
    assert result.exit_code == 1
    rows = json.loads(result.stdout)
    assert [(r["input"], r["sample_id"], r["status"]) for r in rows] == [
        (str(good), "s1", "ok"),
        (str(bad), None, "error"),
    ]
    assert str(bad) in rows[1]["error"]
    assert rows[1]["haplogroup"] is None
    assert str(bad) in result.stderr


def test_every_input_failing_still_writes_the_rows(tmp_path: Path) -> None:
    bad = _unreadable_vcf(tmp_path)
    result = _run(str(bad))
    assert result.exit_code == 1
    assert [r["status"] for r in json.loads(result.stdout)] == ["error"]


def test_a_failed_sample_has_its_row_in_file_order(tmp_path: Path) -> None:
    path = write_hsd(tmp_path / "three.hsd", [("s1", H1), ("s2", J1C2), ("s3", H1)])
    lines = path.read_text().splitlines()
    fields = lines[1].split("\t")
    fields[1] = "1-99999"
    path.write_text("\n".join([lines[0], "\t".join(fields), lines[2]]) + "\n")
    result = _run(str(path))
    assert result.exit_code == 1
    rows = json.loads(result.stdout)
    assert [(r["sample_id"], r["status"]) for r in rows] == [
        ("s1", "ok"),
        ("s2", "error"),
        ("s3", "ok"),
    ]
    assert str(path) in rows[1]["error"]
    assert "outside 1-16569" in rows[1]["error"]


def test_tsv_rows_carry_status_and_error(tmp_path: Path) -> None:
    good, bad = _good_hsd(tmp_path), _unreadable_vcf(tmp_path)
    lines = _run(str(good), str(bad), output_format="tsv").stdout.splitlines()
    header = lines[0].split("\t")
    # Columns added since (TASKS.md G2, G4, G12) come after them
    assert header[header.index("status") :][:2] == ["status", "error"]
    rows = [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]
    assert [(r["input"], r["sample_id"], r["status"]) for r in rows] == [
        (str(good), "s1", "ok"),
        (str(bad), "", "error"),
    ]
    assert rows[0]["error"] == ""
    assert str(bad) in rows[1]["error"]
    assert rows[1]["haplogroup"] == rows[1]["score"] == ""


def test_text_marks_the_failed_row(tmp_path: Path) -> None:
    bad = _unreadable_vcf(tmp_path)
    out = _run(str(_good_hsd(tmp_path)), str(bad), output_format="text").stdout
    assert f"Input: {bad}\n  Tree: rcrs\n  Status: error\n  Error: " in out


def test_unknown_format_is_a_failed_row(tmp_path: Path) -> None:
    other = tmp_path / "x.zzz"
    other.write_text("x\n")
    result = _run(str(_good_hsd(tmp_path)), str(other))
    assert result.exit_code == 1
    rows = json.loads(result.stdout)
    assert [r["status"] for r in rows] == ["ok", "error"]
    # The whole file failed: no sample id, the path in input
    assert rows[1]["sample_id"] is None
    assert rows[1]["input"] == str(other)


def test_an_hsd_line_without_a_range_column_is_not_a_sample(tmp_path: Path) -> None:
    """A line with no tab (garbage, or another format) used to be a sample named after the
    whole line, called NA with exit 0."""
    path = tmp_path / "garbage.hsd"
    path.write_text("hello world\n")
    result = _run(str(path))
    assert result.exit_code == 1
    (row,) = json.loads(result.stdout)
    assert row["status"] == "error"
    assert "tab" in row["error"]


@pytest.mark.parametrize("option", ["--tree", "--reference"])
def test_a_missing_tree_or_reference_exits_3(tmp_path: Path, option: str) -> None:
    result = _run(str(_good_hsd(tmp_path)), option, str(tmp_path / "missing"))
    assert result.exit_code == 3
    assert str(tmp_path / "missing") in result.stderr


def test_a_tree_without_haplogroups_exits_3(tmp_path: Path) -> None:
    tree = tmp_path / "empty.xml"
    tree.write_text('<?xml version="1.0"?><phylotree></phylotree>\n')
    result = _run(str(_good_hsd(tmp_path)), "--tree", str(tree))
    assert result.exit_code == 3
    assert str(tree) in result.stderr
    assert "no haplogroup defines a mutation" in result.stderr


def test_an_unreadable_tree_exits_3(tmp_path: Path) -> None:
    tree = tmp_path / "broken.xml"
    tree.write_text("<phylotree><haplogroup")
    assert _run(str(_good_hsd(tmp_path)), "--tree", str(tree)).exit_code == 3


def test_a_usage_error_exits_2(tmp_path: Path) -> None:
    args = ["classify", str(_good_hsd(tmp_path)), "--tree-type", "bogus"]
    assert CliRunner().invoke(main, args).exit_code == 2


def test_an_interrupt_exits_130(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    def interrupted(*args: object) -> list:
        raise KeyboardInterrupt

    monkeypatch.setattr("evehap.inputs.file_results", interrupted)
    assert _run(str(_good_hsd(tmp_path))).exit_code == 130


def test_help_documents_the_exit_codes() -> None:
    help_text = CliRunner().invoke(main, ["classify", "--help"], terminal_width=200).stdout
    assert "Exit codes" in help_text
    for code in ("0", "1", "2", "3", "130"):
        assert re.search(rf"^ +{code} {{2,}}\S", help_text, re.MULTILINE), code


def test_info_on_an_unreadable_file_exits_1(tmp_path: Path) -> None:
    junk = tmp_path / "junk.bam"
    junk.write_text("junk\n")
    result = CliRunner().invoke(main, ["info", str(junk)])
    assert result.exit_code == 1
    assert "Error reading file" in result.stderr


def test_help_says_hsd_lines_starting_with_hash_are_comments() -> None:
    """Owner's decision (TASKS.md B3): such a line is a comment, so a sample whose id
    starts with # is not read; it was dropped without a word."""
    text = " ".join(CliRunner().invoke(main, ["classify", "--help"]).output.split())
    assert "a line starting with # is a comment" in text


@pytest.mark.parametrize("command", ["classify", "info", "damage"])
def test_an_input_path_that_does_not_exist_exits_2(tmp_path: Path, command: str) -> None:
    """click refuses it as a usage error before the command runs."""
    args = [command, str(tmp_path / "missing.bam")]
    assert CliRunner().invoke(main, args).exit_code == 2


def test_damage_on_a_file_that_is_not_alignments_exits_1(tmp_path: Path) -> None:
    junk = tmp_path / "junk.bam"
    junk.write_text("junk\n")
    assert CliRunner().invoke(main, ["damage", str(junk)]).exit_code == 1
