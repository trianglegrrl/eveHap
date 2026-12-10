"""Every row names the input it came from (TASKS.md B3, B6; owner's decision 2026-12-04).

TSV has ``input`` as its first column, JSON an ``input`` key and text an ``Input:`` line,
holding the path as given on the command line, one line without tabs. A file that cannot
be read at all no longer puts its path in ``sample_id``: that is empty (JSON null) and
``input`` carries the path, which the error names once.

Pinned, unchanged by decision: a sample id repeated in a file fails every row with that id
(no suffixes), and a tree that loads with only the "root cannot be verified" warning does
not exit 3.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.cli import main
from evehap.output.result import TSV_COLUMNS
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd


def _run(*args: str, output_format: str = "json") -> Result:
    command = ["classify", *args, "--tree-type", "rcrs", "-q", "--output-format", output_format]
    return CliRunner().invoke(main, command)


@pytest.fixture
def in_tmp(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Two inputs in the working directory: a two-sample HSD and an unreadable VCF."""
    monkeypatch.chdir(tmp_path)
    write_hsd(
        tmp_path / "two.hsd", [("s1", haplotype("rcrs", "H1")), ("s2", haplotype("rcrs", "J1c2"))]
    )
    (tmp_path / "junk.vcf").write_text("not a vcf\n")
    return tmp_path


def test_tsv_has_input_first_with_the_path_as_given(in_tmp: Path) -> None:
    result = _run("two.hsd", "junk.vcf", output_format="tsv")
    lines = result.stdout.splitlines()
    assert TSV_COLUMNS[:2] == ("input", "sample_id")
    assert lines[0].split("\t") == list(TSV_COLUMNS)
    rows = [line.split("\t") for line in lines[1:]]
    assert [row[:2] for row in rows] == [["two.hsd", "s1"], ["two.hsd", "s2"], ["junk.vcf", ""]]
    assert all(len(row) == len(TSV_COLUMNS) for row in rows)


def test_json_rows_carry_input(in_tmp: Path) -> None:
    rows = json.loads(_run("two.hsd", "junk.vcf").stdout)
    assert [(r["input"], r["sample_id"]) for r in rows] == [
        ("two.hsd", "s1"),
        ("two.hsd", "s2"),
        ("junk.vcf", None),
    ]


def test_text_rows_name_the_input(in_tmp: Path) -> None:
    text = _run("two.hsd", "junk.vcf", output_format="text").stdout
    assert text.count("Input: two.hsd") == 2
    assert text.count("Input: junk.vcf") == 1


def test_a_whole_file_failure_names_its_path_once(in_tmp: Path) -> None:
    (row,) = json.loads(_run("junk.vcf").stdout)
    assert row["sample_id"] is None
    assert row["input"] == "junk.vcf"
    # The fix after "; " may name the file in a command to run (M7); the diagnosis names it once
    diagnosis = row["error"].split("; ", 1)[0]
    assert diagnosis.count("junk.vcf") == 1


def test_a_tab_in_the_input_path_stays_in_one_field(tmp_path: Path) -> None:
    junk = tmp_path / "tab\tname.vcf"
    junk.write_text("not a vcf\n")
    lines = _run(str(junk), output_format="tsv").stdout.splitlines()
    assert [len(line.split("\t")) for line in lines] == [len(TSV_COLUMNS)] * 2
    assert lines[1].split("\t")[:2] == [f"{tmp_path}/tab name.vcf", ""]


def test_a_line_break_in_the_input_path_stays_on_the_text_rows_lines(tmp_path: Path) -> None:
    """Text output wrote ``input`` raw, so a path with a line break split the
    Input: line (and the error naming it) as TSV does not."""
    junk = tmp_path / "two\nlines.vcf"
    junk.write_text("not a vcf\n")
    text = _run(str(junk), output_format="text").stdout
    expected = f"{tmp_path}/two lines.vcf"
    assert f"Input: {expected}\n" in text
    assert all(line.startswith(("Input: ", "  ")) for line in text.splitlines() if line)


def test_a_repeated_id_fails_every_row_with_it_unrenamed(in_tmp: Path) -> None:
    write_hsd(in_tmp / "dup.hsd", [("s1", haplotype("rcrs", "H1"))] * 2)
    rows = json.loads(_run("dup.hsd").stdout)
    assert [(r["sample_id"], r["status"]) for r in rows] == [("s1", "error"), ("s1", "error")]


def test_a_tree_with_an_unverified_root_does_not_exit_3(in_tmp: Path) -> None:
    tree = in_tmp / "tree.xml"
    tree.write_text(
        '<phylotree><haplogroup name="Custom"><haplogroup name="X">'
        "<details><poly>73G</poly></details></haplogroup></haplogroup></phylotree>"
    )
    result = _run("two.hsd", "--tree", str(tree), "--root", "rcrs")
    assert result.exit_code == 0, result.stderr
    # The CLI reports a tree warning as one plain line on stderr (TASKS.md B19)
    assert f"Warning: {tree}:" in result.stderr
    assert "cannot be verified" in result.stderr
    assert [r["status"] for r in json.loads(result.stdout)] == ["ok", "ok"]
