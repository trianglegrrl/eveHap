"""HSD comments and header, one-line TSV fields, failed JSON rows (TASKS.md B3, B6).

An HSD line starting with ``#`` is a comment, and the ``SampleId Range Haplogroup
Polymorphisms`` header and blank lines are not samples: none of them is a failed row.
Every TSV field, not only ``error``, is one line without tabs, so a path holding a tab
cannot add a field. A failed JSON row's ``warnings`` is an empty list, not null.
"""

from __future__ import annotations

import json
from pathlib import Path

from click.testing import CliRunner, Result

from evehap.cli import main
from evehap.output.result import TSV_COLUMNS, HaplogroupResult
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd

HEADER = "SampleId\tRange\tHaplogroup\tPolymorphisms"


def _run(*args: str, output_format: str = "json") -> Result:
    command = ["classify", *args, "--tree-type", "rcrs", "-q", "--output-format", output_format]
    return CliRunner().invoke(main, command)


def _hsd_with(tmp_path: Path, *extra_lines: str) -> Path:
    """An HSD of two samples, with ``extra_lines`` before, between and after them."""
    path = write_hsd(
        tmp_path / "s.hsd", [("s1", haplotype("rcrs", "H1")), ("s2", haplotype("rcrs", "J1c2"))]
    )
    s1, s2 = path.read_text().splitlines()
    path.write_text("\n".join([*extra_lines, s1, *extra_lines[1:], s2, *extra_lines[1:]]) + "\n")
    return path


def test_comment_lines_are_skipped_anywhere(tmp_path: Path) -> None:
    path = _hsd_with(tmp_path, "# exported by hand", "#\tnot\ta sample", "")
    result = _run(str(path))
    assert result.exit_code == 0, result.stderr
    assert [(r["sample_id"], r["status"]) for r in json.loads(result.stdout)] == [
        ("s1", "ok"),
        ("s2", "ok"),
    ]


def test_the_header_line_is_skipped_after_comments(tmp_path: Path) -> None:
    path = _hsd_with(tmp_path)
    path.write_text(f"# comment first\n{HEADER}\n{path.read_text()}")
    result = _run(str(path))
    assert result.exit_code == 0, result.stderr
    assert [r["sample_id"] for r in json.loads(result.stdout)] == ["s1", "s2"]


def test_blank_lines_and_a_leading_header_are_skipped(tmp_path: Path) -> None:
    path = _hsd_with(tmp_path, HEADER, "", "   ")
    result = _run(str(path))
    assert result.exit_code == 0, result.stderr
    assert [r["sample_id"] for r in json.loads(result.stdout)] == ["s1", "s2"]


def test_a_tab_in_a_path_does_not_add_a_tsv_field(tmp_path: Path) -> None:
    """The failed row's sample id is the path; its tab used to make an 11-field row."""
    junk = tmp_path / "tab\tname.vcf"
    junk.write_text("not a vcf\n")
    result = _run(str(junk), output_format="tsv")
    lines = result.stdout.splitlines()
    assert len(lines) == 2
    assert [len(line.split("\t")) for line in lines] == [len(TSV_COLUMNS)] * 2
    assert lines[1].split("\t")[0] == f"{tmp_path}/tab name.vcf"


def test_every_tsv_field_is_one_line() -> None:
    ok = HaplogroupResult(sample_id="a\tb\nc", haplogroup="H\t1", method="k\nx")
    failed = HaplogroupResult.failed("d\te", "line one\nline\ttwo")
    for row in (ok.to_tsv_row(), failed.to_tsv_row()):
        assert "\n" not in row
        assert len(row.split("\t")) == len(TSV_COLUMNS)
    assert ok.to_tsv_row().split("\t")[1:3] == ["a b c", "H 1"]


def test_a_failed_json_row_has_an_empty_warnings_list() -> None:
    row = HaplogroupResult.failed("x", "why").to_dict()
    assert row["warnings"] == []
    assert row["status"] == "error"
    assert row["haplogroup"] is None
