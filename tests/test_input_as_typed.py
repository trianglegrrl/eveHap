"""TSV and text print ``input`` and ``sample_id`` as typed (review-y): a run of spaces in
a path or a sample name is kept, as JSON keeps it; only a tab or line break becomes a
space, so a row stays one line of the same columns."""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.cli import main
from evehap.output.result import TSV_COLUMNS
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd

#: A path and a sample name with runs of spaces, leading and inner
TYPED_INPUT = " a  b.hsd"
SAMPLE = "s  1"


def _run(*args: str, output_format: str) -> Result:
    command = ["classify", *args, "--output-format", output_format, "-q"]
    return CliRunner().invoke(main, command)


@pytest.fixture
def in_tmp(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    monkeypatch.chdir(tmp_path)
    write_hsd(tmp_path / TYPED_INPUT, [(SAMPLE, haplotype("rcrs", "H1"))])
    (tmp_path / "x\ty  z.vcf").write_text("not a vcf\n")
    return tmp_path


def test_tsv_keeps_runs_of_spaces_in_input_and_sample_id(in_tmp: Path) -> None:
    result = _run(TYPED_INPUT, output_format="tsv")
    assert result.exit_code == 0, result.output
    header, row = (line.split("\t") for line in result.stdout.splitlines())
    assert len(row) == len(TSV_COLUMNS)
    assert row[header.index("input")] == TYPED_INPUT
    assert row[header.index("sample_id")] == SAMPLE


def test_a_tab_in_a_failed_input_is_one_space_and_the_row_keeps_its_columns(
    in_tmp: Path,
) -> None:
    result = _run("x\ty  z.vcf", output_format="tsv")
    header, row = (line.split("\t") for line in result.stdout.splitlines())
    assert len(row) == len(TSV_COLUMNS)
    assert row[header.index("input")] == "x y  z.vcf"


def test_text_keeps_runs_of_spaces_in_input_and_sample(in_tmp: Path) -> None:
    text = _run(TYPED_INPUT, output_format="text").stdout
    assert f"Input: {TYPED_INPUT}\n" in text
    assert f"Sample: {SAMPLE}\n" in text
