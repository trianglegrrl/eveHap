"""mtDNA rows of an array export that cannot be read are counted and reported, not
dropped without a word (TASKS.md B10).

A row on the mtDNA chromosome whose position was not a number, or lay outside 1-16569,
was skipped silently. The row now carries ARRAY_SKIPPED_ROWS and stderr says how many,
among the markers read, used and skipped (A12).
"""

from __future__ import annotations

from pathlib import Path

from click.testing import CliRunner

from evehap.adapters.microarray import ARRAY_SKIPPED_ROWS, MicroarrayAdapter
from evehap.cli import main

TWENTY_THREE = "# rsid\tchromosome\tposition\tgenotype\n"
ANCESTRY = "#AncestryDNA raw data\nrsid\tchromosome\tposition\tallele1\tallele2\n"


def test_unreadable_23andme_mtdna_rows_are_counted(tmp_path: Path) -> None:
    path = tmp_path / "chip.txt"
    path.write_text(
        TWENTY_THREE + "rs1\tMT\t73\tG\nrs2\tMT\tx\tA\nrs3\tMT\t20000\tA\nrs4\t1\tnope\tA\n"
    )
    (sample,) = MicroarrayAdapter().extract_profiles(str(path))
    assert sample.profile is not None
    assert ARRAY_SKIPPED_ROWS in sample.profile.input_warnings
    assert any(
        "skipped: 2 with a position not a number or outside 1-16569" in note
        for note in sample.notes
    )


def test_unreadable_ancestry_mtdna_rows_are_counted(tmp_path: Path) -> None:
    path = tmp_path / "chip.txt"
    path.write_text(ANCESTRY + "rs1\t26\t73\tG\tG\nrs2\t26\t0\tA\tA\n")
    (sample,) = MicroarrayAdapter().extract_profiles(str(path))
    assert sample.profile is not None
    assert ARRAY_SKIPPED_ROWS in sample.profile.input_warnings


def test_a_clean_export_has_no_warning(tmp_path: Path) -> None:
    path = tmp_path / "chip.txt"
    path.write_text(TWENTY_THREE + "rs1\tMT\t73\tG\nrs4\t1\t100\tAA\n")
    (sample,) = MicroarrayAdapter().extract_profiles(str(path))
    assert sample.profile is not None
    assert not any("skipped" in note for note in sample.notes)
    assert ARRAY_SKIPPED_ROWS not in sample.profile.input_warnings


def test_classify_reports_the_count_under_quiet(tmp_path: Path) -> None:
    path = tmp_path / "chip.txt"
    path.write_text(TWENTY_THREE + "rs1\tMT\t73\tG\nrs2\tMT\tx\tA\n")
    result = CliRunner().invoke(main, ["classify", str(path), "-q"])
    assert "skipped: 1 with a position not a number" in result.stderr
    assert ARRAY_SKIPPED_ROWS in result.stdout
