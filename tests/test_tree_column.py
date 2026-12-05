"""Every row records which tree was used (TASKS.md D1, owner's decision 2026-12-05).

A ``tree`` field in TSV (directly after ``method``), JSON and text holds ``rcrs``,
``rsrs``, or the path of a custom tree as typed, one line without tabs. Failed rows carry
it too: the tree is known before any input is read. The progress line on stderr names the
tree actually used, not the bundled one, when --tree is given.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.cli import BUNDLED_TREE_RCRS, main
from evehap.output.result import TSV_COLUMNS
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd


def _run(*args: str, output_format: str = "json", quiet: bool = True) -> Result:
    command = ["classify", *args, "--output-format", output_format]
    return CliRunner().invoke(main, [*command, "-q"] if quiet else command)


@pytest.fixture
def in_tmp(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A one-sample HSD and an unreadable VCF in the working directory."""
    monkeypatch.chdir(tmp_path)
    write_hsd(tmp_path / "one.hsd", [("s1", haplotype("rcrs", "H1"))])
    (tmp_path / "junk.vcf").write_text("not a vcf\n")
    return tmp_path


def test_tsv_has_tree_directly_after_method() -> None:
    assert TSV_COLUMNS.index("tree") == TSV_COLUMNS.index("method") + 1


@pytest.mark.parametrize(
    ("options", "expected"),
    [((), "rcrs"), (("--tree-type", "rcrs"), "rcrs"), (("--tree-type", "rsrs"), "rsrs")],
)
def test_every_row_names_the_bundled_tree(
    in_tmp: Path, options: tuple[str, ...], expected: str
) -> None:
    rows = json.loads(_run("one.hsd", "junk.vcf", *options).stdout)
    assert [(r["status"], r["tree"]) for r in rows] == [("ok", expected), ("error", expected)]


def test_tsv_rows_carry_the_tree_failed_ones_too(in_tmp: Path) -> None:
    lines = _run("one.hsd", "junk.vcf", "--tree-type", "rsrs", output_format="tsv").stdout
    header, *rows = [line.split("\t") for line in lines.splitlines()]
    assert header == list(TSV_COLUMNS)
    column = header.index("tree")
    assert [row[column] for row in rows] == ["rsrs", "rsrs"]
    assert [row[header.index("status")] for row in rows] == ["ok", "error"]


def test_text_rows_name_the_tree(in_tmp: Path) -> None:
    text = _run("one.hsd", "junk.vcf", "--tree-type", "rsrs", output_format="text").stdout
    assert text.count("  Tree: rsrs\n") == 2


def test_a_custom_tree_is_named_by_its_path_as_typed(in_tmp: Path) -> None:
    custom = in_tmp / "my\ttree.xml"
    custom.write_bytes(BUNDLED_TREE_RCRS.read_bytes())
    typed = "./my\ttree.xml"
    rows = json.loads(_run("one.hsd", "--tree", typed).stdout)
    assert [r["tree"] for r in rows] == [typed]
    lines = _run("one.hsd", "--tree", typed, output_format="tsv").stdout.splitlines()
    header, row = (line.split("\t") for line in lines)
    assert len(row) == len(TSV_COLUMNS)
    assert row[header.index("tree")] == "./my tree.xml"


def test_a_custom_tree_path_keeps_its_runs_of_spaces_in_tsv_and_text(in_tmp: Path) -> None:
    """review-w: ``my  tree.xml`` printed as ``my tree.xml``; only a tab or line break
    becomes a space, one each."""
    typed = " my  tree\t\nx.xml"
    (in_tmp / typed).write_bytes(BUNDLED_TREE_RCRS.read_bytes())
    lines = _run("one.hsd", "--tree", typed, output_format="tsv").stdout.splitlines()
    header, row = (line.split("\t") for line in lines)
    assert len(row) == len(TSV_COLUMNS)
    assert row[header.index("tree")] == " my  tree  x.xml"
    text = _run("one.hsd", "--tree", typed, output_format="text").stdout
    assert "  Tree:  my  tree  x.xml\n" in text


def test_stderr_names_the_custom_tree_not_the_bundled_one(in_tmp: Path) -> None:
    custom = in_tmp / "custom.xml"
    custom.write_bytes(BUNDLED_TREE_RCRS.read_bytes())
    result = _run("one.hsd", "--tree", "custom.xml", quiet=False)
    assert result.exit_code == 0, result.stderr
    assert "Tree type: rcrs" not in result.stderr
    assert "rCRS-rooted phylotree" not in result.stderr
    assert "Tree: custom.xml (a custom tree, with the rcrs weights)" in result.stderr
