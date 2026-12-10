"""The lines ``evehap classify`` writes to stderr without -q: which tree and reference it
used, the per-sample progress line, the damage filter's count, the failed row's reason
and where the results were written."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.cli import main
from evehap.inputs import _echo_result
from evehap.output.result import HaplogroupResult
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd

FIXTURES = Path(__file__).parent / "fixtures"
DAMAGED_BAM = FIXTURES / "ERR1341839.chrM.bam"
RSRS_TREE = Path(__file__).parent.parent / "evehap" / "data" / "phylotree" / "tree-rsrs.xml"


def _run(*args: str, output_format: str = "json") -> Result:
    """``evehap classify ARGS --output-format OUTPUT_FORMAT`` without -q."""
    return CliRunner().invoke(main, ["classify", *args, "--output-format", output_format])


def _hsd(tmp_path: Path) -> Path:
    return write_hsd(tmp_path / "one.hsd", [("s1", haplotype("rcrs", "H1"))])


def test_tree_overrides_the_tree_of_tree_type(tmp_path: Path) -> None:
    result = _run(str(_hsd(tmp_path)), "--tree-type", "rcrs", "--tree", str(RSRS_TREE))
    assert result.exit_code == 0, result.stderr
    assert "Using phylotree: tree-rsrs.xml" in result.stderr


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_tree_line_counts_the_haplogroups_of_the_file(tmp_path: Path, tree_type: str) -> None:
    """The count is the file's haplogroups, as ``evehap info`` gives it: the loader's
    added top node is not one of them (it said 6381 for the 6,380 of tree-rcrs.xml)."""
    tree = RSRS_TREE.with_name(f"tree-{tree_type}.xml")
    in_file = tree.read_text().count("<haplogroup ")
    result = _run(str(_hsd(tmp_path)), "--tree-type", tree_type)
    assert result.exit_code == 0, result.stderr
    assert f"Using phylotree: {tree.name} ({in_file} haplogroups" in result.stderr


def test_reference_rcrs_is_the_bundled_reference(tmp_path: Path) -> None:
    result = _run(str(_hsd(tmp_path)), "--tree-type", "rcrs", "--reference", "rcrs")
    assert result.exit_code == 0, result.stderr
    assert "Using reference: rCRS.fasta" in result.stderr


def test_the_progress_line_prints_the_call_as_the_rows_do(tmp_path: Path) -> None:
    """The same haplogroup, confidence digits and quality as the TSV row."""
    result = _run(str(_hsd(tmp_path)), "--tree-type", "rcrs", output_format="tsv")
    assert result.exit_code == 0, result.stderr
    header, line = result.stdout.splitlines()
    row = dict(zip(header.split("\t"), line.split("\t"), strict=True))
    expected = f"  → {row['haplogroup']} (score: {row['score']}, quality: {row['quality']})"
    assert expected in result.stderr.splitlines()


def test_the_damage_filter_says_how_many_bases_it_ignored() -> None:
    result = _run(str(DAMAGED_BAM), "--tree-type", "rsrs", "--damage-filter")
    assert result.exit_code == 0, result.stderr
    (row,) = json.loads(result.stdout)
    assert row["damage_masked_bases"] > 0
    line = f"  Damage filter: {row['damage_masked_bases']:,} damage-type read bases ignored"
    assert line in result.stderr.splitlines()


def test_an_unknown_format_is_reported_on_stderr(tmp_path: Path) -> None:
    path = tmp_path / "sample.unknown"
    path.write_text("anything\n")
    result = _run(str(path), "--tree-type", "rcrs")
    assert result.exit_code == 1
    expected = (
        f"  Error: {path}: cannot tell its format: not BAM/CRAM, VCF, FASTA, HSD or a "
        "genotyping array export; give --format if it is one of them"
    )
    assert expected in result.stderr.splitlines()


def test_a_file_given_as_microarray_that_is_not_one_says_what_was_expected(
    tmp_path: Path,
) -> None:
    path = tmp_path / "sample.txt"
    path.write_text("anything\n")
    result = _run(str(path), "--format", "microarray")
    expected = (
        f"  Error: {path}: not a 23andMe or AncestryDNA export: no header names either, "
        "and the first row is not rsid, chromosome, position and genotype; give the file's "
        "own format with --format, or leave --format out; if it is an export, download the "
        "raw data again"
    )
    assert expected in result.stderr.splitlines()


@pytest.mark.parametrize("bundled", ["tree", "reference"])
def test_a_missing_bundled_file_says_to_reinstall(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, bundled: str
) -> None:
    from evehap import cli, run

    monkeypatch.setitem(cli.TREE_TYPES["rcrs"], bundled, tmp_path / "gone")
    if bundled == "reference":
        monkeypatch.setattr(run, "BUNDLED_REFERENCE", tmp_path / "gone")
    result = _run(str(_hsd(tmp_path)))
    assert result.exit_code == 3
    assert result.stderr.rstrip().endswith("; the installation is incomplete: reinstall evehap")


def test_the_output_file_is_named_on_stderr(tmp_path: Path) -> None:
    out = tmp_path / "out.json"
    result = _run(str(_hsd(tmp_path)), "--tree-type", "rcrs", "-o", str(out))
    assert result.exit_code == 0, result.stderr
    assert f"Results written to: {out}" in result.stderr.splitlines()
    assert json.loads(out.read_text())[0]["status"] == "ok"


def test_each_input_is_named_as_it_is_processed(tmp_path: Path) -> None:
    hsd = _hsd(tmp_path)
    result = _run(str(hsd))
    assert result.exit_code == 0, result.stderr
    assert f"Processing: {hsd}" in result.stderr.splitlines()


def test_the_damage_count_has_thousands_separators(capsys: pytest.CaptureFixture) -> None:
    result = HaplogroupResult(
        sample_id="s1", haplogroup="H1", damage_filtered=True, damage_masked_bases=12345
    )
    _echo_result(result)
    lines = capsys.readouterr().err.splitlines()
    assert "  Damage filter: 12,345 damage-type read bases ignored" in lines


def test_damage_says_it_could_not_estimate_damage_once(tmp_path: Path) -> None:
    from tests.error_triggers.bam import _damage_no_reads

    result = CliRunner().invoke(main, _damage_no_reads(tmp_path))
    assert result.stderr.lower().count("could not estimate damage") == 1
