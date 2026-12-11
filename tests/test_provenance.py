"""Every row records what it was made with (TASKS.md G5).

A row named its tree as ``rcrs`` or a path, nothing else: not the eveHap version, which
copy of the tree or weights, the reference, or the options that change calls.
"""

from __future__ import annotations

import inspect
import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap import __version__, cli, run
from evehap.adapters.bam import DEFAULT_MIN_DEPTH, BAMAdapter
from evehap.cli import main
from evehap.exit_codes import EXIT_INTERRUPTED, EXIT_REFERENCE_DATA
from evehap.notice import bundled_sources
from evehap.output import provenance
from evehap.output.provenance import PROVENANCE_COLUMNS
from tests.truth.haplotype import haplotype, rcrs_sequence
from tests.truth.writers import write_hsd

BAM = Path(__file__).parent / "fixtures" / "ERR1341839.chrM.bam"
DATA = Path(__file__).parents[1] / "evehap" / "data"
TREE = DATA / "phylotree" / "tree-rcrs.xml"
#: md5 of the rCRS, upper case: what a SAM @SQ M5 tag holds for it
RCRS_MD5 = "c68f52674c9fb33aef52dcf399755519"


def _notice_sha256(name: str) -> str:
    (source,) = [s for s in bundled_sources() if s.file == name]
    return source.sha256


def _json_rows(*args: str) -> list:
    result = CliRunner().invoke(main, ["classify", *args, "-q", "--output-format", "json"])
    rows: list = json.loads(result.stdout)
    return rows


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_row_names_the_version_and_the_bundled_files(tmp_path: Path, tree_type: str) -> None:
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    (row,) = _json_rows(str(hsd), "--tree-type", tree_type)
    provenance = row["provenance"]
    assert provenance == {
        "evehap_version": __version__,
        "tree_sha256": _notice_sha256(f"phylotree/tree-{tree_type}.xml"),
        "weights_sha256": _notice_sha256(f"phylotree/weights-{tree_type}.txt"),
        "reference": "rcrs",
        "reference_sequence": "rCRS",
        "reference_md5": RCRS_MD5,
        "options": provenance["options"],
    }
    assert provenance["options"] == (
        "format=auto;method=kulczynski;damage_filter=off;library_type=;min_depth=1;"
        "min_major_fraction=0.9;include_filtered=off"
    )


def test_the_options_that_change_calls_are_recorded() -> None:
    (row,) = _json_rows(
        str(BAM), "--damage-filter", "--library-type", "single-stranded", "--min-depth", "2"
    )
    options = row["provenance"]["options"].split(";")
    assert "damage_filter=on" in options
    assert "library_type=single-stranded" in options
    assert "min_depth=2" in options


@pytest.fixture
def genome_reference_row(tmp_path: Path) -> dict:
    """The row of a run given a whole-genome-like FASTA: chr1, then the rCRS as chrM."""
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    reference = tmp_path / "genome.fa"
    reference.write_text(f">chr1\n{'ACGT' * 1000}\n>chrM\n{rcrs_sequence()}\n")
    (row,) = _json_rows(str(hsd), "--reference", str(reference))
    return {**row["provenance"], "path": str(reference)}


def test_a_reference_given_by_path_is_named_by_it(genome_reference_row: dict) -> None:
    assert genome_reference_row["reference"] == genome_reference_row["path"]


def test_the_reference_sequence_chosen_is_named(genome_reference_row: dict) -> None:
    assert genome_reference_row["reference_sequence"] == "chrM"


def test_the_reference_md5_is_the_rcrs_every_input_is_read_against(
    genome_reference_row: dict,
) -> None:
    assert genome_reference_row["reference_md5"] == RCRS_MD5


def test_the_reference_file_is_not_hashed_whole() -> None:
    """A whole-genome FASTA is 3 GB: hashing it cost a full read per run."""
    assert "reference_sha256" not in PROVENANCE_COLUMNS


def test_tsv_has_the_same_values_on_every_row_failed_ones_too(tmp_path: Path) -> None:
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    bad = tmp_path / "bad.vcf"
    bad.write_text("not a vcf\n")
    (json_row,) = [r for r in _json_rows(str(hsd)) if r["status"] == "ok"]
    result = CliRunner().invoke(main, ["classify", str(hsd), str(bad), "-q"])
    header, *lines = result.stdout.splitlines()
    rows = [dict(zip(header.split("\t"), line.split("\t"), strict=True)) for line in lines]
    assert [r["status"] for r in rows] == ["ok", "error"]
    for row in rows:
        assert {name: row[name] for name in PROVENANCE_COLUMNS} == json_row["provenance"]


def test_a_file_replaced_during_the_run_records_the_tree_that_was_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The hashes are taken before any input is read, not after every one was."""
    tree = tmp_path / "tree.xml"
    tree.write_bytes(TREE.read_bytes())
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    real = cli.classify_inputs

    def replace_tree_then_classify(*args, **kwargs):
        tree.write_bytes(tree.read_bytes() + b"\n<!-- changed -->\n")
        return real(*args, **kwargs)

    monkeypatch.setattr(cli, "classify_inputs", replace_tree_then_classify)
    (row,) = _json_rows(str(hsd), "--tree", str(tree))
    assert row["provenance"]["tree_sha256"] == _notice_sha256("phylotree/tree-rcrs.xml")


def test_ctrl_c_while_hashing_exits_130_before_any_input_is_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Hashing after classifying lost every finished row to a Ctrl-C."""
    read: list = []

    def interrupted(path):
        raise KeyboardInterrupt

    monkeypatch.setattr(provenance, "file_sha256", interrupted)
    monkeypatch.setattr(cli, "classify_inputs", lambda *a, **k: read.append(a))
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q"])
    assert result.exit_code == EXIT_INTERRUPTED, result.output
    assert read == []


def test_a_file_that_cannot_be_hashed_exits_3(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def unreadable(path):
        raise PermissionError(13, "Permission denied", path)

    monkeypatch.setattr(provenance, "file_sha256", unreadable)
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q"])
    assert result.exit_code == EXIT_REFERENCE_DATA, result.output
    assert "Permission denied" in result.stderr


def test_the_defaults_recorded_are_the_adapters_own(tmp_path: Path) -> None:
    defaults = inspect.signature(BAMAdapter).parameters
    assert defaults["min_depth"].default == DEFAULT_MIN_DEPTH
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    (row,) = _json_rows(str(hsd))
    options = row["provenance"]["options"].split(";")
    assert f"min_depth={DEFAULT_MIN_DEPTH}" in options
    assert f"min_major_fraction={defaults['min_major_fraction'].default}" in options


def test_the_weights_hashed_are_the_weights_loaded(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """One lookup serves the classifier and the provenance: without a weights file,
    neither has one."""
    loaded: list = []
    real = run.Classifier

    def recording(*args, **kwargs):
        loaded.append(kwargs.get("weights_path"))
        return real(*args, **kwargs)

    monkeypatch.setattr(run, "_weights_path", lambda tree_type: None)
    monkeypatch.setattr(run, "Classifier", recording)
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    (row,) = _json_rows(str(hsd))
    assert loaded == [None]
    assert row["provenance"]["weights_sha256"] is None


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs", "rcrs17"])
def test_a_tree_file_s_tree_type_is_recorded(tmp_path: Path, tree_type: str) -> None:
    """With --tree, the row's tree is a path and the type it was read as (and whose weights
    scored it) is in the options (TASKS.md E6)."""
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    tree = DATA / "phylotree" / "tree-rcrs.xml"
    (row,) = _json_rows(str(hsd), "--tree", str(tree), "--tree-type", tree_type)
    assert f"tree_type={tree_type}" in row["provenance"]["options"].split(";")


def test_a_tree_file_without_tree_type_records_the_default(tmp_path: Path) -> None:
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    (row,) = _json_rows(str(hsd), "--tree", str(DATA / "phylotree" / "tree-rcrs.xml"))
    assert "tree_type=rcrs" in row["provenance"]["options"].split(";")


def test_a_bundled_tree_records_no_tree_type_option(tmp_path: Path) -> None:
    """The row's tree field already names the bundled type."""
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    (row,) = _json_rows(str(hsd), "--tree-type", "rsrs")
    assert not any(o.startswith("tree_type=") for o in row["provenance"]["options"].split(";"))


def test_a_json_tree_without_tree_type_records_mitoleaf(tmp_path: Path) -> None:
    """A .json --tree is read as mitoLeaf when --tree-type is not given."""
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    tree = Path(__file__).parent / "fixtures" / "mitoleaf" / "tree-fragment.json"
    (row,) = _json_rows(str(hsd), "--tree", str(tree))
    assert "tree_type=mitoleaf" in row["provenance"]["options"].split(";")


def test_the_bundled_reference_through_a_link_is_named_rcrs(tmp_path: Path) -> None:
    """A path that resolves to the bundled reference is the bundled reference."""
    link = tmp_path / "rCRS.fasta"
    link.symlink_to(run.BUNDLED_REFERENCE)
    assert provenance.reference_name(str(link), run.BUNDLED_REFERENCE) == "rcrs"
