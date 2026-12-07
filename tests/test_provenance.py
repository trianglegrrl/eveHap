"""Every row records what it was made with (TASKS.md G5).

A row named its tree as ``rcrs`` or a path, nothing else: not the eveHap version, which
copy of the tree or weights, the reference, or the options that change calls.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap import __version__
from evehap.cli import main
from evehap.notice import bundled_sources
from evehap.output.provenance import PROVENANCE_COLUMNS
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd

BAM = Path(__file__).parent / "fixtures" / "ERR1341839.chrM.bam"
REFERENCE = Path(__file__).parents[1] / "evehap" / "data" / "reference" / "rCRS.fasta"


def _notice_sha256(name: str) -> str:
    (source,) = [s for s in bundled_sources() if s.file == name]
    return source.sha256


def _json_rows(*args: str) -> list:
    result = CliRunner().invoke(main, ["classify", *args, "-q", "--output-format", "json"])
    return json.loads(result.stdout)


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
        "reference_sha256": _notice_sha256("reference/rCRS.fasta"),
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
    assert "damage_filter=on" in options and "library_type=single-stranded" in options
    assert "min_depth=2" in options


def test_a_reference_given_by_path_is_named_by_it(tmp_path: Path) -> None:
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    copy = tmp_path / "ref.fasta"
    copy.write_bytes(REFERENCE.read_bytes())
    (row,) = _json_rows(str(hsd), "--reference", str(copy))
    assert row["provenance"]["reference"] == str(copy)
    assert row["provenance"]["reference_sha256"] == _notice_sha256("reference/rCRS.fasta")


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
