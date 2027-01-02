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
from tests.truth.haplotype import haplotype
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


# The rsrs tree's own weights are the file made from Haplogrep's (TASKS.md A44)
@pytest.mark.parametrize(
    ("tree_type", "weights"),
    [("rcrs", "weights-rcrs.txt"), ("rsrs", "weights-rsrs-branch-counts.txt")],
)
def test_a_row_names_the_version_and_the_bundled_files(
    tmp_path: Path, tree_type: str, weights: str
) -> None:
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    (row,) = _json_rows(str(hsd), "--tree-type", tree_type)
    provenance = row["provenance"]
    assert provenance == {
        "evehap_version": __version__,
        "tree_sha256": _notice_sha256(f"phylotree/tree-{tree_type}.xml"),
        "weights_sha256": _notice_sha256(f"phylotree/{weights}"),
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


def test_a_json_tree_without_tree_type_records_mitoleaf(tmp_path: Path) -> None:
    """A .json --tree is read as mitoLeaf when --tree-type is not given."""
    hsd = write_hsd(tmp_path / "a.hsd", [("s1", haplotype("rcrs", "H1"))])
    tree = Path(__file__).parent / "fixtures" / "mitoleaf" / "tree-fragment.json"
    (row,) = _json_rows(str(hsd), "--tree", str(tree))
    assert "tree_type=mitoleaf" in row["provenance"]["options"].split(";")
