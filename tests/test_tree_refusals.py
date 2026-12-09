"""A tree that cannot be used is refused with exit 3, and a tree's warning is one plain
line (TASKS.md B19).

Seven such trees loaded and classified with exit 0 (every sample ``NA``), and a tree
without H2a2a1 printed Python's own warning format on stderr.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.phylotree import Phylotree
from evehap.errors import InputError

RCRS_FASTA = str(Path(__file__).parent.parent / "evehap" / "data" / "reference" / "rCRS.fasta")

BAD_XML = {
    "poly outside details": '<phylotree><haplogroup name="A"><poly>99999Q</poly></haplogroup></phylotree>',
    "no name": "<phylotree><haplogroup/></phylotree>",
    "empty poly": '<phylotree><haplogroup name="A"><poly/></haplogroup></phylotree>',
    "poly past the genome": (
        '<phylotree><haplogroup name="A"><details><poly>99999G</poly></details>'
        "</haplogroup></phylotree>"
    ),
    "unreadable poly": (
        '<phylotree><haplogroup name="A"><details><poly>73Q</poly></details>'
        "</haplogroup></phylotree>"
    ),
    "not XML": "this is not a tree",
    "another root": "<tree/>",
}
BAD_JSON = {
    "mutations is not a field": '{"name":"L","mutations":5}',
    "mutations list": '{"name":"L","mutations":[5]}',
    "nested": '{"name":"L","children":[{"name":"M","mutations":["73Q"]}]}',
    "null": '{"name":"L","children":[{"name":"M","mutations":[null]}]}',
    "not JSON": "{",
}


def _write(tmp_path: Path, suffix: str, text: str) -> Path:
    path = tmp_path / f"t{suffix}"
    path.write_text(text)
    return path


def _bad_trees() -> list:
    return [
        *((f"x-{name}", ".xml", text) for name, text in BAD_XML.items()),
        *((f"j-{name}", ".json", text) for name, text in BAD_JSON.items()),
    ]


@pytest.mark.filterwarnings("ignore::UserWarning")
@pytest.mark.parametrize(("name", "suffix", "text"), _bad_trees(), ids=lambda v: str(v)[:30])
def test_a_bad_tree_is_an_input_error(tmp_path: Path, name: str, suffix: str, text: str) -> None:
    path = _write(tmp_path, suffix, text)
    with pytest.raises(InputError):
        Phylotree.load(str(path))


@pytest.mark.parametrize(("name", "suffix", "text"), _bad_trees(), ids=lambda v: str(v)[:30])
def test_a_bad_tree_exits_3_naming_the_file(
    tmp_path: Path, name: str, suffix: str, text: str
) -> None:
    path = _write(tmp_path, suffix, text)
    result = CliRunner().invoke(main, ["classify", RCRS_FASTA, "-q", "--tree", str(path)])
    assert result.exit_code == 3, result.stderr
    assert "Error loading phylotree" in result.stderr
    assert str(path) in result.stderr
    assert "unexpected" not in result.stderr


def test_a_tree_without_the_rcrs_haplogroup_warns_in_eveHap_words(tmp_path: Path) -> None:
    tree = _write(
        tmp_path,
        ".xml",
        '<phylotree><haplogroup name="A"><details><poly>73G</poly></details></haplogroup>'
        "</phylotree>",
    )
    result = CliRunner().invoke(
        main, ["classify", RCRS_FASTA, "-q", "--tree", str(tree), "--root", "rcrs"]
    )
    assert result.exit_code == 0, result.stderr
    assert "UserWarning" not in result.stderr
    assert ".py:" not in result.stderr
    lines = [line for line in result.stderr.splitlines() if "H2a2a1" in line]
    assert len(lines) == 1
    assert lines[0].startswith("Warning: ")
    assert str(tree) in lines[0]
    assert "return cls" not in result.stderr


def test_a_tree_warning_is_one_line_in_info_too(tmp_path: Path) -> None:
    tree = _write(
        tmp_path,
        ".xml",
        '<phylotree><haplogroup name="A"><details><poly>73G</poly></details></haplogroup>'
        "</phylotree>",
    )
    result = CliRunner().invoke(main, ["info", str(tree), "--root", "rcrs"])
    assert "UserWarning" not in result.stderr
    assert len([line for line in result.stderr.splitlines() if "H2a2a1" in line]) == 1
