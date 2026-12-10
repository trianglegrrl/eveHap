"""A JSON tree that is not a mitoLeaf tree exits 3 with one line naming the file and what
is wrong, never a raw Python message; numeric options refuse values out of range with
exit 2 (TASKS.md B12)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core import mitoleaf_json
from evehap.core.mitoleaf_json import MAX_TREE_DEPTH, MAX_TREE_NODES, load_tree_json
from evehap.run import MITOLEAF_TREE_FIX, TREE_FIX, TREE_NOT_FOUND_FIX
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd

#: Nesting json.load itself cannot read (it raises RecursionError)
TOO_DEEP = 1_000_000  # deeper than json reads on every Python (3.14 reads 100,000)
#: Nodes in a chain one past the limit, which json.load still reads on every Python
#: (each node is two levels of nesting; 3.10 and 3.11 read under 1,000 levels)
DEEP_TREE = MAX_TREE_DEPTH + 1


def _nested(depth: int) -> str:
    """A chain of ``depth`` nodes, as JSON text (json.dumps recurses, so built by hand)."""
    opening = "".join(f'{{"name": "n{level}", "HG": "", "children": [' for level in range(1, depth))
    return f'{opening}{{"name": "n{depth}", "HG": "73G"}}' + "]}" * (depth - 1)


#: case -> (JSON text, a phrase the error line must hold)
BAD_TREES: dict[str, tuple[str, str]] = {
    "list": ("[1, 2]", "the top level is a list, not an object"),
    "scalar": ("42", "the top level is a number, not an object"),
    "string": ('"tree"', "the top level is text, not an object"),
    "child-not-object": (
        json.dumps({"name": "L", "children": [{"name": "A"}, 7]}),
        "node children[1] is a number, not an object",
    ),
    "children-not-list": (
        json.dumps({"name": "L", "children": {"name": "A"}}),
        "'children' of the top node is an object, not a list",
    ),
    "name-not-text": (
        json.dumps({"name": "L", "children": [{"name": 5}]}),
        "'name' of node children[0] is a number, not text",
    ),
    "hg-not-text": (
        json.dumps({"name": "L", "HG": ["73G"]}),
        "'HG' of the top node is a list, not text",
    ),
    "deep-tree": (_nested(DEEP_TREE), "nested deeper than"),
    "deep-json": ("[" * TOO_DEEP + "]" * TOO_DEEP, "nested too deeply to read"),
    "not-json": ("{not json", "not valid JSON"),
    "empty-object": ("{}", "holds no haplogroups"),
    "no-named-node": (
        json.dumps({"HG": "73G", "children": [{"HG": "263G"}]}),
        "holds no haplogroups",
    ),
    "unnamed-node": (
        json.dumps({"name": "L", "children": [{"name": "A"}, {"HG": "263G"}, {"HG": "750G"}]}),
        "node children[1] has no 'name'",
    ),
    "blank-name": (
        json.dumps({"name": "L", "children": [{"name": " "}]}),
        "node children[0] has no 'name'",
    ),
    "unnamed-top-node": (
        json.dumps({"HG": "73G", "children": [{"name": "A"}]}),
        "the top node has no 'name'",
    ),
    "node-named-root": (
        json.dumps({"name": "L", "children": [{"name": "root"}]}),
        "node children[0] is named 'root'",
    ),
    "duplicate-name": (
        json.dumps(
            {
                "name": "L",
                "children": [
                    {"name": "A", "children": [{"name": "B"}]},
                    {"name": "B"},
                    {"name": "A"},
                ],
            }
        ),
        "the name 'B' is given to more than one node",
    ),
    # ' L0' was a node apart from 'L0', and ' root ' passed the reserved check
    "leading-space": (
        json.dumps({"name": "L", "children": [{"name": "L0"}, {"name": " L0"}]}),
        "node children[1] is named ' L0': a name must not start or end with whitespace",
    ),
    "trailing-space": (
        json.dumps({"name": "L", "children": [{"name": "L0 "}]}),
        "node children[0] is named 'L0 ': a name must not start or end with whitespace",
    ),
    "spaced-root": (
        json.dumps({"name": "L", "children": [{"name": " root "}]}),
        "node children[0] is named ' root ': a name must not start or end with whitespace",
    ),
    "escape-in-name": (
        json.dumps({"name": "L", "children": [{"name": "H\x1b]0;x\x07"}]}),
        "node children[0] is named 'H\\x1b]0;x\\x07': a name must not hold a control or format character",
    ),
    "tab-in-name": (
        json.dumps({"name": "L\tH"}),
        "the top node is named 'L\\tH': a name must not hold a control or format character",
    ),
    "c1-in-name": (
        json.dumps({"name": "L", "children": [{"name": "H\u009b1"}]}),
        "a name must not hold a control or format character",
    ),
}


@pytest.fixture
def hsd(tmp_path: Path) -> Path:
    return write_hsd(tmp_path / "one.hsd", [("s1", haplotype("rcrs", "H1"))])


@pytest.mark.parametrize("case", sorted(BAD_TREES))
def test_a_bad_json_tree_exits_3_with_one_line(case: str, tmp_path: Path, hsd: Path) -> None:
    text, phrase = BAD_TREES[case]
    tree = tmp_path / "tree.json"
    tree.write_text(text)
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q", "--tree", str(tree)])
    assert result.exit_code == 3, result.output
    lines = result.stderr.strip().splitlines()
    assert len(lines) == 1, result.stderr
    assert lines[0].startswith(f"Error loading phylotree {tree}: ")
    assert phrase in lines[0]
    assert "object has no attribute" not in lines[0]


def test_a_json_tree_that_is_not_utf8_says_so(tmp_path: Path, hsd: Path) -> None:
    tree = tmp_path / "tree.json"
    tree.write_bytes(b'{"name": "L\xff"}')
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q", "--tree", str(tree)])
    assert result.exit_code == 3, result.output
    assert result.stderr.strip().splitlines() == [
        f"Error loading phylotree {tree}: not valid JSON: the file is not UTF-8 text; "
        f"{MITOLEAF_TREE_FIX}"
    ]


def test_a_json_tree_starting_with_a_utf8_bom_loads(tmp_path: Path, hsd: Path) -> None:
    tree = tmp_path / "tree.json"
    tree.write_bytes(b"\xef\xbb\xbf" + _nested(30).encode())
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q", "--tree", str(tree)])
    assert result.exit_code == 0, result.output


@pytest.mark.parametrize("text", ["<phylotree><unclosed>", "not xml at all"])
def test_an_xml_tree_error_says_what_a_tree_must_be(tmp_path: Path, hsd: Path, text: str) -> None:
    tree = tmp_path / "tree.xml"
    tree.write_text(text)
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q", "--tree", str(tree)])
    assert result.exit_code == 3, result.output
    lines = result.stderr.strip().splitlines()
    assert len(lines) == 1, result.stderr
    assert lines[0].startswith(f"Error loading phylotree {tree}: ")
    assert lines[0].endswith(
        f"a tree must be a PhyloTree XML file or an eveHap (mitoLeaf) JSON file; {TREE_FIX}"
    )


def test_a_tree_exactly_max_depth_deep_loads_and_one_deeper_is_refused(tmp_path: Path) -> None:
    deepest, too_deep = tmp_path / "deepest.json", tmp_path / "too_deep.json"
    deepest.write_text(_nested(MAX_TREE_DEPTH))
    too_deep.write_text(_nested(MAX_TREE_DEPTH + 1))
    assert load_tree_json(str(deepest))["name"] == "n1"
    with pytest.raises(ValueError, match=f"nested deeper than {MAX_TREE_DEPTH} nodes"):
        load_tree_json(str(too_deep))


def test_of_two_bad_siblings_the_first_in_the_file_is_named(tmp_path: Path) -> None:
    tree = tmp_path / "tree.json"
    tree.write_text(json.dumps({"name": "L", "children": [7, "text"]}))
    with pytest.raises(ValueError, match=r"^node children\[0\] is a number, not an object$"):
        load_tree_json(str(tree))


def test_a_good_json_tree_still_loads(tmp_path: Path, hsd: Path) -> None:
    tree = tmp_path / "tree.json"
    tree.write_text(_nested(30))
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q", "--tree", str(tree)])
    assert result.exit_code == 0, result.output


@pytest.mark.parametrize(
    "option", [["--top-n", "0"], ["--top-n", "-5"], ["--min-depth", "0"]], ids=str
)
def test_a_count_option_below_1_exits_2(option: list[str], hsd: Path) -> None:
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q", *option])
    assert result.exit_code == 2
    assert f"Invalid value for '{option[0]}'" in result.output


@pytest.mark.parametrize("value", ["0.5", "1.01", "-1"])
def test_a_major_fraction_out_of_range_exits_2(value: str, hsd: Path) -> None:
    result = CliRunner().invoke(main, ["classify", str(hsd), "--min-major-fraction", value])
    assert result.exit_code == 2


def test_top_n_1_is_accepted(hsd: Path) -> None:
    args = ["classify", str(hsd), "-q", "--output-format", "json", "--top-n", "1"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output


@pytest.mark.parametrize("name", ["rsrs", "rcrs"])
def test_a_bundled_tree_name_given_to_tree_suggests_tree_type(
    name: str, tmp_path: Path, hsd: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """--tree takes a path only; the old spelling --tree rsrs said only that
    the file was not found."""
    monkeypatch.chdir(tmp_path)
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q", "--tree", name])
    assert result.exit_code == 3, result.output
    assert result.stderr.strip().splitlines() == [
        f"Error: Tree file not found: {name} (did you mean --tree-type {name}?); "
        f"{TREE_NOT_FOUND_FIX}"
    ]


def test_a_missing_tree_path_gets_no_tree_type_hint(tmp_path: Path, hsd: Path) -> None:
    missing = tmp_path / "rsrs.json"
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q", "--tree", str(missing)])
    assert result.exit_code == 3, result.output
    assert result.stderr.strip() == f"Error: Tree file not found: {missing}; {TREE_NOT_FOUND_FIX}"


#: XML files that are not trees: no <phylotree> root, not XML, a node named with a
#: right-to-left override (refused, and written out in the message), and 5,000 nested
#: nodes, deeper than Python's recursion goes (``info`` printed a
#: RecursionError traceback)
NOT_TREES = {
    "other-root": "<x/>",
    "not-xml": "not xml at all",
    "rlo-name": '<phylotree><haplogroup name="H‮1"/></phylotree>',
    "deep-nested": "<phylotree>"
    + "".join(f'<haplogroup name="a{i}">' for i in range(5000))
    + "</haplogroup>" * 5000
    + "</phylotree>",
}


@pytest.mark.parametrize("case", sorted(NOT_TREES))
def test_info_on_an_xml_that_is_not_a_tree_says_so_in_one_line(tmp_path: Path, case: str) -> None:
    """``info`` printed a traceback (ValueError from load_xml)."""
    tree = tmp_path / f"bad‮{case}.xml"
    tree.write_text(NOT_TREES[case], encoding="utf-8")
    result = CliRunner().invoke(main, ["info", str(tree)])
    assert result.exit_code == 1, result.output
    assert isinstance(result.exception, SystemExit)  # an exit, not a raised error
    lines = result.stderr.strip().splitlines()
    assert len(lines) == 1, result.stderr
    assert lines[0].startswith(f"Error reading file: {tmp_path}/bad\\u202e{case}.xml: ")
    assert "‮" not in result.output + result.stderr


def test_info_says_a_too_deeply_nested_tree_is_nested_too_deeply(tmp_path: Path) -> None:
    """The line gave Python's "maximum recursion depth exceeded"."""
    tree = tmp_path / "deep.xml"
    tree.write_text(NOT_TREES["deep-nested"], encoding="utf-8")
    result = CliRunner().invoke(main, ["info", str(tree)])
    assert result.exit_code == 1, result.output
    assert f"{tree}: the tree is nested too deeply to read;" in result.stderr
    assert "recursion" not in result.stderr


@pytest.mark.parametrize("case", sorted(NOT_TREES))
def test_the_same_xml_is_refused_by_classify_tree_and_damage(
    tmp_path: Path, hsd: Path, case: str
) -> None:
    tree = tmp_path / f"{case}.xml"
    tree.write_text(NOT_TREES[case], encoding="utf-8")
    classify = CliRunner().invoke(main, ["classify", str(hsd), "-q", "--tree", str(tree)])
    assert classify.exit_code == 3, classify.output
    assert len(classify.stderr.strip().splitlines()) == 1, classify.stderr
    damage = CliRunner().invoke(main, ["damage", str(tree)])
    assert damage.exit_code == 1, damage.output
    assert isinstance(damage.exception, SystemExit)  # an exit, not a raised error


def _flat_tree(nodes: int) -> bytes:
    """A top node and ``nodes - 1`` children under it: ``nodes`` in all."""
    children = ",".join(f'{{"name":"N{i}","HG":"73G"}}' for i in range(nodes - 1))
    return f'{{"name":"top","HG":"","children":[{children}]}}'.encode()


def test_a_tree_of_max_tree_nodes_loads_and_one_more_is_refused_before_parsing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A dense tree of 1.39M flat nodes under the 64 MiB download cap took
    1.2 GB to check; the real tree has 6,409 nodes."""
    tree = tmp_path / "tree.json"
    tree.write_bytes(_flat_tree(MAX_TREE_NODES))
    assert load_tree_json(str(tree))["name"] == "top"
    tree.write_bytes(_flat_tree(MAX_TREE_NODES + 1))

    def unparsed(*args: object, **kwargs: object) -> None:
        raise AssertionError("parsed")

    monkeypatch.setattr(mitoleaf_json.json, "loads", unparsed)
    with pytest.raises(ValueError, match=f"more than {MAX_TREE_NODES:,} nodes"):
        load_tree_json(str(tree))


def test_a_bundled_tree_named_another_way_is_still_bundled() -> None:
    from evehap.run import INCOMPLETE_INSTALLATION, TREE_TYPES, _tree_fix

    bundled = Path(TREE_TYPES["rcrs"]["tree"])
    other_spelling = str(bundled.parent / ".." / bundled.parent.name / bundled.name)
    assert _tree_fix(other_spelling) == INCOMPLETE_INSTALLATION
