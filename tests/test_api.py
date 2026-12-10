"""``evehap.classify``: the one public entry point gives the rows ``evehap classify`` writes
(TASKS.md I1).

The command and the function share the steps that check the options, load the tree and
read the input, so a row of one is a row of the other. These tests hold them to it on
fixtures of three formats and two trees, and hold the function's keywords to the
command's options and defaults.
"""

from __future__ import annotations

import ast
import inspect
import subprocess
import sys
import threading
from pathlib import Path
from typing import Any, NamedTuple

import pytest
from click.testing import CliRunner

import evehap
from evehap import resources, run
from evehap.cli import classify as classify_command
from evehap.cli import format_output, main
from evehap.errors import ReferenceDataError

FIXTURES = Path(__file__).parent / "fixtures"
BAM = FIXTURES / "ERR1341839.chrM.bam"
#: (input, tree type): a BAM, a multi-sample HSD and a 23andMe export. Each takes over a
#: second, so all but the array are marked slow by hand until tests/durations.json is
#: refreshed (tests/slow_tests.py); the array keeps a comparison in the fast tier
INPUTS = [
    pytest.param(("ERR1341839.chrM.bam", "rcrs"), marks=pytest.mark.slow, id="bam-rcrs"),
    pytest.param(("synthetic_samples.hsd", "rsrs"), marks=pytest.mark.slow, id="hsd-rsrs"),
    pytest.param(("arrays/yoruba_23andme.txt", "rcrs17"), id="array-rcrs17"),
]
#: The keyword whose default differs from the option's: None is "not given", which is
#: the option's default (rcrs), or mitoleaf for a .json tree, as the command reads it
NOT_GIVEN = {"tree_type": "rcrs"}


def _cli_output(args: list[str]) -> str:
    result = CliRunner().invoke(main, ["classify", *args, "-q"])
    assert result.exit_code == 0, result.output
    return result.stdout


def _option_defaults() -> dict[str, object]:
    """Each option's value when it is not given, as click reads the command line."""
    args = [str(FIXTURES / "ERR1341839.chrM.bam")]
    return classify_command.make_context("classify", args, resilient_parsing=True).params


def test_classify_is_public() -> None:
    assert "classify" in evehap.__all__


class Both(NamedTuple):
    """One input classified once by each: the function's rows, the command's TSV
    (stdout) and JSON (--json-output) from the same run."""

    rows: list
    tsv: str
    json: str


@pytest.fixture(scope="module", params=INPUTS)
def both(request: pytest.FixtureRequest, tmp_path_factory: pytest.TempPathFactory) -> Both:
    name, tree_type = request.param
    path = str(FIXTURES / name)
    json_file = tmp_path_factory.mktemp("cli") / "rows.json"
    tsv = _cli_output([path, "--tree-type", tree_type, "--json-output", str(json_file)])
    return Both(evehap.classify(path, tree_type=tree_type), tsv, json_file.read_text())


def test_the_function_gives_the_command_s_tsv(both: Both) -> None:
    assert format_output(both.rows, "tsv") + "\n" == both.tsv


def test_the_function_gives_the_command_s_json(both: Both) -> None:
    assert format_output(both.rows, "json") + "\n" == both.json


@pytest.mark.slow
def test_the_damage_filter_gives_the_command_s_rows() -> None:
    path = str(FIXTURES / "ERR1341819.chrM.bam")
    rows = evehap.classify(path, damage_filter=True, min_depth=2)
    expected = _cli_output([path, "--damage-filter", "--min-depth", "2", "--output-format", "json"])
    assert format_output(rows, "json") + "\n" == expected


KEYWORDS = [
    p for p in inspect.signature(evehap.classify).parameters.values() if p.kind == p.KEYWORD_ONLY
]


@pytest.mark.parametrize("keyword", KEYWORDS, ids=lambda p: p.name)
def test_every_keyword_is_an_option_with_its_default(keyword: inspect.Parameter) -> None:
    default = NOT_GIVEN.get(keyword.name, keyword.default)
    assert _option_defaults()[keyword.name] == default


def test_a_missing_input_raises_file_not_found(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match="absent.bam"):
        evehap.classify(tmp_path / "absent.bam")


def test_an_unreadable_input_raises_permission_error(tmp_path: Path) -> None:
    """click.Path(exists=True) refuses a file it cannot read; a directory it lets through,
    to a failed row, and so does the function."""
    locked = tmp_path / "locked.hsd"
    locked.write_text("")
    locked.chmod(0)
    with pytest.raises(PermissionError, match="locked.hsd"):
        evehap.classify(locked)


def test_a_directory_gives_the_command_s_failed_row(tmp_path: Path) -> None:
    (row,) = evehap.classify(tmp_path)
    assert row.error == f"{tmp_path}: is a directory, not an input file; give the files in it"


def test_root_without_a_tree_raises_value_error() -> None:
    with pytest.raises(ValueError, match="--root states the root of a --tree file"):
        evehap.classify(BAM, root="rcrs")


ARRAY = FIXTURES / "arrays" / "yoruba_23andme.txt"
MITOLEAF_TREE = FIXTURES / "mitoleaf" / "tree-fragment.json"


@pytest.mark.slow
@pytest.mark.parametrize(
    ("keywords", "args"),
    [
        (
            {"tree": str(resources.TREE_TYPES["rcrs"]["tree"]), "root": "rcrs"},
            ["--tree", str(resources.TREE_TYPES["rcrs"]["tree"]), "--root", "rcrs"],
        ),
        ({"tree": str(MITOLEAF_TREE)}, ["--tree", str(MITOLEAF_TREE)]),
        ({"top_n": 3}, ["--top-n", "3"]),
    ],
    ids=["root-with-tree", "mitoleaf-json-tree", "top-n"],
)
def test_the_keywords_give_the_options_rows(keywords: dict, args: list[str]) -> None:
    """top_n needs JSON output on the command line; the function has no output format,
    so it takes top_n alone and keeps the alternatives in the rows."""
    rows = evehap.classify(ARRAY, **keywords)
    expected = _cli_output([str(ARRAY), *args, "--output-format", "json"])
    assert format_output(rows, "json") + "\n" == expected


def test_an_unknown_tree_type_raises_value_error() -> None:
    with pytest.raises(ValueError, match="tree_type"):
        evehap.classify(FIXTURES / "ERR1341839.chrM.bam", tree_type="build18")


def test_an_option_the_command_refuses_raises_value_error() -> None:
    with pytest.raises(ValueError, match="--sample-id"):
        evehap.classify(FIXTURES / "ERR1341839.chrM.bam", sample_id="x")


def test_a_tree_that_cannot_be_found_raises_reference_data_error(tmp_path: Path) -> None:
    with pytest.raises(ReferenceDataError, match="Tree file not found"):
        evehap.classify(FIXTURES / "ERR1341839.chrM.bam", tree=str(tmp_path / "absent.xml"))


#: The --tree warning of a copy of the Build 17 rCRS tree read as another type
BUILD17_WARNING = "this is the PhyloTree Build 17 rCRS tree"


@pytest.mark.slow
def test_concurrent_calls_leave_stderr_as_it_was() -> None:
    """Three calls at once, three times: none leaves ``sys.stderr`` replaced."""
    before = sys.stderr
    path = str(FIXTURES / "arrays" / "yoruba_23andme.txt")
    for _ in range(3):
        threads = [threading.Thread(target=evehap.classify, args=(path,)) for _ in range(3)]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
    assert sys.stderr is before


def _build17_copy(tmp_path: Path) -> str:
    copy = tmp_path / "copy.xml"
    copy.write_bytes((resources.PHYLOTREE_DIR / "tree-rcrs17.xml").read_bytes())
    return str(copy)


def test_a_tree_warning_is_printed_once(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    evehap.classify(FIXTURES / "arrays" / "yoruba_23andme.txt", tree=_build17_copy(tmp_path))
    assert capsys.readouterr().err.count(BUILD17_WARNING) == 1


def test_a_tree_warning_is_printed_when_loading_then_fails(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """The warning is printed as the tree is read, not held for the error's message: the
    copy is read from the wrong root, which fails after it is recognised."""
    with pytest.raises(ReferenceDataError):
        evehap.classify(BAM, tree=_build17_copy(tmp_path), root="rsrs")
    assert BUILD17_WARNING in capsys.readouterr().err


def test_a_reference_data_error_is_one_line(tmp_path: Path) -> None:
    with pytest.raises(ReferenceDataError) as raised:
        evehap.classify(BAM, tree=_build17_copy(tmp_path), root="rsrs")
    assert "\n" not in str(raised.value)


def _imported(module: str) -> set[str]:
    """The modules ``evehap/<module>.py`` imports by name."""
    tree = ast.parse((Path(evehap.__file__).parent / f"{module}.py").read_text())
    names = {a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
    froms = [n for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)]
    names |= {n.module or "" for n in froms}
    return names | {f"{n.module}.{a.name}" for n in froms for a in n.names}


@pytest.mark.parametrize("module", ["api", "run", "inputs", "download_pins"])
def test_the_shared_steps_and_the_api_import_no_click(module: str) -> None:
    assert {m for m in _imported(module) if m.split(".")[0] == "click"} == set()


def test_the_api_does_not_load_the_download_command() -> None:
    """The pins run.py checks a tree against live in evehap.download_pins, so the
    library path does not load evehap.downloads, a click command."""
    code = "import sys, evehap.api; print('evehap.downloads' in sys.modules)"
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert done.stdout == "False\n", done.stderr


def test_the_api_does_not_import_the_command_line() -> None:
    assert "evehap.cli" not in _imported("api")


def _click_option(name: str) -> Any:
    return next(p for p in classify_command.params if p.name == name)


@pytest.mark.parametrize("name", sorted(run.OPTION_CHOICES))
def test_the_api_takes_the_choices_the_option_takes(name: str) -> None:
    assert sorted(run.OPTION_CHOICES[name]) == sorted(_click_option(name).type.choices)


@pytest.mark.parametrize("name", sorted(run.OPTION_RANGES))
def test_the_api_takes_the_range_the_option_takes(name: str) -> None:
    kind = _click_option(name).type
    wanted = run.OPTION_RANGES[name]
    assert (kind.min, kind.max, kind.min_open, type(kind).__name__) == (
        wanted.low,
        wanted.high,
        wanted.low_open,
        "IntRange" if wanted.integer else "FloatRange",
    )


@pytest.mark.parametrize(
    "keywords",
    [
        {"min_depth": 1.5},
        {"min_depth": True},
        {"min_depth": 0},
        {"top_n": "3"},
        {"top_n": 0},
        {"min_major_fraction": 0.5},
        {"min_major_fraction": "0.9"},
        {"tree_type": "build18"},
        {"root": "yri"},
        {"library_type": "triple-stranded"},
        {"input_format": "sam"},
    ],
    ids=lambda k: "-".join(f"{n}={v!r}" for n, v in k.items()),
)
def test_a_keyword_the_option_would_refuse_raises_value_error(keywords: dict) -> None:
    name = next(iter(keywords))
    with pytest.raises(ValueError, match=name):
        evehap.classify(BAM, **keywords)
