"""The planted-fault runner (``scripts/planted_faults.py``) and its list
(``tests/planted_faults.json``): a fault that cannot be planted is an error, and every
fault of the list can be planted in the tree as it stands."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
_SPEC = importlib.util.spec_from_file_location(
    "planted_faults", ROOT / "scripts" / "planted_faults.py"
)
assert _SPEC is not None and _SPEC.loader is not None
tool = importlib.util.module_from_spec(_SPEC)
sys.modules["planted_faults"] = tool
_SPEC.loader.exec_module(tool)
BASELINE, FAULTS, StaleFault = tool.BASELINE, tool.FAULTS, tool.StaleFault
not_passed, planted, summary = tool.not_passed, tool.planted, tool.summary

LISTED = json.loads(FAULTS.read_text(encoding="utf-8"))


def _tree(tmp_path: Path) -> Path:
    (tmp_path / "code.py").write_text("LIMIT = 9\nOTHER = 1\n", encoding="utf-8")
    return tmp_path


def test_a_fault_is_planted_in_the_text_and_not_in_the_file(tmp_path: Path) -> None:
    tree = _tree(tmp_path)
    texts = planted(tree, [{"file": "code.py", "old": "LIMIT = 9", "new": "LIMIT = 8"}])
    assert (texts[tree / "code.py"], (tree / "code.py").read_text()) == (
        "LIMIT = 8\nOTHER = 1\n",
        "LIMIT = 9\nOTHER = 1\n",
    )


def test_a_second_edit_of_a_file_is_made_on_the_first(tmp_path: Path) -> None:
    edits = [
        {"file": "code.py", "old": "LIMIT = 9", "new": "LIMIT = 8"},
        {"file": "code.py", "old": "LIMIT = 8", "new": "LIMIT = 7"},
    ]
    assert list(planted(_tree(tmp_path), edits).values()) == ["LIMIT = 7\nOTHER = 1\n"]


def test_a_fault_whose_text_is_not_found_is_an_error(tmp_path: Path) -> None:
    with pytest.raises(StaleFault, match="code.py: text not found"):
        planted(_tree(tmp_path), [{"file": "code.py", "old": "LIMIT = 10", "new": "LIMIT = 8"}])


def test_the_tests_that_did_not_pass_are_read_from_the_summary() -> None:
    output = (
        "FAILED tests/test_a.py::test_one[a - b] - assert 1 == 2\n"
        "ERROR tests/test_b.py::test_two\n"
        "1 failed, 3 passed, 1 error in 0.1s\n"
    )
    assert not_passed(output) == ["tests/test_a.py::test_one[a", "tests/test_b.py::test_two"]


def _result(failed: list[str], error: str | None = None) -> dict:
    return {"what": "", "failed": failed, "tail": "", "error": error}


def test_the_summary_names_the_faults_no_test_fails_under() -> None:
    results = {BASELINE: _result([]), "A": _result(["t"]), "B": _result([]), "C": _result([])}
    assert summary(results) == "3 faults, a test fails under 1; not killed: B, C"


def test_the_summary_of_faults_all_killed_says_none() -> None:
    results = {BASELINE: _result([]), "A": _result(["t"])}
    assert summary(results) == "1 faults, a test fails under 1; not killed: none"


def test_a_stale_fault_is_in_the_summary_as_an_error_and_not_as_killed() -> None:
    results = {BASELINE: _result([]), "A": _result(["t"]), "B": _result([], "text not found")}
    assert summary(results) == (
        "2 faults, a test fails under 1; not killed: none; text not found (errors): B"
    )


def test_the_ids_of_the_list_are_each_one_fault() -> None:
    ids = [fault["id"] for fault in LISTED["faults"]]
    assert sorted(set(ids)) == sorted(ids)


@pytest.mark.parametrize("path", LISTED["tests"])
def test_the_list_s_tests_exist(path: str) -> None:
    assert (ROOT / path).is_file()


@pytest.mark.parametrize("fault", LISTED["faults"], ids=[f["id"] for f in LISTED["faults"]])
def test_every_fault_of_the_list_can_be_planted_in_this_tree(fault: dict) -> None:
    """A change to a line a fault replaces makes the fault stale: write it again."""
    assert planted(ROOT, fault["edits"]) != {}
