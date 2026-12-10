"""Every row of the exit-code table is triggered, and no other code is used (TASKS.md K5).

The table is the "Exit codes" block of ``evehap classify --help`` (docs/cli.md shows the
command's help; the agent skill's classify.md repeats the table). The triggers for 0 to 3
are M7's (``tests/error_triggers/``, each declaring its code and run by
``tests/test_error_guidance.py``); 130 and 141 need an interrupt or a closed pipe, which a
command line cannot cause, so they are made here.

"No other code" is checked three ways: every code a trigger declares is in the table, every
``sys.exit``, ``ctx.exit`` and ``exit`` in the package exits with a code in the table, and
``evehap/exit_codes.py`` names the table's codes and no others.
"""

from __future__ import annotations

import ast
import re
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner, Result

import evehap.exit_codes as exit_codes
from evehap.cli import main
from tests.error_triggers import TRIGGERS, Trigger

PACKAGE = Path(__file__).resolve().parent.parent / "evehap"
SKILL_CLASSIFY = PACKAGE / "skill" / "commands" / "classify.md"
#: The trigger of each table row M7 has one for: the fastest of its code
TRIGGER_OF = {0: "hsd-unreadable-poly", 1: "hsd-bad-range", 2: "top-n-tsv", 3: "tree-not-found"}
#: Rows that take a second (a whole classification)
SLOW_ROWS = frozenset({0, 141})


def _help_table() -> dict[int, str]:
    """The "Exit codes" block of ``classify --help``: each code and its first line."""
    text = CliRunner().invoke(main, ["classify", "--help"], terminal_width=200).stdout
    block = text.split("Exit codes:", 1)[1]
    return {int(code): what for code, what in re.findall(r"^ +(\d+) {2,}(\S.*)$", block, re.M)}


DOCUMENTED = frozenset(_help_table())


def _trigger(name: str) -> Trigger:
    (trigger,) = [t for t in TRIGGERS if t.name == name]
    return trigger


def _na_hsd(directory: Path) -> Path:
    """An HSD sample observed at ten positions: an NA call, a classified sample."""
    path = directory / "na.hsd"
    path.write_text("s1\t1-10\t?\n")
    return path


def _raise(error: BaseException) -> Callable[..., Any]:
    def raising(*args: object, **kwargs: object) -> Any:
        raise error

    return raising


def _interrupted(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Result:
    """Ctrl-C while the tree loads."""
    monkeypatch.setattr("evehap.cli._load_phylotree", _raise(KeyboardInterrupt()))
    return CliRunner().invoke(main, ["classify", "-q", str(_na_hsd(tmp_path))])


def _pipe_closed(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Result:
    """The reader of standard output stops (``| head``) as the rows are written."""
    monkeypatch.setattr("evehap.cli.format_output", _raise(BrokenPipeError(32, "Broken pipe")))
    return CliRunner().invoke(main, ["classify", "-q", str(_na_hsd(tmp_path))])


def _from_trigger(code: int) -> Callable[[Path, pytest.MonkeyPatch], Result]:
    def run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Result:
        return CliRunner().invoke(main, _trigger(TRIGGER_OF[code]).build(tmp_path))

    return run


#: How each row of the table is caused
RUNS: dict[int, Callable[[Path, pytest.MonkeyPatch], Result]] = {
    **{code: _from_trigger(code) for code in TRIGGER_OF},
    130: _interrupted,
    141: _pipe_closed,
}


def _rows() -> list:
    return [
        pytest.param(code, marks=[pytest.mark.slow] if code in SLOW_ROWS else [])
        for code in sorted(DOCUMENTED)
    ]


def test_the_table_has_the_codes_of_the_skill() -> None:
    """The skill's classify.md lists the codes the help lists."""
    text = " ".join(SKILL_CLASSIFY.read_text(encoding="utf-8").split())
    listed = text.split("Exit codes:", 1)[1].split("## ", 1)[0]
    found = {int(code) for code in re.findall(r"(?:^ *|; )(\d+) ", listed)}
    assert found == DOCUMENTED


def test_every_row_has_a_way_to_cause_it() -> None:
    assert set(RUNS) == DOCUMENTED


@pytest.mark.parametrize("code", _rows())
def test_each_row_is_triggered(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, code: int) -> None:
    assert RUNS[code](tmp_path, monkeypatch).exit_code == code


def test_each_m7_trigger_named_for_a_row_declares_its_code() -> None:
    declared = {code: _trigger(name).exit_code for code, name in TRIGGER_OF.items()}
    assert declared == {code: code for code in TRIGGER_OF}


def test_every_code_a_trigger_declares_is_in_the_table() -> None:
    assert {t.exit_code for t in TRIGGERS} - DOCUMENTED == set()


def test_the_exit_code_constants_are_the_table() -> None:
    constants = {value for name, value in vars(exit_codes).items() if name.startswith("EXIT_")}
    assert constants == DOCUMENTED


def _exit_calls(tree: ast.AST) -> list[ast.Call]:
    """``sys.exit(...)``, ``ctx.exit(...)`` and the builtins ``exit`` and ``quit``."""
    calls = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        if isinstance(func, ast.Attribute) and func.attr == "exit":
            calls.append(node)
        elif isinstance(func, ast.Name) and func.id in {"exit", "quit"}:
            calls.append(node)
    return calls


def _code(call: ast.Call) -> int | str:
    """The code ``call`` exits with: a number, an EXIT_ constant's value, or 0 for none;
    else its source, so that a new form is seen."""
    if not call.args:
        return 0
    arg = call.args[0]
    if isinstance(arg, ast.Constant) and isinstance(arg.value, int):
        return arg.value
    name = arg.id if isinstance(arg, ast.Name) else getattr(arg, "attr", "")
    if name.startswith("EXIT_") and hasattr(exit_codes, name):
        return int(getattr(exit_codes, name))
    return ast.unparse(arg)


def _codes_used() -> dict[str, int | str]:
    """Each exit in the package, as file:line, with its code."""
    used = {}
    for path in sorted(PACKAGE.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for call in _exit_calls(tree):
            used[f"{path.relative_to(PACKAGE)}:{call.lineno}"] = _code(call)
    return used


def test_the_package_exits_only_with_codes_in_the_table() -> None:
    outside = {where: code for where, code in _codes_used().items() if code not in DOCUMENTED}
    assert outside == {}


def test_the_package_exit_scan_finds_the_exits() -> None:
    """The scan above sees something: classify's 1, 3 and 130 at least."""
    assert {1, 3, 130} <= set(_codes_used().values())
