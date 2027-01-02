"""Every row of the exit-code table is triggered, and no other code is used (TASKS.md K5).

The table is the "Exit codes" block of ``evehap classify --help`` (docs/cli.md shows the
command's help; the agent skill's classify.md repeats the table). The triggers for 0 to 3
are M7's (``tests/error_triggers/``, each declaring its code and run by
``tests/test_error_guidance.py``); 130 and 141 need an interrupt or a closed pipe, which a
command line cannot cause, so they are made here.

"No other code" is checked three ways: every code a trigger declares is in the table, every
exit in the package (``sys.exit``, ``ctx.exit``, ``os._exit``, ``exit``, ``quit``, and
``SystemExit`` or click's ``Exit`` raised) exits with a code in the table, and
``evehap/exit_codes.py`` names the table's codes and no others. The one exit that is not
the command's is named in ``NOT_THE_COMMAND_S``: a worker process ending itself.
"""

from __future__ import annotations

import ast
import re
from collections.abc import Callable
from functools import cache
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


@cache
def _documented() -> frozenset[int]:
    """The codes of the "Exit codes" block of ``classify --help``, read when a test first
    asks, not when the module is collected."""
    result = CliRunner().invoke(
        main, ["classify", "--help"], terminal_width=200, catch_exceptions=False
    )
    assert result.exit_code == 0, result.output
    block = result.stdout.split("Exit codes:", 1)[1]
    return frozenset(int(code) for code in re.findall(r"^ +(\d+) {2,}\S", block, re.M))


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
    monkeypatch.setattr("evehap.run._load_phylotree", _raise(KeyboardInterrupt()))
    return CliRunner().invoke(
        main, ["classify", "-q", str(_na_hsd(tmp_path))], catch_exceptions=False
    )


def _pipe_closed(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Result:
    """The reader of standard output stops (``| head``) as the rows are written."""
    monkeypatch.setattr("evehap.cli.format_output", _raise(BrokenPipeError(32, "Broken pipe")))
    return CliRunner().invoke(
        main, ["classify", "-q", str(_na_hsd(tmp_path))], catch_exceptions=False
    )


def _from_trigger(code: int) -> Callable[[Path, pytest.MonkeyPatch], Result]:
    def run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Result:
        return CliRunner().invoke(
            main, _trigger(TRIGGER_OF[code]).build(tmp_path), catch_exceptions=False
        )

    return run


#: How each row of the table is caused
RUNS: dict[int, Callable[[Path, pytest.MonkeyPatch], Result]] = {
    **{code: _from_trigger(code) for code in TRIGGER_OF},
    130: _interrupted,
    141: _pipe_closed,
}


def _rows() -> list:
    """RUNS' codes, which test_every_row_has_a_way_to_cause_it holds to the table."""
    return [
        pytest.param(code, marks=[pytest.mark.slow] if code in SLOW_ROWS else [])
        for code in sorted(RUNS)
    ]


def test_the_table_has_the_codes_of_the_skill() -> None:
    """The skill's classify.md lists the codes the help lists."""
    text = " ".join(SKILL_CLASSIFY.read_text(encoding="utf-8").split())
    listed = text.split("Exit codes:", 1)[1].split("## ", 1)[0]
    found = {int(code) for code in re.findall(r"(?:^ *|; )(\d+) ", listed)}
    assert found == _documented()


def test_every_row_has_a_way_to_cause_it() -> None:
    assert set(RUNS) == _documented()


@pytest.mark.parametrize("code", _rows())
def test_each_row_is_triggered(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, code: int) -> None:
    assert RUNS[code](tmp_path, monkeypatch).exit_code == code


def test_each_m7_trigger_named_for_a_row_declares_its_code() -> None:
    declared = {code: _trigger(name).exit_code for code, name in TRIGGER_OF.items()}
    assert declared == {code: code for code in TRIGGER_OF}


def test_every_code_a_trigger_declares_is_in_the_table() -> None:
    assert {t.exit_code for t in TRIGGERS} - _documented() == set()


def test_the_exit_code_constants_are_the_table() -> None:
    constants = {value for name, value in vars(exit_codes).items() if name.startswith("EXIT_")}
    assert constants == _documented()


#: Names whose call ends the process: ``sys.exit``, ``ctx.exit``, ``os._exit`` and the
#: builtins ``exit`` and ``quit``
EXIT_FUNCTIONS = frozenset({"exit", "_exit", "quit"})
#: Exceptions that end the process with their code: ``SystemExit`` and click's ``Exit``
EXIT_EXCEPTIONS = frozenset({"SystemExit", "Exit"})


def _name(node: ast.expr) -> str:
    """The last name of ``node`` (``click.exceptions.Exit`` is ``Exit``); "" for others."""
    if isinstance(node, ast.Name):
        return node.id
    return node.attr if isinstance(node, ast.Attribute) else ""


def _exits(tree: ast.AST) -> list[tuple[int, int | str]]:
    """Each exit in ``tree`` as (line, code): a call of EXIT_FUNCTIONS, an EXIT_EXCEPTIONS
    built with a code (``raise SystemExit(4)``), or one raised bare (code 0)."""
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and _name(node.func) in EXIT_FUNCTIONS | EXIT_EXCEPTIONS:
            found.append((node.lineno, _code(node.args)))
        elif isinstance(node, ast.Raise) and node.exc is not None:
            if _name(node.exc) in EXIT_EXCEPTIONS:
                found.append((node.lineno, 0))
    return found


def _code(args: list[ast.expr]) -> int | str:
    """The code an exit given ``args`` exits with: a number, an EXIT_ constant's value, or
    0 for none; else its source, so that a new form is seen."""
    if not args:
        return 0
    arg = args[0]
    if isinstance(arg, ast.Constant) and isinstance(arg.value, int):
        return arg.value
    name = _name(arg)
    if name.startswith("EXIT_") and hasattr(exit_codes, name):
        return int(getattr(exit_codes, name))
    return ast.unparse(arg)


def _codes_used() -> dict[str, int | str]:
    """Each exit in the package, as file:line, with its code."""
    used = {}
    for path in sorted(PACKAGE.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for line, code in _exits(tree):
            used[f"{path.relative_to(PACKAGE)}:{line}"] = code
    return used


#: Exits that are not the command's, by the name of the code in the source, with why. The
#: table is of what ``evehap classify`` exits with, and these are never that
NOT_THE_COMMAND_S = {
    "ORPHAN_EXIT": (
        "evehap/worker_parent.py: a --workers worker process whose parent was killed ends "
        "itself so (TASKS.md R30). The parent is dead by then, so the command has already "
        "ended, by its signal; the worker's new parent is process 1 and no one reads the code"
    ),
}


def test_the_package_exits_only_with_codes_in_the_table() -> None:
    outside = {
        where: code
        for where, code in _codes_used().items()
        if code not in _documented() and code not in NOT_THE_COMMAND_S
    }
    assert outside == {}


def test_every_exit_named_as_not_the_command_s_is_still_there() -> None:
    assert set(NOT_THE_COMMAND_S) <= set(_codes_used().values())


def test_an_exit_that_is_not_the_command_s_is_in_a_worker_s_module_only() -> None:
    """The allowance is for the worker's own module: the same name used elsewhere, in
    the command's code, would be an exit of the command."""
    where = {w.split(":")[0] for w, code in _codes_used().items() if code in NOT_THE_COMMAND_S}
    assert where == {"worker_parent.py"}


def test_the_package_exit_scan_finds_the_exits() -> None:
    """The scan above sees something: classify's 1, 3 and 130 at least."""
    assert {1, 3, 130} <= set(_codes_used().values())


#: Every way of exiting the scan must see, each with its own code (5 to 13 are none of the
#: table's, as a new exit could be)
EVERY_FORM = """
import os, sys, click
from click.exceptions import Exit
sys.exit(5)
ctx.exit(6)
exit(7)
quit(8)
raise SystemExit(9)
raise click.exceptions.Exit(10)
raise Exit(11)
os._exit(12)
raise SystemExit
sys.exit(13)
"""


def test_the_exit_scan_sees_every_way_of_exiting() -> None:
    codes = [code for _, code in sorted(_exits(ast.parse(EVERY_FORM)))]
    assert codes == [5, 6, 7, 8, 9, 10, 11, 12, 0, 13]
