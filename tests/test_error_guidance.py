"""Every error says what to do (TASKS.md M7, after popmix): it names the file, the line or
record where one applies, what was expected, and the option or command that fixes it.

The triggers are in ``tests/error_triggers/``; a new error gets one in its area's module. A
trigger whose message gives no fix carries the reason in ``no_fix``.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.cli import main
from tests.error_triggers import TRIGGERS, Trigger

IDS = [trigger.name for trigger in TRIGGERS]


def _params(triggers: list[Trigger]) -> list:
    """``triggers`` as parameters named for them, a slow one marked slow."""
    return [
        pytest.param(t, id=t.name, marks=[pytest.mark.slow] if t.slow else []) for t in triggers
    ]


def _run(trigger: Trigger, tmp_path: Path) -> Result:
    return CliRunner().invoke(main, trigger.build(tmp_path))


def _in(words: str, tmp_path: Path) -> str:
    """``words`` with ``$TMP`` standing for the trigger's directory."""
    return words.replace("$TMP", str(tmp_path))


@pytest.mark.parametrize("trigger", _params(TRIGGERS))
def test_the_exit_code_is_unchanged(trigger: Trigger, tmp_path: Path) -> None:
    assert _run(trigger, tmp_path).exit_code == trigger.exit_code


@pytest.mark.parametrize("trigger", _params([t for t in TRIGGERS if t.file]))
def test_the_error_names_the_file(trigger: Trigger, tmp_path: Path) -> None:
    assert _in(str(trigger.file), tmp_path) in _run(trigger, tmp_path).stderr


@pytest.mark.parametrize("trigger", _params([t for t in TRIGGERS if t.record]))
def test_the_error_names_the_record(trigger: Trigger, tmp_path: Path) -> None:
    assert _in(str(trigger.record), tmp_path) in _run(trigger, tmp_path).stderr


@pytest.mark.parametrize("trigger", _params(TRIGGERS))
def test_the_error_says_what_was_expected(trigger: Trigger, tmp_path: Path) -> None:
    assert _in(trigger.expected, tmp_path) in _run(trigger, tmp_path).stderr


WITH_FIX = [t for t in TRIGGERS if t.fix is not None]
WITHOUT_FIX = [t for t in TRIGGERS if t.fix is None]


@pytest.mark.parametrize("trigger", _params(WITH_FIX))
def test_the_error_names_the_fix(trigger: Trigger, tmp_path: Path) -> None:
    assert _in(str(trigger.fix), tmp_path) in _run(trigger, tmp_path).stderr


@pytest.mark.parametrize("trigger", WITHOUT_FIX, ids=lambda t: t.name)
def test_an_error_without_a_fix_says_why_not(trigger: Trigger) -> None:
    assert trigger.no_fix


def test_every_trigger_has_its_own_name() -> None:
    assert len(set(IDS)) == len(IDS)


@pytest.mark.parametrize("trigger", WITH_FIX, ids=lambda t: t.name)
def test_a_trigger_with_a_fix_states_no_gap(trigger: Trigger) -> None:
    assert trigger.no_fix is None
