"""Every error says what to do (TASKS.md M7, after popmix): it names the file, the line or
record where one applies, what was expected, and the option or command that fixes it.

The triggers are in ``tests/error_triggers.py``; a new error gets one there.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.cli import main
from tests.error_triggers import TRIGGERS, Trigger

IDS = [trigger.name for trigger in TRIGGERS]


def _run(trigger: Trigger, tmp_path: Path) -> Result:
    return CliRunner().invoke(main, trigger.build(tmp_path))


@pytest.mark.parametrize("trigger", TRIGGERS, ids=IDS)
def test_the_exit_code_is_unchanged(trigger: Trigger, tmp_path: Path) -> None:
    assert _run(trigger, tmp_path).exit_code == trigger.exit_code


@pytest.mark.parametrize("trigger", [t for t in TRIGGERS if t.file], ids=lambda t: t.name)
def test_the_error_names_the_file(trigger: Trigger, tmp_path: Path) -> None:
    assert trigger.file in _run(trigger, tmp_path).stderr


@pytest.mark.parametrize("trigger", [t for t in TRIGGERS if t.record], ids=lambda t: t.name)
def test_the_error_names_the_record(trigger: Trigger, tmp_path: Path) -> None:
    assert trigger.record in _run(trigger, tmp_path).stderr


@pytest.mark.parametrize("trigger", TRIGGERS, ids=IDS)
def test_the_error_names_the_fix(trigger: Trigger, tmp_path: Path) -> None:
    assert trigger.fix in _run(trigger, tmp_path).stderr


def test_every_trigger_has_its_own_name() -> None:
    assert len(set(IDS)) == len(IDS)
