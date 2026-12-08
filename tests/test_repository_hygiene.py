"""Repository hygiene (TASKS.md L11): no editor workspace file is tracked, and the
scripts name no one's home directory."""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
#: Built in parts, so this file does not itself name a home directory
HOME_PREFIXES = ("/" + "home/", "/" + "Users/")
pytestmark = pytest.mark.skipif(not (ROOT / ".git").exists(), reason="needs a git checkout")


def _tracked() -> list[str]:
    out = subprocess.run(
        ["git", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True
    ).stdout
    return out.splitlines()


def test_no_editor_workspace_file_is_tracked() -> None:
    assert [f for f in _tracked() if f.endswith(".code-workspace")] == []


def test_scripts_and_validation_name_no_home_directory() -> None:
    for name in _tracked():
        if name.startswith(("scripts/", "validation/")) and name.endswith((".py", ".yaml")):
            text = (ROOT / name).read_text(encoding="utf-8")
            assert not any(prefix in text for prefix in HOME_PREFIXES), name
