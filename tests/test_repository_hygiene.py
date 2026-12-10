"""Repository hygiene (TASKS.md L11): no editor workspace file is tracked, and the
scripts name no one's home directory."""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest
from _pytest.config.findpaths import CONFIG_LOADERS_BY_NAME

ROOT = Path(__file__).resolve().parent.parent
#: Built in parts, so this file does not itself name a home directory
HOME_PREFIXES = ("/" + "home/", "/" + "Users/")
needs_git = pytest.mark.skipif(not (ROOT / ".git").exists(), reason="needs a git checkout")


def _tracked() -> list[str]:
    out = subprocess.run(
        ["git", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True
    ).stdout
    return out.splitlines()


@needs_git
def test_no_editor_workspace_file_is_tracked() -> None:
    assert [f for f in _tracked() if f.endswith(".code-workspace")] == []


@needs_git
def test_scripts_and_validation_name_no_home_directory() -> None:
    for name in _tracked():
        if name.startswith(("scripts/", "validation/")) and name.endswith((".py", ".yaml")):
            text = (ROOT / name).read_text(encoding="utf-8")
            assert not any(prefix in text for prefix in HOME_PREFIXES), name


def test_pytest_ini_exists() -> None:
    """CI and AGENTS.md describe pytest.ini (TASKS.md K4)."""
    assert (ROOT / "pytest.ini").is_file()


@pytest.mark.parametrize(
    "name", sorted(set(CONFIG_LOADERS_BY_NAME) - {"pytest.ini"}), ids=lambda name: name
)
def test_no_other_file_configures_pytest(name: str) -> None:
    """pytest reads the first of these it finds, in CONFIG_LOADERS_BY_NAME's order, and
    ignores the rest: a pytest.toml, even empty, would override pytest.ini, and a later file
    with a pytest section would silently disagree with it (TASKS.md K4)."""
    path = ROOT / name
    assert not path.is_file() or CONFIG_LOADERS_BY_NAME[name](path) is None
