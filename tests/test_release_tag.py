"""release.yml's tag check, ``.github/scripts/release_tag.py`` (TASKS.md L6): a final
version tag prints ``true``, a pre- or dev-release ``false``, a local version or a tag
that is not a version is refused."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parent.parent / ".github" / "scripts" / "release_tag.py"
WORKFLOW = Path(__file__).parent.parent / ".github" / "workflows" / "release.yml"


def _run(tag: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), tag], capture_output=True, text=True, check=False
    )


@pytest.mark.parametrize(
    "tag, final",
    [("v1.0.0", "true"), ("v1.0.0rc1", "false"), ("v1.0.0a1", "false"), ("v1.0.0.dev1", "false")],
)
def test_a_version_tag_says_whether_it_is_final(tag: str, final: str) -> None:
    result = _run(tag)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == final


@pytest.mark.parametrize("tag", ["v1.0.0+local", "vnot-a-version", "1.0.0"])
def test_a_local_or_malformed_tag_is_refused(tag: str) -> None:
    result = _run(tag)
    assert result.returncode != 0
    assert tag in result.stderr
    assert result.stdout == ""


def test_the_release_workflow_runs_the_script() -> None:
    assert 'python .github/scripts/release_tag.py "$TAG"' in WORKFLOW.read_text()
