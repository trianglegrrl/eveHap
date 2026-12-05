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
    [
        ("v1.0.0", "true"),
        ("v1.0.0rc1", "false"),
        ("v1.0.0a1", "false"),
        ("v1.0.0.dev1", "false"),
        # PEP 440: a post-release is a final release; a dev release of one is not
        ("v1.0.0.post1", "true"),
        ("v1.0.0.post1.dev1", "false"),
    ],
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


def test_a_version_without_the_v_prefix_is_refused_for_that() -> None:
    # "10.0.0" minus its first character is still a version: refused for the prefix
    result = _run("10.0.0")
    assert result.returncode == 1
    assert "does not start with 'v'" in result.stderr
