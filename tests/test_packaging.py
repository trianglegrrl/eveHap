"""The package version is written once, in ``evehap/__init__.py`` (TASKS.md L).

pyproject.toml carried a second, static ``version`` that the release workflow's tag check
did not read, so a tag could publish a wheel of another version. pyproject now reads the
version from ``evehap.__version__`` (setuptools ``attr``).
"""

import importlib.metadata
import re
from pathlib import Path

import pytest

import evehap

PYPROJECT = Path(__file__).parent.parent / "pyproject.toml"
# The [project] table: from its header to the next table header
PROJECT_TABLE = re.compile(r"^\[project\]\n(.*?)(?=^\[)", re.S | re.M)


def _project_table() -> str:
    if not PYPROJECT.is_file():
        pytest.skip("pyproject.toml is only present in a source tree")
    match = PROJECT_TABLE.search(PYPROJECT.read_text())
    assert match is not None, "pyproject.toml has no [project] table"
    return match.group(1)


def test_pyproject_has_no_static_version() -> None:
    table = _project_table()
    assert re.search(r"^version\s*=", table, re.M) is None
    assert re.search(r'^dynamic\s*=\s*\[[^\]]*"version"', table, re.M) is not None


def test_pyproject_reads_the_version_from_the_package() -> None:
    _project_table()
    assert re.search(
        r'^\[tool\.setuptools\.dynamic\]\nversion\s*=\s*\{\s*attr\s*=\s*"evehap\.__version__"\s*\}',
        PYPROJECT.read_text(),
        re.M,
    )


def test_the_installed_metadata_version_is_the_package_version() -> None:
    assert importlib.metadata.version("evehap") == evehap.__version__
