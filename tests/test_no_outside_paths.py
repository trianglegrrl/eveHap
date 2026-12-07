"""Tests, scripts and configuration name no fixed path outside the repository.

A test that names a path in someone's home directory reads another user's files on a shared
machine (and errs with PermissionError there instead of skipping). Data kept outside the
repository is reached only through ``tests/external_data.py``, which skips when it is absent,
or, in a YAML configuration (``validation/config.yaml``), by a path relative to the
repository.
"""

import re
from collections.abc import Iterator
from pathlib import Path

TESTS_DIR = Path(__file__).parent
REPOSITORY = TESTS_DIR.parent
#: Python sources scanned: eveHap itself, the tests, the repository's scripts and its
#: validation runners
SCANNED = (REPOSITORY / "evehap", TESTS_DIR, REPOSITORY / "scripts", REPOSITORY / "validation")
#: Hidden directories scanned for YAML (others hold tool state or a virtualenv)
SCANNED_HIDDEN = frozenset({".github"})

# Built from pieces so that this file does not match itself.
HOME_PATH = re.compile("/" + "home/|/" + "Users/|anaconda" + "3/")


def _yaml_files() -> Iterator[Path]:
    """The repository's YAML files, outside hidden directories other than SCANNED_HIDDEN."""
    for pattern in ("*.yaml", "*.yml"):
        for path in REPOSITORY.rglob(pattern):
            parts = path.relative_to(REPOSITORY).parts[:-1]
            if all(not p.startswith(".") or p in SCANNED_HIDDEN for p in parts):
                yield path


def _offenders(paths: Iterator[Path]) -> list[str]:
    return [
        f"{path.relative_to(REPOSITORY)}:{number}: {line.strip()}"
        for path in sorted(paths)
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1)
        if HOME_PATH.search(line)
    ]


def test_no_test_names_a_path_in_a_home_directory() -> None:
    assert _offenders(p for directory in SCANNED for p in directory.rglob("*.py")) == []


def test_no_yaml_configuration_names_a_path_in_a_home_directory() -> None:
    assert _offenders(_yaml_files()) == []
