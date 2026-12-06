"""Tests read no fixed path outside the repository.

A test that names a path in someone's home directory reads another user's files on a shared
machine (and errs with PermissionError there instead of skipping). Data kept outside the
repository is reached only through ``tests/external_data.py``, which skips when it is absent.
"""

import re
from pathlib import Path

TESTS_DIR = Path(__file__).parent

# Built from pieces so that this file does not match itself.
HOME_PATH = re.compile("/" + "home/|/" + "Users/|anaconda" + "3/")


def test_no_test_names_a_path_in_a_home_directory() -> None:
    offenders = [
        f"{path.relative_to(TESTS_DIR)}:{number}: {line.strip()}"
        for path in sorted(TESTS_DIR.rglob("*.py"))
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1)
        if HOME_PATH.search(line)
    ]
    assert offenders == []
