"""Tests that took a second or more on a GitHub runner are marked ``slow`` (TASKS.md K8),
from the times recorded in ``tests/durations.json``. Every CI job runs the rest, and
one job's shards run everything."""

from __future__ import annotations

import subprocess
import sys

from tests.slow_tests import DURATIONS_PATH, SLOW_SECONDS, is_slow, recorded_durations

#: pytest's exit status when a selection leaves nothing to run
NO_TESTS_COLLECTED = 5


def test_a_test_recorded_at_the_threshold_or_over_is_slow() -> None:
    durations = {"tests/a.py::slow": SLOW_SECONDS, "tests/a.py::fast": SLOW_SECONDS - 0.01}
    assert is_slow("tests/a.py::slow", durations)
    assert not is_slow("tests/a.py::fast", durations)


def test_a_test_with_no_recorded_time_is_not_slow() -> None:
    """A new test runs everywhere until its time is recorded."""
    assert not is_slow("tests/a.py::new", {})


def test_the_recorded_durations_cover_the_suite() -> None:
    durations = recorded_durations()
    assert DURATIONS_PATH.name == "durations.json"
    assert len(durations) > 3000
    assert all(isinstance(seconds, float | int) for seconds in durations.values())


def _collected(*args: str) -> list[str]:
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "--collect-only", "-q", "-o", "addopts=", *args],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode in (0, NO_TESTS_COLLECTED), result.stderr
    return [line for line in result.stdout.splitlines() if "::" in line]


def test_collection_marks_the_recorded_slow_tests() -> None:
    """The determinism tests take minutes; the README threshold tests take milliseconds."""
    slow = "tests/test_determinism.py"
    fast = "tests/test_readme_thresholds.py"
    assert _collected(slow, "-m", "slow")
    assert not _collected(slow, "-m", "not slow")
    assert _collected(fast, "-m", "not slow")
    assert not _collected(fast, "-m", "slow")


def test_the_readme_runs_the_fast_tests_as_ci_does() -> None:
    """The README's "fast tests only" was ``-m "not slow"``, which replaces pytest.ini's
    ``-m`` and so runs the hour-long simulation tier."""
    root = DURATIONS_PATH.parents[1]
    ci = (root / ".github" / "workflows" / "ci.yml").read_text()
    readme = (root / "README.md").read_text()
    marks = '-m "not integration and not simulation and not slow"'
    assert marks in ci
    assert f"pytest tests/ -n auto --dist loadfile {marks}" in readme
    assert 'pytest tests/ -m "not slow"' not in readme
