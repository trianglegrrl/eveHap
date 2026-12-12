"""CI's suite shards keep the tests that share a fixture together (TASKS.md L16).

pytest-split dealt the suite out test by test, so every shard holding one test of a file
with a module fixture built that fixture again: in run 48914512489 each of the 8 shards
built ``test_equivalence_samples.py``'s and ``test_simulation_fast.py``'s and ran the
truth-regression batches, a quarter of the suite's work."""

from __future__ import annotations

import subprocess
import sys

import pytest

from tests.shards import split

#: pytest's exit status for a usage error
USAGE_ERROR = 4


def test_every_test_lands_in_exactly_one_shard() -> None:
    tests = [("a::1", "a::1"), ("a::2", "a::2"), ("b::1", "b::1")]
    shards = split(tests, {"a::1": 1.0, "a::2": 1.0, "b::1": 1.0}, 2)
    assert sorted(t for shard in shards for t in shard) == ["a::1", "a::2", "b::1"]


def test_tests_with_one_key_stay_in_one_shard() -> None:
    tests = [("a::1", "a"), ("a::2", "a"), ("b::1", "b::1"), ("b::2", "b::2")]
    durations = {"a::1": 5.0, "a::2": 0.1, "b::1": 3.0, "b::2": 3.0}
    shards = split(tests, durations, 2)
    holding_a = [shard for shard in shards if "a::1" in shard]
    assert "a::2" in holding_a[0]


def test_the_longest_unit_goes_to_the_least_loaded_shard() -> None:
    """Worked by hand: 5 to shard 1, 4 to shard 2, 3 (c) to shard 2 (4 < 5), 3 (d) to
    shard 1 (5 < 7), so the shards hold 8 and 7 seconds."""
    tests = [("a", "a"), ("b", "b"), ("c", "c"), ("d", "d")]
    shards = split(tests, {"a": 5.0, "b": 4.0, "c": 3.0, "d": 3.0}, 2)
    assert shards == [["a", "d"], ["b", "c"]]


def test_a_shard_keeps_the_run_order() -> None:
    tests = [("x", "x"), ("y", "y"), ("z", "z")]
    shards = split(tests, {"x": 1.0, "y": 1.0, "z": 9.0}, 1)
    assert shards == [["x", "y", "z"]]


def test_a_test_with_no_recorded_time_counts_as_the_median() -> None:
    """New tests are mostly fast: the median (1 s here), not the mean (7/3 s), is their time.
    Worked by hand at 1 s: big (4) to shard 1, then a, b, c and new (1 each) to shard 2,
    which reaches 4 only with the last. At 7/3 s, new goes first to shard 2, then a and b
    (3.3 < 4, 4.3), and c to shard 1."""
    tests = [("big", "big"), ("a", "a"), ("b", "b"), ("c", "c"), ("new", "new")]
    shards = split(tests, {"big": 4.0, "a": 1.0, "b": 1.0, "c": 1.0}, 2)
    assert shards == [["big"], ["a", "b", "c", "new"]]


def _collect(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-m", "pytest", "--collect-only", "-q", "-o", "addopts=", *args],
        capture_output=True,
        text=True,
        check=False,
    )


FILES = ("tests/test_truth/test_simulation_fast.py", "tests/test_slow_tier.py")


def _ids(result: subprocess.CompletedProcess[str]) -> list[str]:
    assert result.returncode == 0, result.stderr
    return [line for line in result.stdout.splitlines() if "::" in line]


def test_the_shards_together_collect_what_one_run_collects() -> None:
    whole = _ids(_collect(*FILES))
    parts = [_ids(_collect(*FILES, "--shards", "2", "--shard", str(i))) for i in (1, 2)]
    assert sorted(parts[0] + parts[1]) == sorted(whole)


def test_a_file_whose_tests_share_a_module_fixture_is_in_one_shard() -> None:
    """``test_simulation_fast.py`` classifies its samples once, in a module fixture."""
    parts = [_ids(_collect(*FILES, "--shards", "2", "--shard", str(i))) for i in (1, 2)]
    holding = [part for part in parts if any(FILES[0] in test for test in part)]
    assert len(holding) == 1


@pytest.mark.parametrize("shard", ["0", "3"])
def test_a_shard_outside_the_count_is_refused(shard: str) -> None:
    result = _collect(FILES[1], "--shards", "2", "--shard", shard)
    assert result.returncode == USAGE_ERROR, result.stdout
