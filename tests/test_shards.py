"""CI's suite shards keep the tests that share a fixture together (TASKS.md L16).

pytest-split dealt the suite out test by test, so every shard holding one test of a file
with a module fixture built that fixture again: in run 48914512489 each of the 8 shards
built ``test_equivalence_samples.py``'s and ``test_simulation_fast.py``'s and ran the
truth-regression batches, a quarter of the suite's work."""

from __future__ import annotations

import itertools
import subprocess
import sys

import pytest

from tests.shards import split, unit_key

pytest_plugins = ["pytester"]

#: pytest's exit status for a usage error
USAGE_ERROR = 4


def test_every_test_lands_in_exactly_one_shard() -> None:
    tests = [("a::1", "a::1"), ("a::2", "a::2"), ("b::1", "b::1")]
    shards = split(tests, {"a::1": 1.0, "a::2": 1.0, "b::1": 1.0}, 2)
    assert sorted(t for shard in shards for t in shard) == ["a::1", "a::2", "b::1"]


def test_tests_with_one_key_stay_in_one_shard() -> None:
    """Dealt one by one, a::1 (5) goes to shard 1, b::1 (4) to shard 2 and a::2 (1) to the
    empty shard 3; as one unit, a (6) goes to shard 1 whole."""
    tests = [("a::1", "a"), ("a::2", "a"), ("b::1", "b::1")]
    shards = split(tests, {"a::1": 5.0, "a::2": 1.0, "b::1": 4.0}, 3)
    assert shards[0] == ["a::1", "a::2"]


#: Unit b's times and unit a's, where b summed in some orders equals a and in others
#: exceeds it: 0.1 + 0.2 + 0.3 is 0.6000000000000001 but 0.3 + 0.2 + 0.1 is 0.6 (Python
#: 3.11), and Python 3.12's compensated ``sum`` still rounds these four two ways
ORDER_SENSITIVE = [
    ([0.1, 0.2, 0.3], 0.6),
    (
        [1.7646844540857077e-17, 9728336418123898.0, 9.372362474150333e-17, 1318831234263519.0],
        1.1047167652387416e16,
    ),
]


@pytest.mark.parametrize(("b_seconds", "a_seconds"), ORDER_SENSITIVE)
def test_the_order_of_the_tests_does_not_change_the_split(
    b_seconds: list[float], a_seconds: float
) -> None:
    """If b's sum depended on the run order, b would beat a in one order and tie it in
    another, losing on its name; a plugin that reorders tests would move them."""
    tests = [(f"b::{i}", "b") for i in range(len(b_seconds))] + [("a", "a")]
    durations = {f"b::{i}": seconds for i, seconds in enumerate(b_seconds)} | {"a": a_seconds}
    splits = {
        tuple(frozenset(shard) for shard in split(order, durations, 2))
        for order in itertools.permutations(tests)
    }
    assert len(splits) == 1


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


def test_a_fixture_wider_than_a_function_from_tests_groups_its_file(
    pytester: pytest.Pytester,
) -> None:
    """A session fixture in tests/conftest.py and a class fixture in the file group their
    tests by file; a module fixture from outside tests/, the root conftest, does not. The
    ini file makes the root the rootdir, as pytest.ini does here."""
    pytester.makeini("[pytest]\n")
    pytester.makeconftest(
        "import pytest\n@pytest.fixture(scope='module')\ndef outside():\n    return 1\n"
    )
    pytester.mkdir("tests")
    pytester.makepyfile(
        **{
            "tests/conftest.py": "import pytest\n"
            "@pytest.fixture(scope='session')\ndef shared():\n    return 1\n",
            "tests/test_a.py": "import pytest\n"
            "def test_session(shared): pass\n"
            "class TestKind:\n"
            "    @pytest.fixture(scope='class')\n"
            "    def kind(self):\n        return 1\n"
            "    def test_class(self, kind): pass\n"
            "def test_outside(outside): pass\n"
            "def test_plain(): pass\n",
        }
    )
    items, _ = pytester.inline_genitems()
    keys = {item.name: unit_key(item) for item in items}
    assert keys == {
        "test_session": "tests/test_a.py",
        "test_class": "tests/test_a.py",
        "test_outside": "tests/test_a.py::test_outside",
        "test_plain": "tests/test_a.py::test_plain",
    }
