"""Pytest configuration and fixtures for eveHap tests."""

import random
from pathlib import Path

import pytest

from tests.external_data import EVEHAP_ROOT, EXTERNAL_DATA_DIR, readable
from tests.slow_tests import is_slow, recorded_durations

#: --shards and --shard, CI's suite shards (TASKS.md L16)
pytest_plugins = ["tests.shards"]


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    """Mark ``slow`` the tests recorded at a second or more (tests/slow_tests.py)."""
    durations = recorded_durations()
    for item in items:
        if is_slow(item.nodeid, durations):
            item.add_marker(pytest.mark.slow)


def pytest_addoption(parser: pytest.Parser) -> None:
    """Add custom command line options for integration tests."""
    parser.addoption(
        "--sample-count",
        action="store",
        default=None,
        type=int,
        help="Number of samples to test (default: 10 for fast, all for benchmark)",
    )
    parser.addoption(
        "--random-seed",
        action="store",
        default=None,
        type=int,
        help="Random seed for sample selection (default: None = sequential)",
    )
    parser.addoption(
        "--all-samples",
        action="store_true",
        default=False,
        help="Run on all available samples (overrides --sample-count)",
    )


@pytest.fixture
def sample_count(request: pytest.FixtureRequest) -> int:
    """Return the number of samples to test."""
    if request.config.getoption("--all-samples"):
        return -1  # Signal to use all samples
    count = request.config.getoption("--sample-count")
    return count if count is not None else 10  # Default to 10


@pytest.fixture
def random_seed(request: pytest.FixtureRequest) -> int | None:
    """Return the random seed for sample selection."""
    seed: int | None = request.config.getoption("--random-seed")
    return seed


def select_samples(items: list, count: int, seed: int | None = None) -> list:
    """Select a subset of samples, optionally randomized.

    Args:
        items: List of items to select from
        count: Number of items to select (-1 for all)
        seed: Random seed (None for sequential selection)

    Returns:
        Selected subset of items
    """
    if count == -1 or count >= len(items):
        return items

    if seed is not None:
        rng = random.Random(seed)
        return rng.sample(items, min(count, len(items)))
    else:
        return items[:count]


@pytest.fixture
def evehap_data_dir() -> Path:
    """Return the package's data directory, the one copy of the bundled data (TASKS.md E4)."""
    return EVEHAP_ROOT / "evehap" / "data"


@pytest.fixture
def mtdna_poc_data_dir() -> Path:
    """Return the data directory beside the repository; skip when it is absent or unreadable."""
    if not readable(EXTERNAL_DATA_DIR):
        pytest.skip(f"private data, not in the repository: {EXTERNAL_DATA_DIR}")
    return EXTERNAL_DATA_DIR


@pytest.fixture(autouse=True)
def _own_data_directory(tmp_path_factory: pytest.TempPathFactory, monkeypatch) -> None:
    """Every test has an empty data directory of its own (TASKS.md H11): none reads or
    writes the trees the person running the suite has downloaded."""
    monkeypatch.setenv("EVEHAP_DATA_DIR", str(tmp_path_factory.mktemp("evehap-data")))
