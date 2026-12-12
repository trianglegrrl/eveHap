"""Split the suite into CI shards from ``tests/durations.json`` (TASKS.md L16).

``pytest --shards N --shard I`` runs shard I of N. A test that uses a module, class, package
or session fixture defined under ``tests/`` goes in one unit with the rest of its file, so
only one shard builds that fixture; every other test is a unit by itself. Units are dealt
longest first to the shard with the least recorded time. A test with no recorded time
counts as the median, as new tests are mostly fast.
"""

from __future__ import annotations

import heapq
import math
import statistics
from collections.abc import Mapping, Sequence

import pytest

from tests.slow_tests import recorded_durations


def shares_fixture(item: pytest.Item) -> bool:
    """Whether the test uses a fixture of wider scope than a function, defined under tests/.

    A fixture's ``baseid`` is the node id of the directory or file that defines it: ``tests``
    or ``tests/...`` for tests/, empty for plugins and a conftest at the root. Fixtures a test
    pulls in with ``request.getfixturevalue`` are not seen; that costs speed only, as every
    test still runs in exactly one shard.
    """
    info = getattr(item, "_fixtureinfo", None)
    if info is None:
        return False
    return any(
        definition.scope != "function"
        and (definition.baseid == "tests" or definition.baseid.startswith("tests/"))
        for definitions in info.name2fixturedefs.values()
        for definition in definitions
    )


def unit_key(item: pytest.Item) -> str:
    return item.nodeid.split("::")[0] if shares_fixture(item) else item.nodeid


def split(
    tests: Sequence[tuple[str, str]], durations: Mapping[str, float], shards: int
) -> list[list[str]]:
    """Per shard, its test ids in run order; ``tests`` is (id, unit key) in run order."""
    known = [durations[test] for test, _ in tests if test in durations]
    unknown = statistics.median(known) if known else 1.0
    units: dict[str, list[str]] = {}
    for test, key in tests:
        units.setdefault(key, []).append(test)
    # Summed exactly and in a fixed order, so the run order cannot round a unit differently
    seconds = {
        key: math.fsum(sorted(durations.get(t, unknown) for t in ids)) for key, ids in units.items()
    }
    loads = [(0.0, shard) for shard in range(shards)]
    chosen: dict[str, int] = {}
    for key in sorted(units, key=lambda k: (-seconds[k], k)):
        load, shard = heapq.heappop(loads)
        chosen.update((test, shard) for test in units[key])
        heapq.heappush(loads, (load + seconds[key], shard))
    return [[test for test, _ in tests if chosen[test] == shard] for shard in range(shards)]


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption(
        "--shards",
        type=int,
        default=None,
        help="Split the selected tests into N shards by recorded time; run one with --shard",
    )
    parser.addoption("--shard", type=int, default=None, help="The shard to run, 1 to --shards")


def pytest_configure(config: pytest.Config) -> None:
    shards: int | None = config.getoption("--shards")
    shard: int | None = config.getoption("--shard")
    if shards is None and shard is None:
        return
    if shards is None or shard is None or shards < 1 or not 1 <= shard <= shards:
        raise pytest.UsageError("--shards N needs --shard I, with I from 1 to N")


@pytest.hookimpl(trylast=True)
def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    """Keep shard I of the tests left after ``-m`` and the rest have deselected theirs."""
    shards: int | None = config.getoption("--shards")
    if shards is None:
        return
    shard: int = config.getoption("--shard")
    tests = [(item.nodeid, unit_key(item)) for item in items]
    keep = set(split(tests, recorded_durations(), shards)[shard - 1])
    config.hook.pytest_deselected(items=[item for item in items if item.nodeid not in keep])
    items[:] = [item for item in items if item.nodeid in keep]
