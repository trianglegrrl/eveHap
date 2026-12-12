"""Which tests are slow, from the time each took on a GitHub runner (TASKS.md K8).

``tests/durations.json`` maps each test id to its seconds. CI's full-suite job also splits
the suite into shards by it (``tests/shards.py``). pytest-split writes it: refresh it after
adding slow tests, on a GitHub-sized machine (4 cores), with::

    pytest -p no:randomly --store-durations --durations-path tests/durations.json

A test with no recorded time is not slow, so a new test runs in every job until then.
"""

from __future__ import annotations

import json
from functools import cache
from pathlib import Path

DURATIONS_PATH = Path(__file__).resolve().parent / "durations.json"
#: A test that took this long or longer is ``slow``
SLOW_SECONDS = 1.0


@cache
def recorded_durations() -> dict[str, float]:
    """Seconds per test id, as recorded; empty when the file is absent (an sdist)."""
    if not DURATIONS_PATH.is_file():
        return {}
    durations: dict[str, float] = json.loads(DURATIONS_PATH.read_text(encoding="utf-8"))
    return durations


def is_slow(nodeid: str, durations: dict[str, float]) -> bool:
    return durations.get(nodeid, 0.0) >= SLOW_SECONDS
