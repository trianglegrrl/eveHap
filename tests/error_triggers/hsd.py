"""HSD inputs: the errors they cause (TASKS.md M7)."""

from __future__ import annotations

from pathlib import Path

from tests.error_triggers.base import Trigger, _classify, _write


def _hsd_bad_range(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "s1\t1-x\tH\t263G\n"))


def _hsd_range_outside(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "s1\t1-20000\tH\t263G\n"))


def _hsd_lost_dash(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "s1\t16024 16569\tH\t263G\n"))


def _hsd_no_range_column(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "s1\n"))


def _hsd_no_samples(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "# only a comment\n"))


def _hsd_unreadable_poly(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "s1\t1-16569\tH\t263G\t73XY\t20000A\n"))


def _hsd_duplicate_id(tmp: Path) -> list[str]:
    text = "s1\t1-16569\tH\t263G\ns1\t1-16569\tH\t263G\n"
    return _classify(_write(tmp / "sample.hsd", text))


def _hsd_bad_deletion(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "s1\t1-16569\tH\t8289-8281d\n"))


HSD_TRIGGERS = [
    Trigger(
        "hsd-bad-range",
        _hsd_bad_range,
        1,
        "sample.hsd",
        "'s1'",
        "is not a position or START-END",
        "16024-16569;1-576",
        sites=("adapters/hsd.py:parse_range", "cli.py:_write_results"),
    ),
    Trigger(
        "hsd-range-outside",
        _hsd_range_outside,
        1,
        "sample.hsd",
        "'s1'",
        "is outside 1-16569",
        "give positions within 1-16569",
        sites=("adapters/hsd.py:parse_range", "cli.py:_write_results"),
    ),
    Trigger(
        "hsd-lost-dash",
        _hsd_lost_dash,
        1,
        "sample.hsd",
        "'s1'",
        "a range that lost its '-'",
        "write 16024-16569",
        sites=("adapters/hsd.py:_refuse_lost_dash", "cli.py:_write_results"),
    ),
    Trigger(
        "hsd-no-range-column",
        _hsd_no_range_column,
        1,
        "sample.hsd",
        "'s1'",
        "no tab-separated range column",
        "separate the id and the range with a tab",
        sites=("adapters/hsd.py:HSDAdapter._profile", "cli.py:_write_results"),
    ),
    Trigger(
        "hsd-no-samples",
        _hsd_no_samples,
        1,
        "sample.hsd",
        None,
        "each sample is a line",
        "add a line for each sample",
        sites=("adapters/samples.py:select_samples", "cli.py:_write_results"),
    ),
    Trigger(
        "hsd-duplicate-id",
        _hsd_duplicate_id,
        1,
        "sample.hsd",
        "'s1'",
        "appears 2 times",
        "give each sample its own id",
        sites=("cli.py:_write_results",),
    ),
    Trigger(
        "hsd-unreadable-poly",
        _hsd_unreadable_poly,
        0,
        "sample.hsd",
        "'s1'",
        "skipped HSD polymorphisms that cannot be read or lie outside 1-16569: '73XY', '20000A'",
        "write each as 16519C, 315.1C or 8281-8289d",
        sites=("adapters/hsd.py:parse_polymorphism",),
    ),
    Trigger(
        "hsd-bad-deletion",
        _hsd_bad_deletion,
        1,
        "sample.hsd",
        "'s1'",
        "ends before it starts",
        "8281-8289d",
        sites=("adapters/hsd.py:deleted_positions", "cli.py:_write_results"),
    ),
]
