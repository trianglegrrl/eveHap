"""Coverage and depth are each printed one way in every format (TASKS.md G13, review-o).

Coverage was printed three ways: JSON in full, TSV to four decimals, text as a percentage
(16,568 of 16,569 positions read "100.0%"). Like the confidence (``format_confidence``) it
now has one formatting path, ``format_coverage``, used by TSV, text and JSON (a number).
Every coverage is k / 16,569 for a whole number of positions k; five decimals tell every k
apart, so a coverage below 1 never prints as 1, above 0 never as 0, and below the
LOW_COVERAGE threshold never at it. Depth, a mean of read counts, has no such lattice: it
is printed rounded down (``format_depth``), so a mean below LOW_DEPTH never prints at it.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.bam import BAMAdapter
from evehap.cli import format_output, main
from evehap.core.profile import MTDNA_LENGTH
from evehap.core.reported import LOW_COVERAGE, LOW_DEPTH
from evehap.output.result import (
    COVERAGE_DECIMALS,
    UNKNOWN_COVERAGE_TEXT,
    UNKNOWN_COVERAGE_TSV,
    HaplogroupResult,
    format_coverage,
    format_depth,
)
from tests.truth.bam_writer import write_damaged_bam
from tests.truth.haplotype import all_haplotypes


@pytest.mark.parametrize(
    ("covered", "printed"),
    [(16568, "0.99994"), (1, "0.00006"), (0, "0.00000"), (MTDNA_LENGTH, "1.00000")],
)
def test_coverage_at_the_boundaries(covered, printed):
    assert format_coverage(covered / MTDNA_LENGTH) == printed


def test_every_number_of_positions_prints_apart_and_on_the_right_side():
    printed = [format_coverage(k / MTDNA_LENGTH) for k in range(MTDNA_LENGTH + 1)]
    assert len(set(printed)) == MTDNA_LENGTH + 1
    for k, text in enumerate(printed):
        assert (float(text) < 1) == (k < MTDNA_LENGTH), k
        assert (float(text) > 0) == (k > 0), k
        assert (float(text) < LOW_COVERAGE) == (k / MTDNA_LENGTH < LOW_COVERAGE), k
    assert COVERAGE_DECIMALS == 5


@pytest.mark.parametrize(
    ("depth", "printed"),
    [(9.9999, "9.99"), (10.0, "10.00"), (2.3, "2.30"), (1.0, "1.00"), (123.456, "123.45")],
)
def test_depth_is_rounded_down(depth, printed):
    assert format_depth(depth) == printed
    assert (float(printed) < LOW_DEPTH) == (depth < LOW_DEPTH)


def _printed(result: HaplogroupResult) -> dict:
    (row,) = json.loads(format_output([result], "json"))
    header, fields = HaplogroupResult.tsv_header().split("\t"), result.to_tsv_row().split("\t")
    tsv = dict(zip(header, fields, strict=True))
    (text,) = re.findall(r"Coverage: (.+)", format_output([result], "text"))
    return {
        "json": (row["coverage_fraction"], row["mean_depth"]),
        "tsv": (tsv["coverage"], tsv["depth"]),
        "text": text,
    }


def test_every_format_prints_one_coverage_and_depth():
    """16,568 positions: JSON printed 0.9999396463274789, TSV 0.9999, text 100.0%."""
    result = HaplogroupResult(
        sample_id="s",
        haplogroup="H",
        coverage_fraction=16568 / MTDNA_LENGTH,
        mean_depth=9.99996,
    )
    assert _printed(result) == {
        "json": (0.99994, 9.99),
        "tsv": ("0.99994", "9.99"),
        "text": "0.99994",
    }


def test_an_unmeasured_coverage_is_still_unknown():
    result = HaplogroupResult(sample_id="s", haplogroup="H", coverage_fraction=None)
    assert _printed(result) == {
        "json": (None, None),
        "tsv": (UNKNOWN_COVERAGE_TSV, ""),
        "text": UNKNOWN_COVERAGE_TEXT,
    }


def test_json_prints_the_confidence_to_three_decimals():
    """A result built by hand with an unrounded confidence: JSON still prints the number
    every other format prints (review-o: nothing tested the JSON rounding)."""
    assert HaplogroupResult(confidence=0.12345).to_dict()["confidence"] == 0.123


def test_info_prints_the_mean_depth_as_classify_does(tmp_path: Path) -> None:
    """Review-q: ``evehap info``'s "Mean depth" line was untested (back to one decimal,
    rounded, passed). It prints format_depth: two decimals, rounded down."""
    hap = all_haplotypes("rcrs")["H2a2a1"]
    bam = write_damaged_bam(tmp_path / "d.bam", hap, depth=3.0, seed=5, single_stranded=False)
    depth = BAMAdapter().extract_profile(str(bam)).mean_depth()
    assert depth is not None and 3.19 < depth < 3.195  # one decimal would print 3.2
    output = CliRunner().invoke(main, ["info", str(bam)]).output
    assert f"Mean depth: {format_depth(depth)}x" in output.splitlines()
    assert "Mean depth: 3.19x" in output.splitlines()
