"""No output prints a number JSON does not have, or crashes, whatever depth an adapter
hands it (review-w: a FORMAT DP of inf crashed ``format_depth`` and lost every row; nan
printed ``NaN``, which is not JSON)."""

from __future__ import annotations

import json
import math

import pytest

from evehap.cli import format_output
from evehap.output.result import HaplogroupResult, format_depth

NOT_FINITE = [math.inf, -math.inf, math.nan]


def _refuse(constant: str) -> None:
    raise ValueError(f"not JSON: {constant}")


def _row(depth: float) -> HaplogroupResult:
    return HaplogroupResult(sample_id="S1", haplogroup="H", method="kulczynski", mean_depth=depth)


@pytest.mark.parametrize("depth", NOT_FINITE)
def test_format_depth_prints_nothing_for_a_depth_that_is_not_finite(depth: float) -> None:
    assert format_depth(depth) == ""


def test_format_depth_prints_the_largest_float_rounded_down() -> None:
    assert format_depth(1e300).endswith(".00")
    assert format_depth(1e300).startswith("1000000000")


@pytest.mark.parametrize("depth", NOT_FINITE)
def test_json_has_no_depth_for_one_that_is_not_finite(depth: float) -> None:
    rows = json.loads(format_output([_row(depth), _row(12.0)], "json"), parse_constant=_refuse)
    assert [row["mean_depth"] for row in rows] == [None, 12.0]


@pytest.mark.parametrize("depth", NOT_FINITE)
def test_tsv_and_text_keep_every_row_when_a_depth_is_not_finite(depth: float) -> None:
    rows = format_output([_row(depth), _row(12.0)], "tsv").splitlines()
    assert [row.split("\t")[6] for row in rows[1:]] == ["", "12.00"]
    text = format_output([_row(depth), _row(12.0)], "text")
    assert "nan" not in text.lower() and "inf" not in text.lower()


@pytest.mark.parametrize("score", NOT_FINITE)
def test_json_has_no_score_for_an_alternative_that_is_not_finite(score: float) -> None:
    """The --top-n alternatives are (haplogroup, score) tuples: finite_json must look
    inside tuples too (review-y's surviving mutant dropped them)."""
    row = HaplogroupResult(
        sample_id="S1",
        haplogroup="H",
        method="kulczynski",
        alternative_haplogroups=[("H1", score), ("H2", 0.5)],
    )
    (parsed,) = json.loads(format_output([row], "json"), parse_constant=_refuse)
    assert parsed["alternative_haplogroups"] == [["H1", None], ["H2", 0.5]]
