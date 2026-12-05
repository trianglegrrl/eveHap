"""Every warning code a row can carry is explained in the README (review-t).

The README's table of warning codes has a row for each code in QC_WARNINGS, so a new
code cannot reach users without a line saying what it means.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from evehap.output.result import QC_WARNINGS

README = Path(__file__).parents[1] / "README.md"


def _documented_codes() -> set[str]:
    """The codes in the first column of the README's warning-code table."""
    return set(re.findall(r"^\| `([A-Z_]+)` \|", README.read_text(), flags=re.MULTILINE))


@pytest.mark.parametrize("code", sorted(QC_WARNINGS))
def test_every_warning_code_has_a_row_in_the_readme(code: str) -> None:
    assert code in _documented_codes()


def test_the_readme_lists_no_code_that_does_not_exist() -> None:
    assert _documented_codes() <= set(QC_WARNINGS)
