"""Every warning code a row can carry is explained in docs/outputs.md (the README until
TASKS.md D7).

Its table of warning codes has a row for each code in QC_WARNINGS, so a new
code cannot reach users without a line saying what it means.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from evehap.output.result import QC_WARNINGS

OUTPUTS = Path(__file__).parents[1] / "docs" / "outputs.md"


def _documented_codes() -> set[str]:
    """The codes in the first column of docs/outputs.md's warning-code table."""
    return set(re.findall(r"^\| `([A-Z_]+)` \|", OUTPUTS.read_text(), flags=re.MULTILINE))


@pytest.mark.parametrize("code", sorted(QC_WARNINGS))
def test_every_warning_code_has_a_row_in_the_readme(code: str) -> None:
    assert code in _documented_codes()


def test_the_readme_lists_no_code_that_does_not_exist() -> None:
    assert _documented_codes() <= set(QC_WARNINGS)


@pytest.mark.parametrize("code", sorted(QC_WARNINGS))
def test_every_warning_code_is_raised_somewhere(code: str) -> None:
    """MISSING_KEY_MUTATIONS, CONFLICTING_MUTATIONS and DAMAGE_DETECTED were documented
    but nothing raised them."""
    package = Path(__file__).parents[1] / "evehap"
    sources = [p for p in package.rglob("*.py") if p.name != "result.py"]
    result = (package / "output" / "result.py").read_text().split("QC_WARNINGS = {")
    uses = [p.read_text() for p in sources] + [result[0], result[1].split("\n}\n", 1)[1]]
    assert any(f'"{code}"' in text for text in uses)


@pytest.mark.parametrize("code", sorted(QC_WARNINGS))
def test_the_readme_gives_each_code_the_programs_meaning(code: str) -> None:
    """The documented meaning is QC_WARNINGS's message, with field names in backticks."""
    row = re.search(rf"^\| `{code}` \| (.*) \|$", OUTPUTS.read_text(), flags=re.MULTILINE)
    assert row, code
    assert row.group(1).replace("`", "").removesuffix(".") == QC_WARNINGS[code]
