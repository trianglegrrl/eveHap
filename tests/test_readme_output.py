"""The README's output examples and field table match what eveHap writes."""

from __future__ import annotations

import json
import re
from pathlib import Path

from evehap.output.provenance import PROVENANCE_COLUMNS
from evehap.output.result import TSV_COLUMNS, HaplogroupResult

README = (Path(__file__).parents[1] / "README.md").read_text()


def _section(title: str) -> str:
    start = README.index(f"### {title}\n")
    return README[start : README.index("\n### ", start + 1)]


def _first_block(text: str, language: str = "") -> str:
    match = re.search(rf"```{language}\n(.*?)```", text, re.S)
    assert match, f"no ```{language} block"
    return match.group(1)


def test_the_tsv_example_has_the_header_and_a_full_row() -> None:
    header, row = _first_block(_section("TSV (default)")).splitlines()
    assert header.split("\t") == list(TSV_COLUMNS)
    assert len(row.split("\t")) == len(TSV_COLUMNS)


def test_every_column_after_error_is_in_the_field_table() -> None:
    table = [line for line in _section("TSV (default)").splitlines() if line.startswith("| `")]
    documented = {name for line in table for name in re.findall(r"`(\w+)`", line.split("|")[1])}
    after_error = TSV_COLUMNS[TSV_COLUMNS.index("error") + 1 :]
    assert set(after_error) <= documented
    assert documented <= set(TSV_COLUMNS)


def test_the_json_example_is_a_list_of_rows_with_every_key() -> None:
    rows = json.loads(_first_block(_section("JSON"), "json"))
    assert isinstance(rows, list) and len(rows) == 1
    assert list(rows[0]) == list(HaplogroupResult().to_dict())
    assert list(rows[0]["provenance"]) == list(PROVENANCE_COLUMNS)
