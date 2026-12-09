"""The README's output examples and field table match what eveHap writes."""

from __future__ import annotations

import json
import re
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import main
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


FIXTURE = Path(__file__).parent / "fixtures" / "ERR1341839.chrM.bam"
#: JSON keys named differently from their TSV column
JSON_NAMES = {"coverage": "coverage_fraction", "depth": "mean_depth"}


def _table_fields(section: str, heading: str) -> list[str]:
    """The field names in the first column of the table after ``heading`` in
    ``section``, in order (a row may name several)."""
    text = _section(section)
    table = re.search(r"(?:^\|.*\n)+", text[text.index(heading) :], re.M)
    assert table, f"no table after {heading}"
    rows = re.findall(r"^\| (`.*?`) \|", table.group(0), re.M)
    return [name for row in rows for name in re.findall(r"`(\w+)`", row)]


def test_the_column_table_names_every_tsv_column_in_order() -> None:
    assert _table_fields("TSV (default)", "**Columns**") == list(TSV_COLUMNS)


def test_the_json_only_table_names_every_key_that_is_not_a_column() -> None:
    columns = {JSON_NAMES.get(c, c) for c in TSV_COLUMNS} - set(PROVENANCE_COLUMNS)
    json_only = [key for key in HaplogroupResult().to_dict() if key not in columns]
    assert _table_fields("JSON", "**Keys that are not TSV columns**") == json_only


def _run(output_format: str) -> str:
    args = ["classify", "-q", "--output-format", output_format, str(FIXTURE)]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    return result.stdout.replace(str(FIXTURE), FIXTURE.name)


def test_the_text_example_is_what_evehap_prints() -> None:
    assert _first_block(_section("Text")).strip() == _run("text").strip()


def test_the_tsv_example_is_what_evehap_writes() -> None:
    """The example row was a FASTA no fixture holds; it is now the fixture BAM's row."""
    assert _first_block(_section("TSV (default)")).strip() == _run("tsv").strip()


def test_the_json_example_is_what_evehap_writes_with_its_lists_cut() -> None:
    written = json.loads(_run("json"))[0]
    for key in ("expected_mutations", "found_mutations", "missing_mutations", "extra_mutations"):
        written[key] = written[key][:3]
    written["alternative_haplogroups"] = written["alternative_haplogroups"][:2]
    assert json.loads(_first_block(_section("JSON"), "json")) == [written]
