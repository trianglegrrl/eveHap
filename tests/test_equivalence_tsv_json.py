"""Every TSV column says what the JSON key of its name says (TASKS.md K5).

One run writes both (``-o`` and ``--json-output``), for every input in ``tests/fixtures``,
the BAMs and the CRAM under ``--damage-filter`` too, inputs made here with mixed sites and a
second haplotype, and a file that cannot be read. Each TSV field must be its JSON value as
docs/outputs.md says TSV prints it:

- the key of the column's name, but ``coverage`` is ``coverage_fraction``, ``depth`` is
  ``mean_depth`` and the provenance columns are keys of ``provenance`` ("JSON has every TSV
  column under the same name, except three");
- ``null`` is empty ("A count that is empty in TSV is `null`");
- ``warnings`` joined by ``;`` ("TSV separates them by `;`");
- ``true`` and ``false`` for ``damage_filtered``;
- the score to three decimals, the coverage to five, the depth to two ("Every format prints
  the same numbers"); a count as it is.

No input here has a tab, a line break or a leading ``=`` in a field, so no field is quoted.
"""

from __future__ import annotations

import csv
import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.exit_codes import EXIT_INPUT_FAILED, EXIT_OK
from tests.truth.bam_writer import write_mixed_bam
from tests.truth.haplotype import haplotype
from tests.truth.sample_files import Sample, write_samples_fasta, write_samples_vcf_with_depths

FIXTURES = Path(__file__).resolve().parent / "fixtures"
#: Every input file in tests/fixtures (indexes, trees, scripts and tables are not inputs)
FIXTURE_INPUTS = (
    "ERR1341819.chrM.bam",
    "ERR1341839.chrM.bam",
    "synthetic_samples.hsd",
    "arrays/rcrs_build36_header.txt",
    "arrays/yoruba_23andme.txt",
    "circularmapper/elongated.bam",
    "circularmapper/realigned.bam",
    "circularmapper/elongated.cram",
)
GOLDEN = "golden/1kg_phase3_chrMT_golden.fasta.gz"
READS = tuple(name for name in FIXTURE_INPUTS if name.endswith((".bam", ".cram")))
DAMAGE_OPTIONS = ("--damage-filter", "--library-type", "double-stranded")

#: JSON keys of the TSV columns whose names differ
RENAMED = {"coverage": "coverage_fraction", "depth": "mean_depth"}
PROVENANCE = (
    "evehap_version",
    "tree_sha256",
    "weights_sha256",
    "reference",
    "reference_sequence",
    "reference_md5",
    "options",
)
#: Decimals of the numbers TSV prints with a fixed number of them
DECIMALS = {"score": 3, "coverage": 5, "depth": 2}


def _json_value(row: dict, column: str) -> Any:
    if column in PROVENANCE:
        return row["provenance"][column]
    return row[RENAMED.get(column, column)]


def _as_tsv(column: str, value: Any) -> str:
    """``value`` printed as docs/outputs.md says TSV prints ``column``."""
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, list):
        return ";".join(value)
    if column in DECIMALS:
        return f"{value:.{DECIMALS[column]}f}"
    return str(value)


def _both(
    directory: Path, inputs: Sequence[Path], *extra: str, exit_code: int = EXIT_OK
) -> tuple[list[dict], list[dict]]:
    """The TSV rows (by column) and the JSON rows of one run, which ends with ``exit_code``."""
    tsv, js = directory / "rows.tsv", directory / "rows.json"
    args = ["classify", *map(str, inputs), "-q", "-o", str(tsv), "--json-output", str(js)]
    result = CliRunner().invoke(main, [*args, *extra], catch_exceptions=False)
    assert result.exit_code == exit_code, result.output
    with open(tsv, newline="") as handle:
        tsv_rows = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    return tsv_rows, json.loads(js.read_text())


def _from_json(tsv_rows: list[dict], json_rows: list[dict]) -> list[dict]:
    """The JSON rows printed as TSV, column by column."""
    columns = list(tsv_rows[0]) if tsv_rows else []
    return [
        {column: _as_tsv(column, _json_value(row, column)) for column in columns}
        for row in json_rows
    ]


def _differences(tsv_rows: list[dict], json_rows: list[dict]) -> list[str]:
    """``row.column: tsv != json`` for each field the TSV prints otherwise than its JSON
    value; a line for each row that only one of them has."""
    printed = _from_json(tsv_rows, json_rows)
    lines = [
        f"{i}.{column}: {tsv[column]!r} != {js[column]!r}"
        for i, (tsv, js) in enumerate(zip(tsv_rows, printed, strict=False))
        for column in tsv
        if tsv[column] != js[column]
    ]
    lines += [f"{i}: only in TSV" for i in range(len(printed), len(tsv_rows))]
    lines += [f"{i}: only in JSON" for i in range(len(tsv_rows), len(printed))]
    return lines


def _mixed_inputs(directory: Path) -> list[Path]:
    """A heteroplasmy as a FASTA IUPAC code and as a VCF genotype with allele depths."""
    samples = [Sample("het", haplotype("rcrs", "H1"), mixed=((16189, "Y"), (152, "Y")))]
    return [
        write_samples_fasta(directory / "het.fasta", samples),
        write_samples_vcf_with_depths(directory / "het.vcf", samples),
    ]


def _mixture(directory: Path) -> Path:
    """Two people's reads, so the minor summary names a second haplotype."""
    major, minor = haplotype("rcrs", "U5a1"), haplotype("rcrs", "L2a1")
    return write_mixed_bam(directory / "mixed.bam", major, minor, 0.2, 40.0, seed=1)


def _unreadable(directory: Path) -> Path:
    path = directory / "not_a.vcf"
    path.write_text("this is not a VCF\n")
    return path


@pytest.mark.slow
@pytest.mark.parametrize("name", FIXTURE_INPUTS)
def test_every_tsv_field_is_its_json_value(tmp_path: Path, name: str) -> None:
    tsv_rows, json_rows = _both(tmp_path, [FIXTURES / name])
    assert _differences(tsv_rows, json_rows) == []


@pytest.mark.slow
@pytest.mark.parametrize("name", READS)
def test_every_tsv_field_is_its_json_value_with_the_damage_filter(
    tmp_path: Path, name: str
) -> None:
    tsv_rows, json_rows = _both(tmp_path, [FIXTURES / name], *DAMAGE_OPTIONS)
    assert _differences(tsv_rows, json_rows) == []


@pytest.mark.slow
def test_every_tsv_field_is_its_json_value_in_the_golden_set(tmp_path: Path) -> None:
    """129 1000 Genomes sequences, each aligned: about 40 seconds."""
    tsv_rows, json_rows = _both(tmp_path, [FIXTURES / GOLDEN])
    assert _differences(tsv_rows, json_rows) == []


@pytest.fixture(scope="module")
def made(tmp_path_factory: pytest.TempPathFactory) -> tuple[list[dict], list[dict]]:
    """One run's TSV and JSON rows of the inputs made here: mixed sites in a FASTA and a
    VCF, a mixture of two people's reads and a file that cannot be read."""
    directory = tmp_path_factory.mktemp("made")
    inputs = [*_mixed_inputs(directory), _mixture(directory), _unreadable(directory)]
    # An input that fails makes the run's code 1 (``classify --help``, Exit codes)
    return _both(directory, inputs, exit_code=EXIT_INPUT_FAILED)


@pytest.mark.slow
def test_every_tsv_field_is_its_json_value_with_mixed_sites(made) -> None:
    tsv_rows, json_rows = made
    assert _differences(tsv_rows, json_rows) == []


@pytest.mark.slow
def test_the_made_inputs_have_what_they_are_for(made) -> None:
    """Mixed sites, a second haplotype and a failed row, so the test above compares them."""
    _, json_rows = made
    shown = [(bool(row["mixed_sites"]), row["minor_verdict"], row["status"]) for row in json_rows]
    assert shown == [
        (True, "not_measured", "ok"),
        (True, "too_few_sites", "ok"),
        (True, "second_haplotype", "ok"),
        (False, None, "error"),
    ]


def test_a_row_printed_from_json_is_the_tsv_row() -> None:
    """The printing rules above, on a hand-made row: not run through eveHap."""
    row = {
        "score": 0.5,
        "coverage_fraction": 0.25,
        "mean_depth": 3.0,
        "warnings": ["LOW_COVERAGE", "LOW_DEPTH"],
        "damage_filtered": False,
        "mixed_sites": 0,
        "minor_haplogroup": None,
        "provenance": {"reference": "rcrs"},
    }
    columns = ["score", "coverage", "depth", "warnings", "damage_filtered", "mixed_sites"]
    columns += ["minor_haplogroup", "reference"]
    printed = [_as_tsv(column, _json_value(row, column)) for column in columns]
    assert printed == [
        "0.500",
        "0.25000",
        "3.00",
        "LOW_COVERAGE;LOW_DEPTH",
        "false",
        "0",
        "",
        "rcrs",
    ]


def test_a_difference_names_its_row_and_column() -> None:
    """Hand-made: row 1's depth printed 3.00 where its JSON says 2.5."""
    tsv_rows = [{"sample_id": "a", "depth": "1.00"}, {"sample_id": "b", "depth": "3.00"}]
    json_rows = [{"sample_id": "a", "mean_depth": 1.0}, {"sample_id": "b", "mean_depth": 2.5}]
    assert _differences(tsv_rows, json_rows) == ["1.depth: '3.00' != '2.50'"]
