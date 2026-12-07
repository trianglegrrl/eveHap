"""Run ``evehap classify`` in-process through the real click entry point and parse the TSV."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import main

TSV_COLUMNS = (
    "input",
    "sample_id",
    "haplogroup",
    "confidence",
    "quality",
    "coverage",
    "depth",
    "method",
    "tree",
    "warnings",
    "status",
    "error",
)


@dataclass(frozen=True)
class CallRow:
    input: str
    sample_id: str
    haplogroup: str
    confidence: str
    quality: str
    coverage: str
    depth: str
    method: str
    tree: str
    warnings: str
    status: str
    error: str

    @property
    def coverage_fraction(self) -> float:
        return float(self.coverage)


@dataclass(frozen=True)
class ClassifyRun:
    exit_code: int
    rows: tuple[CallRow, ...]
    stdout: str
    stderr: str

    def by_sample(self) -> dict:
        return {row.sample_id: row for row in self.rows}


def _parse_tsv(stdout: str) -> tuple[CallRow, ...]:
    """The rows, by the header's column names: TSV_COLUMNS must all be there, in order;
    columns added after them are not read here."""
    lines = [line for line in stdout.splitlines() if line]
    if not lines or not lines[0].startswith(TSV_COLUMNS[0]):
        return ()
    header = tuple(lines[0].split("\t"))
    if header[: len(TSV_COLUMNS)] != TSV_COLUMNS:
        raise AssertionError(f"unexpected TSV header: {header}")
    rows = []
    for line in lines[1:]:
        fields = line.split("\t")
        fields += [""] * (len(TSV_COLUMNS) - len(fields))
        rows.append(CallRow(*fields[: len(TSV_COLUMNS)]))
    return tuple(rows)


def classify(inputs: Sequence[Path], tree_type: str, extra_args: Sequence[str] = ()) -> ClassifyRun:
    """``evehap classify INPUTS --tree-type TREE_TYPE -q --output-format tsv [EXTRA]``."""
    args = ["classify", *map(str, inputs), "--tree-type", tree_type, "-q"]
    args += ["--output-format", "tsv", *extra_args]
    result = CliRunner().invoke(main, args, catch_exceptions=False)
    return ClassifyRun(result.exit_code, _parse_tsv(result.stdout), result.stdout, result.stderr)
