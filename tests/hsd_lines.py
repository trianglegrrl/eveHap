"""HSD lines run through the CLI, for the tests of what the reader says of a token."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, NamedTuple

from click.testing import CliRunner

from evehap.cli import main

WHOLE = "1-16569"


class Ran(NamedTuple):
    """A run of ``evehap classify`` on a file of HSD lines."""

    #: The JSON row of each line, by the line's key
    rows: dict[str, dict[str, Any]]
    stderr: str
    tsv: str
    json: str
    code: int

    def warnings_said(self) -> list[str]:
        """The warning lines of stderr, each without its ``  Warning: FILE: `` start."""
        lines = [line for line in self.stderr.splitlines() if line.startswith("  Warning: ")]
        return [line.split(".hsd: ", 1)[1] for line in lines]


def run_lines(directory: Path, lines: dict[str, str], *options: str) -> Ran:
    """The CLI's run on one HSD file with a line for each of ``lines`` (key: polymorphism
    column), under ``-q`` and ``options``. The samples are ``s0``, ``s1``, ... in order."""
    keys = list(lines)
    hsd = directory / "lines.hsd"
    hsd.write_text(
        "".join(f"s{i}\t{WHOLE}\t?\t{lines[key]}\n" for i, key in enumerate(keys)),
        encoding="utf-8",
    )
    out, tsv = directory / "lines.json", directory / "lines.tsv"
    arguments = ["classify", str(hsd), "--json-output", str(out), "--output", str(tsv), "-q"]
    result = CliRunner().invoke(main, [*arguments, *options])
    written = out.read_text(encoding="utf-8") if out.exists() else "[]"
    by_sample = {row["sample_id"]: row for row in json.loads(written)}
    rows = {key: by_sample[f"s{i}"] for i, key in enumerate(keys) if f"s{i}" in by_sample}
    text = tsv.read_text(encoding="utf-8") if tsv.exists() else ""
    return Ran(rows, result.stderr, text, written, result.exit_code)
