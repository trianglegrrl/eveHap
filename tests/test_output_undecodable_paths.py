"""A path that is not valid UTF-8 (possible on Linux; Python holds each such byte as a
lone surrogate) is printed in TSV and text as its valid characters with each other byte
as ``\\xNN``, so the row is written instead of raising UnicodeEncodeError and losing
every row (review-y). A control character (an ESC) is written out the same way, so it
does not reach the terminal. JSON keeps the value, escaped as JSON escapes it."""

from __future__ import annotations

import json
import os
from dataclasses import replace
from pathlib import Path

import pytest

from evehap.cli import format_output
from evehap.output.output_path import write_output
from evehap.output.result import HaplogroupResult

#: ``/data/bad<0xff>.bam`` as Python decodes it from the file system
UNDECODABLE = os.fsdecode(b"/data/bad\xff.bam")
#: How TSV and text print it
PRINTED = "/data/bad\\xff.bam"


def _rows() -> list[HaplogroupResult]:
    ok = HaplogroupResult(
        sample_id="bad\udcff", haplogroup="H1", method="kulczynski", input=UNDECODABLE
    )
    failed = HaplogroupResult.failed("", f"{UNDECODABLE}: cannot be read")
    tree = os.fsdecode(b"/trees/t\xe9.json")
    return [
        replace(ok, tree=tree),
        replace(failed, input=UNDECODABLE, tree=tree),
    ]


@pytest.mark.parametrize("fmt", ["tsv", "text"])
def test_tsv_and_text_print_an_undecodable_path_with_its_bytes_escaped(
    tmp_path: Path, fmt: str
) -> None:
    text = format_output(_rows(), fmt)
    out = tmp_path / f"out.{fmt}"
    write_output(str(out), text)
    written = out.read_text(encoding="utf-8")
    assert PRINTED in written
    assert "/trees/t\\xe9.json" in written
    assert f"{PRINTED}: cannot be read" in written
    assert "bad\\xff" in written


def test_json_keeps_the_undecodable_path(tmp_path: Path) -> None:
    rows = json.loads(format_output(_rows(), "json"))
    assert rows[0]["input"] == UNDECODABLE


@pytest.mark.parametrize("fmt", ["tsv", "text"])
def test_a_control_character_in_a_path_is_written_out(tmp_path: Path, fmt: str) -> None:
    """review-y: an ESC in a path reached the terminal (``esc\\x1b[31mred`` turned the
    rest of the output red)."""
    row = HaplogroupResult(
        sample_id="s\x1b[31m",
        haplogroup="H1",
        method="kulczynski",
        input="esc\x1b[31mred\x07\x7f.bam",
        tree="t\x1b]0;title\x07.json",
    )
    text = format_output([row], fmt)
    assert "\x1b" not in text and "\x07" not in text and "\x7f" not in text
    assert "esc\\x1b[31mred\\x07\\x7f.bam" in text
    assert "t\\x1b]0;title\\x07.json" in text
    assert "s\\x1b[31m" in text
