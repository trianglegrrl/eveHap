"""Whether the damage filter ran, and what it masked, is in every format (TASKS.md G12).

``damage_masked_bases`` was in JSON only; TSV did not show ``damage_filtered`` either, so a
TSV of filtered and unfiltered runs could not be told apart.
"""

from __future__ import annotations

import json
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import format_output, main
from evehap.output.result import HaplogroupResult

BAM = Path(__file__).parent / "fixtures" / "ERR1341839.chrM.bam"


def _rows(*args: str) -> list:
    result = CliRunner().invoke(main, ["classify", str(BAM), "-q", *args])
    assert result.exit_code == 0, result.output
    header, *lines = result.stdout.splitlines()
    return [dict(zip(header.split("\t"), line.split("\t"), strict=True)) for line in lines]


def test_tsv_says_whether_the_filter_ran_and_what_it_masked() -> None:
    (filtered,) = _rows("--damage-filter")
    json_run = CliRunner().invoke(
        main, ["classify", str(BAM), "-q", "--damage-filter", "--output-format", "json"]
    )
    masked = json.loads(json_run.stdout)[0]["damage_masked_bases"]
    assert masked > 0
    assert filtered["damage_filtered"] == "true"
    assert filtered["damage_masked_bases"] == str(masked)
    (plain,) = _rows()
    assert plain["damage_filtered"] == "false"
    assert plain["damage_masked_bases"] == ""


def test_text_says_what_the_filter_masked() -> None:
    row = HaplogroupResult(
        sample_id="s", haplogroup="H1", damage_filtered=True, damage_masked_bases=12345
    )
    assert (
        "  Damage filter: 12,345 damage-type read bases ignored"
        in format_output([row], "text").splitlines()
    )
    unfiltered = format_output([HaplogroupResult(sample_id="s", haplogroup="H1")], "text")
    assert "Damage filter" not in unfiltered


def test_a_failed_row_leaves_them_empty() -> None:
    failed = HaplogroupResult.failed("s", "unreadable")
    fields = dict(
        zip(HaplogroupResult.tsv_header().split("\t"), failed.to_tsv_row().split("\t"), strict=True)
    )
    assert fields["damage_filtered"] == ""
    assert fields["damage_masked_bases"] == ""
