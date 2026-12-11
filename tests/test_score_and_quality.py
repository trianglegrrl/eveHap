"""The score is not called a probability, and quality never contradicts it (TASKS.md G1).

``confidence`` read as a probability: "high" calls were exact 34% of the time on a
reviewer's simulated set. It is a similarity score, now named ``score`` (JSON keeps
``confidence`` as the same number), and ``quality`` is read from it by fixed thresholds.
"""

from __future__ import annotations

import json
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import format_output, main
from evehap.core.reported import HIGH_QUALITY_SCORE, MEDIUM_QUALITY_SCORE
from evehap.output.result import HaplogroupResult
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import write_hsd

FIXTURES = Path(__file__).parent / "fixtures"
BAMS = sorted(FIXTURES.glob("*.bam"))
#: HSD ranges that show a whole genome, the control region, and one hypervariable segment
RANGES = ("1-16569", "16024-16569;1-576", "16024-16365")


def _label(score: float) -> str:
    if score >= HIGH_QUALITY_SCORE:
        return "high"
    return "medium" if score >= MEDIUM_QUALITY_SCORE else "low"


def _rows(tmp_path: Path) -> list:
    """JSON rows for 40 haplogroups at each RANGES, and the BAM fixtures."""
    nodes = sorted(all_haplotypes("rcrs"))[::160][:40]
    inputs = [
        write_hsd(
            tmp_path / f"r{k}.hsd",
            [(n, all_haplotypes("rcrs")[n]) for n in nodes],
            coverage_range=covered,
        )
        for k, covered in enumerate(RANGES)
    ]
    args = ["classify", *map(str, [*inputs, *BAMS]), "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    rows: list = json.loads(result.stdout)
    return rows


def test_quality_is_read_from_the_score_on_every_row(tmp_path: Path) -> None:
    rows = _rows(tmp_path)
    labels = {row["quality"] for row in rows}
    assert labels >= {"high", "low"}, labels  # the set has both ends
    for row in rows:
        assert row["quality"] == _label(row["score"]), row
        assert row["score"] == row["confidence"]
        if row["haplogroup"] == "NA":
            assert row["score"] == 0.0
            assert row["quality"] == "low"
        if "BACKED_OFF" in row["warnings"] or "ROOT_PARTLY_SHOWN" in row["warnings"]:
            assert row["quality"] != "high"


def test_tsv_and_text_name_it_score() -> None:
    result = CliRunner().invoke(main, ["classify", str(BAMS[0]), "-q"])
    header = result.stdout.splitlines()[0].split("\t")
    assert "score" in header
    assert "confidence" not in header
    assert header.index("score") == header.index("haplogroup") + 1
    text = format_output([HaplogroupResult(sample_id="s", haplogroup="H1", confidence=0.9)], "text")
    assert "  Score: 0.900" in text.splitlines()
    assert "Confidence" not in text


def test_help_says_the_score_is_not_a_probability() -> None:
    help_text = CliRunner().invoke(main, ["classify", "--help"], terminal_width=200).stdout
    flat = " ".join(help_text.split())
    assert "not a probability" in flat
    assert "quality" in flat
    assert "0.9" in flat
    assert "0.7" in flat
