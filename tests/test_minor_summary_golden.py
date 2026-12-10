"""The minor-allele summary adds fields and changes none (TASKS.md H3).

``tests/fixtures/minor_summary_golden.json`` holds two rows as eveHap e14ec78 (before the
summary) wrote them, ``input`` and ``provenance`` removed: the fixture BAM ERR1341839, and a
U5a1 BAM with 15% of its reads from L2a1 (``tests/truth``, seed 1), whose minor alleles are
classified. Every one of their fields must come out the same with the summary present.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from tests.truth.bam_writer import write_mixed_bam
from tests.truth.haplotype import all_haplotypes

FIXTURES = Path(__file__).parent / "fixtures"
GOLDEN = json.loads((FIXTURES / "minor_summary_golden.json").read_text())

#: The fields the summary adds
NEW_FIELDS = {
    "mixed_site_list",
    "minor_haplogroup",
    "minor_support",
    "minor_conflict",
    "minor_verdict",
    "damage_removed_mixed_sites",
}


def _row(path: Path) -> dict:
    args = ["classify", str(path), "-q", "--output-format", "json"]
    row = json.loads(CliRunner().invoke(main, args, catch_exceptions=False).stdout)[0]
    return {k: v for k, v in row.items() if k not in NEW_FIELDS | {"input", "provenance"}}


@pytest.mark.slow
def test_the_fixture_bams_row_is_unchanged() -> None:
    assert _row(FIXTURES / "ERR1341839.chrM.bam") == GOLDEN["ERR1341839.chrM.bam"]


@pytest.mark.slow
def test_a_mixed_bams_row_is_unchanged(tmp_path: Path) -> None:
    haps = all_haplotypes("rcrs")
    path = tmp_path / "mixed.bam"
    write_mixed_bam(path, haps["U5a1"], haps["L2a1"], 0.15, depth=20, read_length=50, seed=1)
    assert _row(path) == GOLDEN["mixed"]
