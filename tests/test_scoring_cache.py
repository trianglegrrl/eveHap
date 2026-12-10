"""Scoring's caches change no call and no score (TASKS.md F2).

``tests/fixtures/scoring_golden.json`` holds 25 rows as eveHap c8eab22 (before the caches)
wrote them, ``input`` and ``provenance`` removed: the four HSD samples, three golden FASTA
records and the fixture BAM ERR1341839 on each bundled tree, and a U5a1 BAM with 15% of its
reads from L2a1 (``tests/truth``, seed 1) on rcrs. JSON keeps the alternatives' scores to the
last bit, so every field must come out the same.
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
GOLDEN = json.loads((FIXTURES / "scoring_golden.json").read_text())
GOLDEN_FASTA = FIXTURES / "golden" / "1kg_phase3_chrMT_golden.fasta.gz"
#: The input of each kind of fixture row
INPUTS = {
    "hsd": FIXTURES / "synthetic_samples.hsd",
    "fasta": GOLDEN_FASTA,
    "bam": FIXTURES / "ERR1341839.chrM.bam",
}


def _row(path: Path, tree: str, *extra: str) -> dict:
    args = ["classify", str(path), "-q", "--output-format", "json", "--tree-type", tree, *extra]
    rows = json.loads(CliRunner().invoke(main, args, catch_exceptions=False).stdout)
    (row,) = rows
    return {k: v for k, v in row.items() if k not in {"input", "provenance"}}


FIXTURE_KEYS = sorted(key for key in GOLDEN if not key.endswith("/mixed"))


@pytest.mark.slow
@pytest.mark.parametrize("key", FIXTURE_KEYS)
def test_a_fixture_rows_every_field_is_unchanged(key: str) -> None:
    tree, kind, sample = key.split("/")
    # The BAM holds one sample, and --sample-id is refused for BAM input
    extra = () if kind == "bam" else ("--sample-id", sample)
    assert _row(INPUTS[kind], tree, *extra) == GOLDEN[key]


@pytest.mark.slow
def test_a_mixed_bams_every_field_is_unchanged(tmp_path: Path) -> None:
    haps = all_haplotypes("rcrs")
    path = tmp_path / "mixed.bam"
    write_mixed_bam(path, haps["U5a1"], haps["L2a1"], 0.15, depth=20, read_length=50, seed=1)
    assert _row(path, "rcrs") == GOLDEN["rcrs/bam/mixed"]
