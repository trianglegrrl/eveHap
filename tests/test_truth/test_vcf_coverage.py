"""A VCF's coverage is not measured, an all-sites VCF's and a gVCF's included: it is
reported as not measured (TASKS.md A3, G3, G14).

Scoring still assumes unlisted positions are reference, so calls and confidence are the
values recorded before coverage was reported as unknown.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.output.result import UNKNOWN_COVERAGE_TEXT
from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes, rcrs_sequence
from tests.truth.writers import VcfRecord, haplotype_records, write_vcf

# (first, last) positions of a filtered record that leaves its span unobserved
SMALL_GAP = (5, 6)
HALF_GAP = (1000, 9999)
MOST_GAP = (3000, 15000)


def _vcf(tmp_path: Path, tree_type: str, node: str, gap: tuple[int, int]) -> Path:
    first, last = gap
    ref = rcrs_sequence()
    records = [
        r
        for r in haplotype_records(all_haplotypes(tree_type)[node])
        if not first <= r.pos <= last + len(r.ref)
    ]
    records.append(VcfRecord(first, ref[first - 1 : last], ref[first - 1], ("1",), "LowQual"))
    return write_vcf(tmp_path / "s.vcf", ("s",), records)


# Recorded before this change: haplogroup, confidence, method. The three calls with a gap
# that hides defining sites changed with TASKS.md A22: they were descendants of the truth
# (J1c2a1a, L3e2a3) or the truth winning a tie on unevaluated depth (L0a1); now the truth,
# or its parent when the truth's own sites are hidden. T2e1a1b's own branch is 16189C
# alone, a state the tree changes on more than 100 branches: since TASKS.md A17 a call
# resting only on such states is never "high", so its confidence stays below 0.9.
@pytest.mark.parametrize(
    ("tree_type", "node", "gap", "expected"),
    [
        ("rcrs", "J1c2", SMALL_GAP, ("J1c2", "1.000", "kulczynski")),
        ("rcrs", "U5a1a1", SMALL_GAP, ("U5a1a1", "1.000", "kulczynski")),
        ("rcrs", "L3e2", SMALL_GAP, ("L3e2", "1.000", "kulczynski")),
        ("rsrs", "T2e1a1b", SMALL_GAP, ("T2e1a1b", "0.899", "kulczynski")),
        ("rsrs", "C4", SMALL_GAP, ("C4", "1.000", "kulczynski")),
        ("rsrs", "L0a1", SMALL_GAP, ("L0a1", "1.000", "kulczynski")),
        ("rcrs", "J1c2", HALF_GAP, ("J1c2", "0.700", "kulczynski")),
        ("rcrs", "L3e2", MOST_GAP, ("L3e2", "0.700", "kulczynski")),
        ("rsrs", "T2e1a1b", HALF_GAP, ("T2e1a1b", "0.700", "kulczynski")),
        ("rsrs", "L0a1", MOST_GAP, ("L0a1'4", "0.700", "kulczynski")),
    ],
)
def test_calls_and_confidence_are_unchanged_and_coverage_is_unknown(
    tmp_path, tree_type, node, gap, expected
):
    row = classify([_vcf(tmp_path, tree_type, node, gap)], tree_type).rows[0]
    assert (row.haplogroup, row.score, row.method) == expected
    assert row.coverage == ""
    assert "LOW_COVERAGE" not in row.warnings.split(";")


def _invoke(*args: str) -> str:
    result = CliRunner().invoke(main, list(args), catch_exceptions=False)
    assert result.exit_code == 0, result.stderr
    return result.stdout


def _coverage_in_json(path: Path) -> float | None:
    out = _invoke("classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json")
    coverage: float | None = json.loads(out)[0]["coverage_fraction"]
    return coverage


def test_json_coverage_is_null(tmp_path):
    assert _coverage_in_json(_vcf(tmp_path, "rcrs", "J1c2", SMALL_GAP)) is None


def test_text_and_info_show_the_unknown_coverage_label(tmp_path):
    path = _vcf(tmp_path, "rcrs", "J1c2", SMALL_GAP)
    text = _invoke("classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "text")
    assert f"Coverage: {UNKNOWN_COVERAGE_TEXT}" in text
    assert f"Coverage: {UNKNOWN_COVERAGE_TEXT}" in _invoke("info", str(path))


def test_the_unknown_coverage_label_says_vcf_coverage_is_not_measured():
    """Every VCF's coverage is unmeasured, an all-sites VCF's and a gVCF's included."""
    assert UNKNOWN_COVERAGE_TEXT == "not measured for VCF input"


def test_vcf_no_call_coverage_is_unknown_too(tmp_path):
    path = write_vcf(tmp_path / "s.vcf", ("s",), [])
    row = classify([path], "rcrs").rows[0]
    assert row.haplogroup == "NA"
    assert row.coverage == ""
    assert _coverage_in_json(path) is None


def test_measured_coverage_is_still_printed(tmp_path):
    from tests.truth.writers import write_fasta

    sequence = rcrs_sequence()
    half = len(sequence) // 2
    path = write_fasta(
        tmp_path / "s.fasta", [("s", sequence[:half] + "N" * (len(sequence) - half))]
    )
    row = classify([path], "rcrs").rows[0]
    assert float(row.coverage) == pytest.approx(0.5, abs=0.01)
