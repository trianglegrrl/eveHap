"""VCF no-calls and samples with no called mtDNA record (TASKS.md A3)."""

from __future__ import annotations

import pytest

from evehap.adapters.vcf import VCFAdapter
from evehap.cli import BUNDLED_REFERENCE as REFERENCE
from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import VcfRecord, haplotype_records, index_vcf, write_vcf

TRUTH = "J1c2"

#: Columns of a TSV row, pinned here so a dropped or added column is noticed
TSV_COLUMN_COUNT = 39


def _truth_records(genotype: str = "1") -> list:
    return list(haplotype_records(all_haplotypes("rcrs")[TRUTH], genotype))


def _assert_no_call(run, sample_id: str = "s") -> None:
    assert run.exit_code == 0, run.stderr
    assert len(run.rows) == 1
    row = run.rows[0]
    assert len(run.stdout.splitlines()[0].split("\t")) == TSV_COLUMN_COUNT
    assert row.sample_id == sample_id
    assert row.haplogroup == "NA"
    assert row.quality == "low"
    assert float(row.score) == 0.0
    assert row.warnings == "NO_CALLED_RECORDS"


@pytest.mark.parametrize("missing", ["./.", "."])
def test_all_missing_genotypes_give_a_no_call(tmp_path, missing):
    path = write_vcf(tmp_path / "s.vcf", ("s",), _truth_records(missing))
    _assert_no_call(classify([path], "rcrs"))


def test_vcf_with_no_records_gives_a_no_call(tmp_path):
    path = write_vcf(tmp_path / "s.vcf", ("s",), [])
    _assert_no_call(classify([path], "rcrs"))


def test_only_filtered_records_give_a_no_call(tmp_path):
    records = [VcfRecord(r.pos, r.ref, r.alt, ("1",), filter="LowQual") for r in _truth_records()]
    path = write_vcf(tmp_path / "s.vcf", ("s",), records)
    _assert_no_call(classify([path], "rcrs"))


def test_requested_sample_with_only_no_calls_gives_a_no_call(tmp_path):
    records = [VcfRecord(r.pos, r.ref, r.alt, ("1", "./.")) for r in _truth_records()]
    path = index_vcf(write_vcf(tmp_path / "s.vcf.gz", ("a", "b"), records))
    _assert_no_call(classify([path], "rcrs", ["--sample-id", "b"]), sample_id="b")
    called = classify([path], "rcrs", ["--sample-id", "a"])
    assert called.rows[0].haplogroup == TRUTH


def test_no_call_is_a_row_in_json_too(tmp_path):
    from click.testing import CliRunner

    from evehap.cli import main

    path = write_vcf(tmp_path / "s.vcf", ("s",), _truth_records("./."))
    args = ["classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args, catch_exceptions=False)
    assert result.exit_code == 0
    assert '"haplogroup": "NA"' in result.stdout


def test_no_call_record_is_unobserved_not_reference(tmp_path):
    records = _truth_records()
    first = records[0]
    records[0] = VcfRecord(first.pos, first.ref, first.alt, ("./.",))
    path = write_vcf(tmp_path / "s.vcf", ("s",), records)
    profile = VCFAdapter(str(REFERENCE)).extract_profile(str(path))
    assert profile.get_observation(first.pos) is None
    assert first.pos in profile.unobserved_positions
    assert profile.assumes_full_coverage
    assert profile.coverage_fraction() < 1.0
    assert profile.metadata["vcf_called_records"] == len(records) - 1


def test_a_called_reference_record_is_enough_to_call(tmp_path):
    """Called records exist (all reference), so the sample is assumed to be rCRS-like."""
    records = [VcfRecord(r.pos, r.ref, r.alt, ("0",)) for r in _truth_records()]
    path = write_vcf(tmp_path / "s.vcf", ("s",), records)
    row = classify([path], "rcrs").rows[0]
    # The rCRS haplogroup on the rCRS tree
    assert row.haplogroup == "H2a2a1"
    assert "NO_CALLED_RECORDS" not in row.warnings
