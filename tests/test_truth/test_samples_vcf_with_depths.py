"""``write_samples_vcf_with_depths`` writes only depths a caller could (TASKS.md K5)."""

from __future__ import annotations

from pathlib import Path

import pytest

from tests.truth.haplotype import Haplotype
from tests.truth.sample_files import Sample, write_samples_vcf_with_depths

#: Two samples with another ALT at 73 (rCRS A): one record each, so each sample would get
#: READ_DEPTH reads of A at the other's record, against its own call
A73G = Sample("g", Haplotype("x", ((73, "G"),), (), (), ()))
A73C = Sample("c", Haplotype("y", ((73, "C"),), (), (), ()))


def _records(path: Path) -> list[list[str]]:
    lines = path.read_text().splitlines()
    return [line.split("\t") for line in lines if not line.startswith("#")]


def test_one_sample_gets_its_depths(tmp_path: Path) -> None:
    (record,) = _records(write_samples_vcf_with_depths(tmp_path / "s.vcf", [A73G]))
    assert record[8:] == ["GT:AD:DP", "1:0,30:30"]


def test_a_position_with_two_records_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="two records at 73"):
        write_samples_vcf_with_depths(tmp_path / "s.vcf", [A73G, A73C])


def test_a_genotype_without_depths_is_named(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr("tests.truth.sample_files._genotype", lambda sample, allele: "./.")
    with pytest.raises(ValueError, match=r"no allele depths for genotype '\./\.'"):
        write_samples_vcf_with_depths(tmp_path / "s.vcf", [A73G])
