"""``evehap info`` on a multi-sample VCF, HSD or FASTA says how many samples the file
holds and that the lines after describe the first; a one-sample file says 1."""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from tests.truth.haplotype import haplotype
from tests.truth.writers import VcfRecord, variant_alleles, write_fasta, write_hsd, write_vcf

H1 = haplotype("rcrs", "H1")
J1C2 = haplotype("rcrs", "J1c2")
FIRST_SHOWN = "(the lines below describe the first; classify reads every sample)"


def _hsd(tmp: Path) -> Path:
    return write_hsd(tmp / "three.hsd", [("s1", H1), ("s2", J1C2), ("s3", H1)])


def _vcf(tmp: Path) -> Path:
    path = tmp / "three.vcf"
    records = [VcfRecord(pos, ref, alt, ("1", "1", "1")) for pos, ref, alt in variant_alleles(H1)]
    return write_vcf(path, ["s1", "s2", "s3"], records)


def _fasta(tmp: Path) -> Path:
    records = [(name, hap.sequence()) for name, hap in (("s1", H1), ("s2", J1C2), ("s3", H1))]
    return write_fasta(tmp / "three.fasta", records)


@pytest.mark.parametrize("make", [_hsd, _vcf, _fasta], ids=["hsd", "vcf", "fasta"])
def test_info_counts_the_samples_and_names_the_one_shown(make, tmp_path: Path) -> None:
    result = CliRunner().invoke(main, ["info", str(make(tmp_path))])
    assert result.exit_code == 0, result.output
    lines = result.output.splitlines()
    assert f"Samples: 3 {FIRST_SHOWN}" in lines
    assert "Sample ID: s1" in lines


def test_info_on_one_sample_says_one(tmp_path: Path) -> None:
    path = write_hsd(tmp_path / "one.hsd", [("only", H1)])
    result = CliRunner().invoke(main, ["info", str(path)])
    assert result.exit_code == 0, result.output
    assert "Samples: 1" in result.output.splitlines()
