"""The rCRS contig check names the file it refuses (TASKS.md B17).

With several inputs, "The BAM's mtDNA contig 'chrM' has M5 ..." did not say which file
was refused. The refusal now names it, from the adapter and from ``evehap damage``.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.bam import BAMAdapter
from evehap.cli import main
from tests.test_adapters.test_bam_contig_check import HG19_CHRM_LENGTH, _bam


@pytest.mark.parametrize(
    ("length", "md5"), [(HG19_CHRM_LENGTH, None), (16569, "0" * 32)], ids=["length", "m5"]
)
def test_the_refusal_names_the_file(tmp_path: Path, length: int, md5: str | None) -> None:
    bam = _bam(tmp_path / "other.bam", length, md5=md5)
    with pytest.raises(ValueError) as refused:
        BAMAdapter().extract_profile(bam)
    assert str(refused.value).startswith(f"{bam}: ")


def test_damage_names_the_refused_file(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "hg19.bam", HG19_CHRM_LENGTH)
    result = CliRunner().invoke(main, ["damage", bam])
    assert result.exit_code == 1
    assert f"{bam}: " in result.stderr

