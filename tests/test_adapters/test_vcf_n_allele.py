"""A VCF record calling N is not a call (review-cc item 4): ALT N with GT 1 at 185, 228
and 462 of a J1c2 sample made an observation of N, which the scorer counted against
J1c (185A, 228A and 462T missing, 185N, 228N and 462N extra). The owner's rule is that
a position with no clear call is unobserved, as a no-call (GT .) already is."""

from __future__ import annotations

import json
from pathlib import Path

from click.testing import CliRunner

from evehap.adapters.vcf import VCFAdapter
from evehap.cli import TREE_TYPES, main
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import haplotype
from tests.truth.writers import VcfRecord, variant_alleles, write_vcf

REF = rcrs_sequence()
#: Sites of J1c2's path (J1c's own: 185A, 228A, 462T) given ALT N
N_SITES = (185, 228, 462)


def _vcf(tmp_path: Path) -> Path:
    records = [
        VcfRecord(pos, ref, "N" if pos in N_SITES else alt, ("1",))
        for pos, ref, alt in variant_alleles(haplotype("rcrs", "J1c2"))
    ]
    return write_vcf(tmp_path / "s.vcf", ["s"], records)


def test_an_n_allele_is_unobserved(tmp_path: Path) -> None:
    reference = str(TREE_TYPES["rcrs"]["reference"])
    profile = VCFAdapter(reference_path=reference).extract_profile(str(_vcf(tmp_path)))
    for position in N_SITES:
        assert position not in profile.observations
        assert profile.called_allele(position, REF) is None


def test_an_n_allele_is_neither_missing_nor_extra(tmp_path: Path) -> None:
    result = CliRunner().invoke(
        main, ["classify", str(_vcf(tmp_path)), "--output-format", "json", "-q"]
    )
    assert result.exit_code == 0, result.output
    row = json.loads(result.stdout)[0]
    assert row["haplogroup"] == "J1c2"
    assert row["missing_mutations"] == []
    assert row["extra_mutations"] == []
