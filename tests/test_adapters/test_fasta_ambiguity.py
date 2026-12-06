"""A FASTA ambiguity code is not a call (review-cc item 4): R at a site was read as A, the
alphabetically first of its two bases, so ``482Y 3394Y`` in a J1c2 sample read as
J1c1's 482C and 3394C and called J1c1. The owner's rule is that a position with no
clear call is unobserved; an ambiguity code is now kept as a mixed site, reported
(HETEROPLASMY) but left out of scoring, as VCF and BAM inputs leave theirs."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.fasta import IUPAC_CODES, FASTAAdapter
from evehap.cli import TREE_TYPES, main
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta

REF = rcrs_sequence()
#: Codes for two or three bases
AMBIGUITY_CODES = sorted(code for code, bases in IUPAC_CODES.items() if len(bases) > 1)
#: Where a code is put, and a base deleted far from it so the sample needs aligning
SITE = 1000
DELETED_FOR_ALIGNMENT = 8000


def _profile(sequence: str):
    reference = str(TREE_TYPES["rcrs"]["reference"])
    return FASTAAdapter(reference_path=reference)._profile("s", sequence)


def _with(sequence: str, edits: dict[int, str]) -> str:
    bases = list(sequence)
    for position, code in edits.items():
        bases[position - 1] = code
    return "".join(bases)


@pytest.mark.parametrize("aligned", [False, True], ids=["naive", "aligned"])
@pytest.mark.parametrize("code", AMBIGUITY_CODES)
def test_an_ambiguity_code_is_a_mixed_site_not_a_call(code: str, aligned: bool) -> None:
    sequence = _with(REF, {SITE: code})
    if aligned:
        sequence = sequence[: DELETED_FOR_ALIGNMENT - 1] + sequence[DELETED_FOR_ALIGNMENT:]
    profile = _profile(sequence)
    assert SITE not in profile.observations
    assert profile.called_allele(SITE, REF) is None
    site = profile.heteroplasmic_sites[SITE]
    assert set(site.alleles) == set(IUPAC_CODES[code])
    assert SITE - 1 in profile.observations and SITE + 1 in profile.observations


def _classify(tmp_path: Path, edits: dict[int, str]) -> dict:
    sequence = _with(haplotype("rcrs", "J1c2").sequence(), edits)
    fasta = write_fasta(tmp_path / "s.fasta", [("s", sequence)])
    args = ["classify", str(fasta), "--output-format", "json", "-q"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    rows: list[dict] = json.loads(result.stdout)
    return rows[0]


def test_codes_holding_a_sibling_s_bases_do_not_call_the_sibling(tmp_path: Path) -> None:
    """J1c1 is 482C 3394C; Y (C/T) at both read as C called J1c1, 188G extra."""
    row = _classify(tmp_path, {482: "Y", 3394: "Y"})
    assert row["haplogroup"] == "J1c2"
    assert row["extra_mutations"] == []
    assert "HETEROPLASMY" in row["warnings"]


@pytest.mark.parametrize("code", ["R", "K", "S"])
def test_a_code_at_the_sample_s_own_site_leaves_it_unobserved(tmp_path: Path, code: str) -> None:
    """188G defines J1c2: K (G/T) read as G found it, R and S read as A and C did not.
    Unobserved alike, the call backs off to J1c and nothing is extra."""
    row = _classify(tmp_path, {188: code})
    assert row["haplogroup"] == "J1c"
    assert row["extra_mutations"] == []
    assert "188G" not in row["found_mutations"]


def test_a_code_at_a_site_off_the_tree_is_not_an_extra_mutation(tmp_path: Path) -> None:
    row = _classify(tmp_path, {SITE: "M"})
    assert row["haplogroup"] == "J1c2"
    assert row["extra_mutations"] == []
