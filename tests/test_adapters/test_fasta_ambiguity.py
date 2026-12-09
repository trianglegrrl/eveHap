"""A FASTA ambiguity code is not a call: R at a site was read as A, the
alphabetically first of its two bases, so ``482Y 3394Y`` in a J1c2 sample read as
J1c1's 482C and 3394C and called J1c1. The owner's rule is that a position with no
clear call is unobserved; an ambiguity code is now kept as a mixed site, reported
(AMBIGUOUS_BASE) but left out of scoring, as VCF and BAM inputs leave theirs."""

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
    assert SITE - 1 in profile.observations
    assert SITE + 1 in profile.observations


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
    assert "AMBIGUOUS_BASE" in row["warnings"]
    assert "HETEROPLASMY" not in row["warnings"]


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


# --- a code beside a deletion ---
#
# A deletion is placed at its 3'-most placement, moving across positions the sample shows
# in the repeat's state. A code holding the base the repeat needs there is crossed (one of
# its readings is that base) and carried with the shift to the position the sample's own
# sequence puts it at, a mixed site still. Read as its alphabetically first base, the
# code was lost; never crossed, the deletion stayed where the aligner opened the gap,
# inside the repeat.

#: Codes holding A, rCRS's base at 248 and 249 (a homopolymer AA)
CODES_HOLDING_A = [code for code in AMBIGUITY_CODES if "A" in IUPAC_CODES[code]]
#: The code holding rCRS's base and one other, by rCRS base
PAIR = {"A": "R", "G": "R", "C": "Y", "T": "Y"}


def _without(deleted: range, codes: dict[int, str]) -> str:
    """rCRS with ``deleted`` removed and a code at each position of ``codes``."""
    return "".join(codes.get(p, REF[p - 1]) for p in range(1, len(REF) + 1) if p not in deleted)


def _deleted_and_mixed(profile) -> tuple[list[int], list[int]]:
    deleted = sorted(p for p, o in profile.observations.items() if o.major_allele == "-")
    return deleted, sorted(profile.heteroplasmic_sites)


@pytest.mark.parametrize("code", CODES_HOLDING_A + [c.lower() for c in CODES_HOLDING_A])
def test_a_code_written_for_two_bases_of_a_homopolymer_is_kept_beside_the_deletion(
    code: str,
) -> None:
    """rCRS with 248-249 (AA) written as one code: 249 deleted (3'), 248 the code. It was
    read as 248A, a reference call with the code lost, then (with the code never
    crossed) as 248 deleted and 249 the code."""
    profile = _profile(REF[:247] + code + REF[249:])
    assert _deleted_and_mixed(profile) == ([249], [248])
    assert set(profile.heteroplasmic_sites[248].alleles) == set(IUPAC_CODES[code.upper()])


@pytest.mark.parametrize("code", CODES_HOLDING_A)
def test_a_pre_aligned_deletion_moves_across_a_code_holding_the_repeat_s_base(
    code: str,
) -> None:
    """Gapped and of rCRS length (the naive reading): 248 deleted, 249 a code holding A.
    The sample is G, code, T at 247-250 either way: 249 deleted, 248 the code."""
    profile = _profile(REF[:247] + "-" + code + REF[249:])
    assert _deleted_and_mixed(profile) == ([249], [248])


def test_a_pre_aligned_deletion_stops_at_a_code_without_the_repeat_s_base() -> None:
    """248 deleted, 249 written Y (C/T): no reading of Y is the A the move needs."""
    profile = _profile(REF[:247] + "-Y" + REF[249:])
    assert _deleted_and_mixed(profile) == ([248], [249])


#: Not 8270: the aligner matches its Y with 8279's T and deletes 8270-8278, not a shift
#: of the repeat (so also when a code was read as its first base)
@pytest.mark.parametrize("site", [8266, 8271, 8272, 8275, 8278, 8280, 8290, 8291])
def test_a_code_in_the_9bp_repeat_leaves_8281_8289_deleted(site: int) -> None:
    """rCRS with 8281-8289 deleted and a code at ``site`` (rCRS coordinates, before the
    deletion): the deletion at 8281-8289 as the tree writes it, the code at ``site``.
    With the code never crossed, Y at 8272 read 8272-8280 deleted."""
    sequence = _without(range(8281, 8290), {site: PAIR[REF[site - 1]]})
    profile = _profile(sequence)
    assert _deleted_and_mixed(profile) == (list(range(8281, 8290)), [site])


#: Not 16183 (A, written R): the aligner deletes it and matches the R with 16184's C, not
#: a shift of the repeat (so also when a code was read as its first base)
@pytest.mark.parametrize("site", [16180, 16182, 16185, 16186, 16189])
def test_a_code_beside_16184d_leaves_the_deletion_3_prime(site: int) -> None:
    """rCRS 16184-16188 is CCCCC: one deleted is 16188d. A code at 16185 (rCRS
    coordinates) is the second C left, 16184 once the deletion is at 16188."""
    sequence = _without(range(16184, 16185), {site: PAIR[REF[site - 1]]})
    expected_site = site - 1 if 16185 <= site <= 16188 else site
    assert _deleted_and_mixed(_profile(sequence)) == ([16188], [expected_site])


def test_a_code_beside_a_deletion_in_a_repeat_is_reported(tmp_path: Path) -> None:
    """M2a2 (8502G, rCRS 8501-8502 AA) with 8501-8502 written as one R: 8501d with
    8502R, or 8502d with 8501R, the same sequence. The adapter holds the 3'-most (the R
    at 8501); the tree's states fit neither better (``evehap.core.deletion_placement``),
    so 8501-8502 are unobserved and the R reported (AMBIGUOUS_BASE). Read as its first
    base, the R was 8501A, a reference call, and not reported; always crossing read 8502d
    with 8502G missing."""
    sequence = haplotype("rcrs", "M2a2").sequence()
    assert REF[8500:8502] == "AA"
    assert sequence[8501] == "G"
    edited = sequence[:8500] + "R" + sequence[8502:]
    assert _deleted_and_mixed(_profile(edited))[1] == [8501]
    fasta = write_fasta(tmp_path / "s.fasta", [("s", edited)])
    result = CliRunner().invoke(main, ["classify", str(fasta), "--output-format", "json", "-q"])
    assert result.exit_code == 0, result.output
    row = json.loads(result.stdout)[0]
    assert row["haplogroup"] == "M2a2"
    assert "8502G" not in row["missing_mutations"]
    assert "8502d" not in row["extra_mutations"]
    assert "AMBIGUOUS_BASE" in row["warnings"]
    assert "HETEROPLASMY" not in row["warnings"]
