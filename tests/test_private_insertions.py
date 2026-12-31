"""``extra_mutations`` lists the sample's private insertions (TASKS.md G16).

A private variant is one the call does not expect. Substitutions and deleted positions
were listed; an insertion never was, since ``AlleleProfile.get_variants`` gives none.

Expected values are from the tree and rCRS, not from eveHap's output. H3at1 on the rCRS
tree is 263G 750G 1438G 4769G 6776C 8860G 9525A 15224T 15326G and 2156.1A (rCRS 2151-2156
is AAAAAA and 2157 is T, so 2156 is the insertion's 3'-most anchor). rCRS 9999-10002 is
A G T A: a C, or CA, inserted after 10000 can be written at no other anchor, and deleting
10000-10001 (GT) at no other positions.
"""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.polys import parse_poly
from evehap.core.private_insertions import private_insertions
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import Haplotype, haplotype
from tests.truth.writers import VcfRecord, hsd_tokens, variant_alleles, write_fasta, write_vcf

NODE = "H3at1"
EXPECTED_INSERTION = "2156.1A"
ANCHOR = 10000
YORUBA = Path(__file__).parent / "fixtures" / "arrays" / "yoruba_23andme.txt"


def _hap(*insertions: tuple[int, str], deletions: tuple[int, ...] = ()) -> Haplotype:
    """H3at1 with ``insertions`` (in place of its own at the same anchor) and ``deletions``."""
    node = haplotype("rcrs", NODE)
    inserted = {**dict(node.insertions), **dict(insertions)}
    return replace(node, insertions=tuple(sorted(inserted.items())), deletions=deletions)


def _classify(path: Path) -> dict:
    result = CliRunner().invoke(main, ["classify", str(path), "--output-format", "json", "-q"])
    assert result.exit_code == 0, result.output
    rows: list[dict] = json.loads(result.stdout)
    return rows[0]


def _fasta(tmp_path: Path, hap: Haplotype) -> dict:
    return _classify(write_fasta(tmp_path / "s.fasta", [("s", hap.sequence())]))


def _hsd(tmp_path: Path, *tokens: str) -> dict:
    path = tmp_path / "s.hsd"
    line = ["s", "1-16569", "?", *hsd_tokens(haplotype("rcrs", NODE)), *tokens]
    path.write_text("\t".join(line) + "\n")
    return _classify(path)


def _insertion_tokens(row: dict) -> list[str]:
    return [token for token in row["extra_mutations"] if "." in token]


# --- FASTA -------------------------------------------------------------------------------


def test_the_fasta_of_the_node_is_called_the_node(tmp_path: Path) -> None:
    assert _fasta(tmp_path, _hap())["haplogroup"] == NODE


def test_a_fasta_without_a_private_insertion_lists_none(tmp_path: Path) -> None:
    assert _insertion_tokens(_fasta(tmp_path, _hap())) == []


def test_a_fasta_with_one_inserted_base_lists_it(tmp_path: Path) -> None:
    assert _insertion_tokens(_fasta(tmp_path, _hap((ANCHOR, "C")))) == ["10000.1C"]


def test_a_private_insertion_does_not_move_the_call(tmp_path: Path) -> None:
    assert _fasta(tmp_path, _hap((ANCHOR, "C")))["haplogroup"] == NODE


def test_an_expected_insertion_that_is_carried_is_found(tmp_path: Path) -> None:
    assert EXPECTED_INSERTION in _fasta(tmp_path, _hap((ANCHOR, "C")))["found_mutations"]


def test_an_expected_insertion_that_is_carried_is_not_extra(tmp_path: Path) -> None:
    assert EXPECTED_INSERTION not in _fasta(tmp_path, _hap((ANCHOR, "C")))["extra_mutations"]


def test_a_private_insertion_of_two_bases_is_one_token(tmp_path: Path) -> None:
    assert _insertion_tokens(_fasta(tmp_path, _hap((ANCHOR, "CA")))) == ["10000.1CA"]


def test_a_base_more_than_the_expected_insertion_is_listed_from_its_slot(tmp_path: Path) -> None:
    """2156.1A expected, AA inserted: the first A is the node's, the second is private."""
    assert _insertion_tokens(_fasta(tmp_path, _hap((2156, "AA")))) == ["2156.2A"]


def test_a_longer_insertion_still_carries_the_expected_one(tmp_path: Path) -> None:
    assert EXPECTED_INSERTION in _fasta(tmp_path, _hap((2156, "AA")))["found_mutations"]


def test_private_deleted_positions_stay_one_token_each(tmp_path: Path) -> None:
    row = _fasta(tmp_path, _hap((ANCHOR + 100, "C"), deletions=(ANCHOR, ANCHOR + 1)))
    assert [t for t in row["extra_mutations"] if t.endswith("d")] == ["10000d", "10001d"]


def test_the_tokens_are_in_position_order(tmp_path: Path) -> None:
    """Neither 5000G nor 12000T is H3at1's (rCRS has A and C): the insertion is between."""
    hap = _hap((ANCHOR, "C"))
    hap = replace(hap, substitutions=(*hap.substitutions, (5000, "G"), (12000, "T")))
    assert _fasta(tmp_path, hap)["extra_mutations"] == ["5000G", "10000.1C", "12000T"]


# --- HSD and VCF -------------------------------------------------------------------------


def test_an_hsd_private_insertion_is_listed(tmp_path: Path) -> None:
    assert _insertion_tokens(_hsd(tmp_path, "10000.1C")) == ["10000.1C"]


def test_an_hsd_insertion_written_base_by_base_is_one_token(tmp_path: Path) -> None:
    assert _insertion_tokens(_hsd(tmp_path, "10000.1C", "10000.2A")) == ["10000.1CA"]


def test_an_hsd_insertion_is_listed_at_its_3_prime_anchor(tmp_path: Path) -> None:
    """An A after 2151 is an A after 2156, where the node's own A is: the second there."""
    assert _insertion_tokens(_hsd(tmp_path, "2151.1A")) == ["2156.2A"]


def test_a_hotspot_insertion_is_not_listed(tmp_path: Path) -> None:
    """315.1C is one of Haplogrep's hotspots (``evehap.core.hotspots``), left out of the
    sample before it is classified, as 16519C is: it was never a private variant."""
    assert _insertion_tokens(_hsd(tmp_path, "315.1C")) == []


def test_a_hotspot_insertion_is_warned_of(tmp_path: Path) -> None:
    assert "HOTSPOT_VARIANT" in _hsd(tmp_path, "315.1C")["warnings"]


@pytest.mark.parametrize("token", ["10000.1N", "10000.1R"])
def test_an_hsd_insertion_of_unknown_bases_is_not_listed(tmp_path: Path, token: str) -> None:
    assert _insertion_tokens(_hsd(tmp_path, token)) == []


def test_a_vcf_private_insertion_is_listed(tmp_path: Path) -> None:
    records = [VcfRecord(p, r, a, ("1",)) for p, r, a in variant_alleles(haplotype("rcrs", NODE))]
    records.append(VcfRecord(ANCHOR, "G", "GC", ("1",)))
    path = write_vcf(tmp_path / "s.vcf", ["s"], sorted(records, key=lambda r: r.pos))
    assert _insertion_tokens(_classify(path)) == ["10000.1C"]


def test_a_microarray_file_lists_no_insertion() -> None:
    assert _insertion_tokens(_classify(YORUBA)) == []


# --- the rule, on a hand-built profile -----------------------------------------------------


def _profile(inserted: dict[int, str], observes: bool = True) -> AlleleProfile:
    profile = AlleleProfile("s", "vcf", assumes_full_coverage=True)
    profile.observes_insertions = observes
    for anchor, bases in inserted.items():
        profile.add_insertion(anchor, bases)
    return profile


def _private(profile: AlleleProfile, *found: str) -> list[str]:
    return [m.canonical for m in private_insertions(profile, [parse_poly(p) for p in found])]


def test_an_input_that_cannot_observe_insertions_lists_none() -> None:
    assert _private(_profile({ANCHOR: "C"}, observes=False)) == []


def test_other_bases_than_the_expected_insertion_are_listed_whole() -> None:
    """2156.1A expected and not found (a G is inserted): the G is private."""
    assert _private(_profile({2156: "G"})) == ["2156.1G"]


def test_an_insertion_whose_first_base_is_not_the_expected_one_is_listed_whole() -> None:
    assert _private(_profile({2156: "GA"})) == ["2156.1GA"]


def test_an_insertion_found_whole_is_not_listed() -> None:
    assert _private(_profile({2156: "A"}), EXPECTED_INSERTION) == []


def test_bases_between_two_found_slots_are_one_token() -> None:
    """Slots 1 and 4 found: slots 2 and 3 are private."""
    assert _private(_profile({ANCHOR: "CAAC"}), "10000.1C", "10000.4C") == ["10000.2AA"]


def test_bases_on_both_sides_of_a_found_slot_are_two_tokens() -> None:
    assert _private(_profile({ANCHOR: "CAC"}), "10000.2A") == ["10000.1C", "10000.3C"]


def test_a_found_insertion_of_several_bases_covers_each_of_them() -> None:
    profile = _profile({8289: "CCCCCTCTACCCCCTCTA"})
    assert _private(profile, "8289.1CCCCCTCTA") == ["8289.10CCCCCTCTA"]


def test_an_anchor_whose_insertion_is_unknown_is_not_listed() -> None:
    profile = _profile({ANCHOR: "C"})
    profile.unknown_insertions.add(ANCHOR)
    assert _private(profile) == []


def test_an_anchor_an_unknown_insertion_may_be_stored_at_is_not_listed() -> None:
    profile = _profile({})
    profile.add_unknown_insertion(ANCHOR, "N")
    profile.insertions[ANCHOR] = "C"
    assert _private(profile) == []


def test_an_insertion_holding_n_is_not_listed() -> None:
    assert _private(_profile({ANCHOR: "CN"})) == []


def test_a_private_insertion_is_an_insertion_mutation() -> None:
    (mutation,) = private_insertions(_profile({ANCHOR: "C"}), [])
    assert mutation == replace(parse_poly("10000.1C"), notation="")


def test_a_substitution_at_the_anchor_is_not_an_insertion() -> None:
    profile = _profile({ANCHOR: "C"})
    profile.add_observation(AlleleObservation(ANCHOR, rcrs_sequence()[ANCHOR - 1], {"A": 1.0}))
    assert _private(profile) == ["10000.1C"]
