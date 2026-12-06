"""An inserted N or ambiguity code leaves the insertion unobserved (review-ee A2/A3).

H3at1 is defined by 2156.1A and 9525A. A VCF ALT ``AN`` at 2156 stored an insertion of N,
which the scorer read as "not A" and the call backed off to H3at; HSD ``2156.1N`` was
skipped and the anchor read as having no insertion, with the same result. An inserted
base that is not A, C, G or T says that bases are inserted but not which: whether the
tree's insertion is there is unknown, wherever the bases could be placed, and the anchor's
own base stays observed.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.hsd import HSDAdapter
from evehap.adapters.vcf import VCFAdapter
from evehap.cli import TREE_TYPES, main
from evehap.core.indels import insertion_anchors, right_align_insertion
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import haplotype
from tests.truth.writers import VcfRecord, hsd_tokens, variant_alleles, write_fasta, write_vcf

REF = rcrs_sequence()
NODE = "H3at1"
ANCHOR = 2156  # rCRS 2151-2156 is AAAAAA, so 2156.1A is at its 3'-most anchor
REFERENCE = str(TREE_TYPES["rcrs"]["reference"])


def _classify(path: Path) -> dict:
    result = CliRunner().invoke(main, ["classify", str(path), "--output-format", "json", "-q"])
    assert result.exit_code == 0, result.output
    rows: list[dict] = json.loads(result.stdout)
    return rows[0]


def _vcf(tmp_path: Path, pos: int, alt: str) -> Path:
    records = [
        VcfRecord(p, r, a, ("1",))
        for p, r, a in variant_alleles(haplotype("rcrs", NODE))
        if not (p == ANCHOR and len(a) > 1)
    ]
    records.append(VcfRecord(pos, REF[pos - 1], alt, ("1",)))
    return write_vcf(tmp_path / "s.vcf", ["s"], sorted(records, key=lambda r: r.pos))


def _hsd(tmp_path: Path, insertion: str) -> Path:
    tokens = [t for t in hsd_tokens(haplotype("rcrs", NODE)) if t != f"{ANCHOR}.1A"]
    assert len(tokens) == len(hsd_tokens(haplotype("rcrs", NODE))) - 1
    path = tmp_path / "s.hsd"
    path.write_text("\t".join(["s", "1-16569", "?", *tokens, insertion]) + "\n")
    return path


def _assert_called_with_insertion_unknown(row: dict) -> None:
    assert row["haplogroup"] == NODE
    assert f"{ANCHOR}.1A" not in row["missing_mutations"]
    assert not any(".1" in m for m in row["extra_mutations"])


@pytest.mark.parametrize("alt", ["AN", "An", "ANN"])
def test_a_vcf_inserted_n_leaves_the_insertion_unknown(tmp_path: Path, alt: str) -> None:
    path = _vcf(tmp_path, ANCHOR, alt)
    profile = VCFAdapter(reference_path=REFERENCE).extract_profile(str(path))
    assert profile.has_insertion(ANCHOR, 1, "A") is None
    assert profile.called_allele(ANCHOR, REF) == "A"  # the anchor's own base is observed
    _assert_called_with_insertion_unknown(_classify(path))


def test_a_left_normalised_vcf_inserted_n_reaches_the_3_prime_anchor(tmp_path: Path) -> None:
    """REF A ALT AN at 2151, the 5' end of the AAAAAA run: as an A it would be stored at
    2156, so the insertion is unknown there too."""
    path = _vcf(tmp_path, 2151, "AN")
    profile = VCFAdapter(reference_path=REFERENCE).extract_profile(str(path))
    assert all(profile.has_insertion(a, 1, "A") is None for a in range(2151, ANCHOR + 1))
    assert profile.has_insertion(ANCHOR + 1, 1, "T") is False
    _assert_called_with_insertion_unknown(_classify(path))


@pytest.mark.parametrize("token", ["2156.1N", "2156.1n", "2156.1R", "2156.1r"])
def test_an_hsd_inserted_n_or_code_leaves_the_insertion_unknown(tmp_path: Path, token: str) -> None:
    path = _hsd(tmp_path, token)
    profile = HSDAdapter().extract_profile(str(path))
    assert profile.has_insertion(ANCHOR, 1, "A") is None
    assert profile.called_allele(ANCHOR, REF) == "A"
    assert "HSD_SKIPPED_POLYS" not in profile.input_warnings
    _assert_called_with_insertion_unknown(_classify(path))


def test_an_hsd_inserted_n_after_known_bases_leaves_the_insertion_unknown(
    tmp_path: Path,
) -> None:
    """315.1C 315.2N: one base known, the other not; nothing is said about the insertion."""
    path = tmp_path / "s.hsd"
    path.write_text("s\t1-16569\t?\t315.1C\t315.2N\n")
    profile = HSDAdapter().extract_profile(str(path))
    assert profile.inserted_bases(315) is None
    assert profile.called_allele(315, REF) == "C"


def test_a_fasta_inserted_n_leaves_the_insertion_unknown(tmp_path: Path) -> None:
    sequence = haplotype("rcrs", NODE).sequence()
    # rCRS 1-2156, then the inserted A: written N
    assert sequence[ANCHOR - 6 : ANCHOR + 2] == "AAAAAAAT"
    edited = sequence[:ANCHOR] + "N" + sequence[ANCHOR + 1 :]
    row = _classify(write_fasta(tmp_path / "s.fasta", [("s", edited)]))
    _assert_called_with_insertion_unknown(row)


@pytest.mark.parametrize(
    "anchor, bases, anchors",
    [
        (2156, "N", (2156, 2159)),  # 2157-2159 is TTT: N as T reaches 2159
        (2151, "N", (2151, 2156)),  # AAAAAA at 2151-2156; N as A reaches 2156
        (2151, "NN", (2151, 2156)),
        (315, "CN", (315, 315)),  # 316 is G: C does not move
        (310, "N", (310, 315)),  # CCCCC at 311-315
    ],
)
def test_insertion_anchors(anchor: int, bases: str, anchors: tuple[int, int]) -> None:
    span = insertion_anchors(anchor, bases, REF)
    assert (span[0], span[-1]) == anchors


@pytest.mark.parametrize("anchor, bases", [(2151, "A"), (310, "C"), (8280, "CC"), (16190, "T")])
def test_insertion_anchors_of_known_bases_end_where_they_are_stored(
    anchor: int, bases: str
) -> None:
    assert insertion_anchors(anchor, bases, REF)[-1] == right_align_insertion(anchor, bases, REF)[0]


# --- a known insertion where an unknown one may land (review-ff item 3) ---
#
# The rule: an anchor an unknown insertion may be stored at is unknown, whatever else the
# input inserts there and in whatever order. A known base there may be all the insertion
# or part of it; the input cannot say which.


@pytest.mark.parametrize("unknown_first", [True, False])
def test_a_profile_s_unknown_insertion_hides_a_known_one_in_either_order(
    unknown_first: bool,
) -> None:
    from evehap.core.profile import AlleleProfile

    profile = AlleleProfile("s", "VCF")
    profile.observes_insertions = True
    profile.assumes_full_coverage = True
    steps = [
        lambda: profile.add_unknown_insertion(310, "N"),
        lambda: profile.add_insertion(315, "C"),
    ]
    for step in steps if unknown_first else steps[::-1]:
        step()
    assert profile.inserted_bases(315) is None
    assert profile.inserted_bases(16) == ""  # an anchor no insertion reaches


def _vcf_records(tmp_path: Path, records: list[tuple[int, str, str]]) -> Path:
    rows = [VcfRecord(pos, ref, alt, ("1",)) for pos, ref, alt in records]
    return write_vcf(tmp_path / "s.vcf", ["s"], rows)


@pytest.mark.parametrize(
    "records",
    [
        [(310, "T", "TN"), (315, "C", "CC")],
        [(315, "C", "CC"), (310, "T", "TN")],
        [(315, "C", "CN"), (315, "C", "CC")],
        [(315, "C", "CC"), (315, "C", "CN")],
    ],
    ids=["N-at-310-first", "C-at-315-first", "two-records-N-first", "two-records-C-first"],
)
def test_a_vcf_known_insertion_where_an_n_may_land_is_unknown(
    tmp_path: Path, records: list[tuple[int, str, str]]
) -> None:
    path = _vcf_records(tmp_path, records)
    profile = VCFAdapter(reference_path=REFERENCE).extract_profile(str(path))
    assert profile.inserted_bases(315) is None


@pytest.mark.parametrize(
    "tokens",
    [["310.1N", "315.1C"], ["315.1C", "310.1N"], ["315.1C", "315.1N"], ["315.1N", "315.1C"]],
)
def test_an_hsd_known_insertion_where_an_n_may_land_is_unknown(
    tmp_path: Path, tokens: list[str]
) -> None:
    path = tmp_path / "s.hsd"
    path.write_text("\t".join(["s", "1-16569", "?", *tokens]) + "\n")
    assert HSDAdapter().extract_profile(str(path)).inserted_bases(315) is None


def test_a_known_insertion_no_unknown_one_reaches_stays_known(tmp_path: Path) -> None:
    path = tmp_path / "s.hsd"
    path.write_text("s\t1-16569\t?\t2156.1N\t315.1C\n")
    profile = HSDAdapter().extract_profile(str(path))
    assert profile.inserted_bases(315) == "C"
    assert profile.inserted_bases(2156) is None


@pytest.mark.parametrize("code", ["R", "y", "N"])
def test_a_fasta_inserted_code_leaves_the_insertion_unknown_and_the_anchor_observed(
    tmp_path: Path, code: str
) -> None:
    """Review-ff M3: an inserted code was only ever tested as N."""
    from evehap.adapters.fasta import FASTAAdapter

    sequence = haplotype("rcrs", NODE).sequence()
    edited = sequence[:ANCHOR] + code + sequence[ANCHOR + 1 :]
    profile = FASTAAdapter(reference_path=REFERENCE)._profile("s", edited)
    assert profile.has_insertion(ANCHOR, 1, "A") is None
    assert profile.called_allele(ANCHOR, REF) == "A"
    assert ANCHOR not in profile.unobserved_positions
    assert ANCHOR in profile.unknown_insertions
    _assert_called_with_insertion_unknown(
        _classify(write_fasta(tmp_path / "s.fasta", [("s", edited)]))
    )
