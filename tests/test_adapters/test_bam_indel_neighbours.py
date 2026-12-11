"""A private deletion just 5' of B's 8281-8289d leaves B's deletion read.

B's region is 8270-8293 (its 9-base repeat, beside 8270). A private deletion 5' of it
has a region that overlaps B's, abuts it, or ends a few positions short of it. Read
apart, a read carrying both has fewer than READ_ANCHOR aligned bases between them, so it
spans neither region and B's deletion goes unobserved; read as one, the joined region's
sequence aligns to rCRS as one long gap and a mismatch (8250-8268d with 8281-8289d as
8251-8278d with 8279C), and 8281-8289 read as rCRS. Either way the sample left the B
lineage. Such regions are read as one, and when wider than
MAX_REGION_WIDTH spelled with the indels the reads carry (``bam_indels._spelled``).
Reads are simulated as in ``test_bam_indel_width``.
"""

from __future__ import annotations

import json
from collections import Counter
from dataclasses import replace
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.bam_indel_regions import _agreed
from evehap.adapters.bam_indels import _applied, _spelled
from evehap.cli import main
from evehap.core.indels import right_align_deletion
from tests.test_adapters.test_bam_indel_width import B_DELETION, PLACEMENTS, _write
from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence

# Private deletions (first, last) by how their region meets B's (8270-8293)
NEIGHBOURS = {
    "overlapping, 46 wide": (8250, 8268),
    "overlapping, 37 wide": (8259, 8269),
    "abutting": (8258, 8268),
    "abutting, one run": (8263, 8265),
    "1 apart": (8266, 8266),
    "2 apart": (8262, 8265),
    "4 apart": (8262, 8264),
}


def _sample(first: int, last: int) -> Haplotype:
    hap = all_haplotypes("rcrs")["B4'5"]
    return replace(hap, deletions=tuple(sorted({*hap.deletions, *range(first, last + 1)})))


@pytest.mark.parametrize("placement", PLACEMENTS)
@pytest.mark.parametrize("neighbour", NEIGHBOURS)
def test_b_s_deletion_is_read_beside_a_private_deletion_5_of_it(
    tmp_path: Path, neighbour: str, placement: str
) -> None:
    first, last = NEIGHBOURS[neighbour]
    path = _write(tmp_path / "s.bam", _sample(first, last), 30, placement, slice(7900, 8700))
    profile = BAMAdapter().extract_profile(path)
    stored_first, stored_last = right_align_deletion(first, last, rcrs_sequence())
    deleted = {*B_DELETION, *range(stored_first, stored_last + 1)}
    shown = {p: profile.get_allele(p) for p in range(8240, 8300)}
    assert {p for p, allele in shown.items() if allele == "-"} == deleted, shown


@pytest.mark.parametrize("deletion", [(8250, 8268), (8258, 8268), (8266, 8268)])
def test_b4_5_with_a_private_deletion_5_of_b_s_stays_in_the_b_lineage(
    tmp_path: Path, deletion: tuple[int, int]
) -> None:
    """8266-8268d joins B's region at 29 wide, no wider than MAX_REGION_WIDTH: read as
    FASTA reads it (one gap, ``test_bam_fasta_agreement``) and put in the tree's
    notation by ``evehap.core.tree_spellings``."""
    path = _write(tmp_path / "s.bam", _sample(*deletion), 30, "left", slice(None))
    result = CliRunner().invoke(main, ["classify", path, "--output-format", "json", "-q"])
    assert result.exit_code == 0, result.output
    assert json.loads(result.stdout)[0]["haplogroup"].startswith("B")


# A region wider than MAX_REGION_WIDTH, from 8270: B's 8281-8289d spells sequences in it
LOW = 8270
REGION = rcrs_sequence()[LOW - 1 : LOW + 34]
B_EVENT = ("-", 8289, "CCCCCTCTA")


def _with(events: list) -> str:
    applied = _applied(REGION, LOW, events)
    assert applied is not None
    return applied[1]


def test_a_joined_region_is_spelled_with_the_fewest_indels_the_reads_carry() -> None:
    """Deleting the C at 8297 and inserting a C after 8296 gives the same sequence: the
    reads' B deletion alone spells it, as an aligner would score it."""
    events = [B_EVENT, ("-", 8297, "C"), ("+", 8296, "C")]
    applied = _applied(REGION, LOW, [B_EVENT])
    assert applied is not None
    assert _spelled(REGION, LOW, _with([B_EVENT]), events) == applied[0]


def test_a_joined_region_is_not_spelled_with_more_mismatches_than_the_cap() -> None:
    major = "GTAA" + _with([B_EVENT])[4:]
    assert _spelled(REGION, LOW, major, [B_EVENT]) is None


def test_a_joined_region_is_not_spelled_with_deletions_that_meet() -> None:
    """8281-8285d and 8283-8289d together delete what B's deletion does, but no
    molecule deletes a position twice."""
    events = [("-", 8285, "CCCCC"), ("-", 8289, "CCCTCTA")]
    assert _spelled(REGION, LOW, _with([B_EVENT]), events) is None


def test_a_joined_region_is_not_spelled_with_an_indel_outside_it() -> None:
    """8268-8272d starts before the region: its part inside would explain a sequence
    without the region's first three bases, though the region holds no such indel."""
    assert _spelled(REGION, LOW, REGION[3:], [("-", 8272, "AGCAC")]) is None


@pytest.mark.parametrize(("far", "agreed"), [(1, 7), (2, 8), (3, 9), (4, 9)])
def test_an_indel_s_region_edge_is_the_furthest_enough_of_its_reads_reach(
    far: int, agreed: int
) -> None:
    """Of 20 reads, ``far`` reach 9, one reaches 8 and the rest (the first among them)
    7: the furthest edge at least 3 reach (MIN_INDEL_SHARE of 20)."""
    event = ("-", 100, "A")
    edges = Counter({(event, 9): far, (event, 8): 1})
    assert _agreed(edges, Counter({event: 20}), lambda _: 7) == {event: agreed}
