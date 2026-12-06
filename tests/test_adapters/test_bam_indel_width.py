"""Indel regions too wide to read are never handed to the pileup as reference.

A region around an indel is read again from the reads spanning it
(``evehap.adapters.bam_indels``), and none is read wider than ``MAX_REGION_WIDTH``. The
pileup cannot read a deletion in a repeat: reads placing it at one end of the repeat
show the repeat's other copy as rCRS's bases. B's 8281-8289d (CCCCCTCTA, repeated at
8272-8280) read by the pileup is rCRS at 8281-8289, and the sample leaves the B lineage.
Overlapping regions cannot be read apart, so they are read as one up to
``JOINED_REGION_WIDTH``; where a region is still too wide to read, the positions its
indels' placements disagree about are left unobserved.

Reads are simulated: the sample's alignment to rCRS with each indel where the tree
writes it (right), where BWA writes it (left), or one read in two each way (mixed).
"""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.adapters.bam import BAMAdapter
from evehap.cli import main
from tests.test_adapters.test_bam_indels import _manual
from tests.truth.bam_writer import (
    _header,
    _starts,
    _trim,
    _write_read,
    alignment_columns,
    left_aligned_columns,
)
from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence

# B4'5 with a private 8-base deletion just 3' of B's 8281-8289d: the two regions overlap
# and together are wider than MAX_REGION_WIDTH
B_DELETION = tuple(range(8281, 8290))
PRIVATE_DELETION = tuple(range(8296, 8304))
READ_LENGTH = 100
PLACEMENTS = ("left", "right", "mixed")


def _sample() -> Haplotype:
    hap = all_haplotypes("rcrs")["B4'5"]
    assert set(B_DELETION) <= set(hap.deletions)
    return replace(hap, deletions=tuple(sorted({*hap.deletions, *PRIVATE_DELETION})))


def _write(path: Path, hap: Haplotype, depth: int, placement: str, span: slice) -> str:
    """Reads tiled at ``depth`` over the columns in ``span``, each indel placed as
    ``placement`` says."""
    tree = alignment_columns(hap)
    left = left_aligned_columns(tree)
    assert len(tree) == len(left)
    tree, left = tree[span], left[span]
    windows = []
    for k, start in enumerate(_starts(len(tree), READ_LENGTH, depth)):
        use_left = placement == "left" or (placement == "mixed" and k % 2 == 0)
        windows.append(_trim((left if use_left else tree)[start : start + READ_LENGTH]))
    windows.sort(key=lambda window: window[0][0] or 0)
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, window in enumerate(windows):
            _write_read(out, k, window, bool(k % 2))
    pysam.index(str(path))
    return str(path)


@pytest.mark.parametrize("placement", PLACEMENTS)
@pytest.mark.parametrize("depth", [30, 300])
def test_a_deletion_in_a_region_too_wide_to_read_is_not_read_as_reference(
    tmp_path: Path, depth: int, placement: str
) -> None:
    path = _write(tmp_path / "s.bam", _sample(), depth, placement, slice(7900, 8700))
    profile = BAMAdapter().extract_profile(path)
    as_reference = [
        p
        for p in (*B_DELETION, *PRIVATE_DELETION)
        if p in profile.observations and profile.observations[p].major_allele != "-"
    ]
    assert as_reference == []


@pytest.mark.parametrize("placement", PLACEMENTS)
def test_b4_5_with_a_private_deletion_beside_b_s_stays_in_the_b_lineage(
    tmp_path: Path, placement: str
) -> None:
    path = _write(tmp_path / "s.bam", _sample(), 30, placement, slice(None))
    result = CliRunner().invoke(main, ["classify", path, "--output-format", "json", "-q"])
    assert result.exit_code == 0, result.output
    row = json.loads(result.stdout)[0]
    assert row["haplogroup"].startswith("B"), row["haplogroup"]


# The 4977-bp common deletion, 8470-13446, flanked by the 13-base repeat ACCTCCCTCACCA
# (8470-8482, 13447-13459): it may be written anywhere across 8470-13459, and every
# placement deletes 8483-13446
COMMON_DELETION = (8470, 13446)
FRINGE = (*range(8470, 8483), *range(13447, 13460))


def test_a_long_deletion_leaves_only_its_placements_disagreement_unobserved(
    tmp_path: Path,
) -> None:
    """Half the molecules carry the common deletion. Its region is far too wide to read,
    so the pileup reads it: where every placement deletes, the other molecules' bases
    are the sample's; across the repeat, the reads placing the deletion at its 5' end
    show the 3' copy as rCRS, so those positions are unobserved."""
    reference = rcrs_sequence()
    first, last = COMMON_DELETION
    plain = [(s, [(0, 150)], reference[s : s + 150]) for s in range(8300, 13600, 15)]
    deleting = [
        (s, [(0, first - 1 - s), (2, last - first + 1), (0, 60)], reference[s : first - 1])
        for s in range(first - 61, first - 51)
    ]
    deleting = [(s, cigar, bases + reference[last : last + 60]) for s, cigar, bases in deleting]
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "s.bam", plain + deleting))
    assert [p for p in FRINGE if p in profile.covered_positions] == []
    for position in (8400, 8483, 10398, 13446, 13500):
        assert profile.get_allele(position) == reference[position - 1]
