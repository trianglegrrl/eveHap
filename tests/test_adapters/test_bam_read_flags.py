"""Duplicate and QC-fail reads are not votes in the BAM consensus (TASKS.md A28).

A PCR or optical duplicate is a copy of a molecule already counted, and a QC-fail read
failed the sequencer's or a pipeline's checks; the damage estimate already skipped both.
The consensus counted them as independent reads, so nine duplicates of one molecule
outvoted a distinct one. Both read paths (the fast ``count_coverage`` path and the
read loop used with the damage filter) skip them, so depth, heteroplasmy and
``read_end_distance`` all come from the same reads.
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional, Sequence, Tuple

import pysam
import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.core.damage import DamageFilter
from evehap.core.roots import rcrs_sequence

# 1-based site (rCRS C); neither A nor C is masked by the damage filter on a forward read
SITE = 2000
READ_LENGTH = 30
# The middle of the read: far from both ends
MIDDLE = READ_LENGTH // 2
DUPLICATE = 0x400
QC_FAIL = 0x200

# A read: (index of SITE in the read, base shown there, SAM flag)
Read = Tuple[int, str, int]


def _bam(path: Path, reads: Sequence[Read]) -> str:
    """Forward READ_LENGTH-bp rCRS reads, each showing its base at SITE."""
    rcrs = rcrs_sequence()
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrM", "LN": len(rcrs)}]}
    placed = sorted((SITE - 1 - offset, base, flag) for offset, base, flag in reads)
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, (start, base, flag) in enumerate(placed):
            seq = list(rcrs[start : start + READ_LENGTH])
            seq[SITE - 1 - start] = base
            read = pysam.AlignedSegment(out.header)
            read.query_name, read.query_sequence = f"r{k}", "".join(seq)
            read.flag, read.reference_id, read.reference_start = flag, 0, start
            read.mapping_quality, read.cigartuples = 60, [(0, READ_LENGTH)]
            read.query_qualities = pysam.qualitystring_to_array("I" * READ_LENGTH)
            out.write(read)
    pysam.index(str(path))
    return str(path)


def _profile(bam: str, damage_filter: Optional[DamageFilter]):
    return BAMAdapter().extract_profile(bam, damage_filter=damage_filter)


PATHS = pytest.mark.parametrize(
    "damage_filter", [None, DamageFilter()], ids=["count_coverage", "read loop"]
)
FLAGS = pytest.mark.parametrize("flag", [DUPLICATE, QC_FAIL], ids=["duplicate", "qcfail"])


@PATHS
@FLAGS
def test_flagged_reads_do_not_outvote_a_primary_read(
    tmp_path: Path, flag: int, damage_filter: Optional[DamageFilter]
) -> None:
    """One primary G and nine flagged A reads: called A at depth 10 before; now G at 1."""
    reads = [(MIDDLE, "G", 0)] + [(MIDDLE, "A", flag)] * 9
    obs = _profile(_bam(tmp_path / "s.bam", reads), damage_filter).get_observation(SITE)
    assert obs is not None and obs.major_allele == "G"
    assert obs.depth == 1


@PATHS
@FLAGS
def test_flagged_reads_do_not_make_a_site_heteroplasmic(
    tmp_path: Path, flag: int, damage_filter: Optional[DamageFilter]
) -> None:
    """Five primary G and five flagged A: a 1:1 tie before; now G, not mixed."""
    reads = [(MIDDLE, "G", 0)] * 5 + [(MIDDLE, "A", flag)] * 5
    profile = _profile(_bam(tmp_path / "s.bam", reads), damage_filter)
    assert SITE not in profile.heteroplasmic_sites
    assert profile.get_allele(SITE) == "G"
    assert profile.get_observation(SITE).depth == 5


@FLAGS
def test_flagged_reads_do_not_set_the_read_end_distance(tmp_path: Path, flag: int) -> None:
    """A flagged read with the called base at its first position does not make the
    site look like a read-end call."""
    reads = [(MIDDLE, "G", 0), (0, "G", flag)]
    profile = _profile(_bam(tmp_path / "s.bam", reads), DamageFilter())
    assert profile.get_observation(SITE).read_end_distance == min(
        MIDDLE, READ_LENGTH - 1 - MIDDLE
    )


def test_a_site_with_only_flagged_reads_is_uncovered(tmp_path: Path) -> None:
    reads = [(MIDDLE, "A", DUPLICATE), (MIDDLE, "A", QC_FAIL)]
    profile = _profile(_bam(tmp_path / "s.bam", reads), None)
    assert SITE not in profile.covered_positions
