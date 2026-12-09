"""The BAM adapter records how far a called base sits from its read's nearer end (TASKS.md A1).

The back-off discounts a damage-like change seen on one read only near a read end, where
deamination happens; the distance comes from the reads, so the adapter records it per site:
the fewest bases between the called base and a read end, among the reads that show it.
"""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.core.damage import DamageFilter
from evehap.core.roots import rcrs_sequence

FIXTURE = Path(__file__).parent.parent / "fixtures" / "ERR1341839.chrM.bam"
#: 1-based site; rCRS has C there, so neither A nor C is masked by the damage filter
SITE = 2000
READ_LENGTH = 30


def _write(path: Path, starts_and_bases) -> Path:
    """Forward reads of READ_LENGTH rCRS bases, each starting at a 0-based position and
    showing the given base at SITE."""
    rcrs = rcrs_sequence()
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chrM", "LN": len(rcrs)}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, (start, base) in enumerate(sorted(starts_and_bases)):
            seq = list(rcrs[start : start + READ_LENGTH])
            seq[SITE - 1 - start] = base
            read = pysam.AlignedSegment()
            read.query_name = f"r{i}"
            read.query_sequence = "".join(seq)
            read.flag = 0
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = 60
            read.cigartuples = [(0, READ_LENGTH)]
            read.query_qualities = pysam.qualitystring_to_array("I" * READ_LENGTH)
            out.write(read)
    pysam.index(str(path))
    return path


def test_the_distance_is_the_nearest_read_end_among_reads_showing_the_called_base(tmp_path):
    other = "A"
    # SITE is 12 bases from the first read's left end, 8 from the second's right end
    # (READ_LENGTH 30: index 21 of 0-29), and 2 from the third's left end, which shows
    # another base and is outvoted
    reads = [
        (SITE - 1 - 12, other),
        (SITE - 1 - 21, other),
        (SITE - 1 - 2, rcrs_sequence()[SITE - 1]),
    ]
    path = _write(tmp_path / "s.bam", reads)
    adapter = BAMAdapter(min_major_fraction=0.6)
    obs = adapter.extract_profile(str(path), damage_filter=DamageFilter()).get_observation(SITE)
    assert obs is not None
    assert obs.major_allele == other
    assert obs.read_end_distance == 8


def test_without_the_read_loop_no_distance_is_recorded(tmp_path):
    path = _write(tmp_path / "s.bam", [(SITE - 1 - 12, "A")])
    obs = BAMAdapter().extract_profile(str(path)).get_observation(SITE)
    assert obs is not None
    assert obs.read_end_distance is None


def test_soft_clipped_bases_count_towards_the_distance(tmp_path):
    """Owner decision (TASKS.md A29): a soft clip is part of the molecule, so a base 2 into
    the alignment of a 10S30M read is 12 bases from the read's left end, not 2 (and 27
    from its right end)."""
    clip, aligned, into = 10, 30, 2
    start = SITE - 1 - into
    rcrs = rcrs_sequence()
    seq = list("A" * clip + rcrs[start : start + aligned])
    seq[clip + into] = "A"
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chrM", "LN": len(rcrs)}]}
    path = tmp_path / "clipped.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        read = pysam.AlignedSegment()
        read.query_name = "clipped"
        read.query_sequence = "".join(seq)
        read.flag = 0
        read.reference_id = 0
        read.reference_start = start
        read.mapping_quality = 60
        read.cigartuples = [(4, clip), (0, aligned)]
        read.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        out.write(read)
    pysam.index(str(path))
    profile = BAMAdapter().extract_profile(str(path), damage_filter=DamageFilter())
    obs = profile.get_observation(SITE)
    assert obs is not None
    assert obs.major_allele == "A"
    assert obs.read_end_distance == 12


@pytest.mark.skipif(not FIXTURE.exists(), reason="no fixture")
def test_err1341839_4104a_is_in_its_read_interior():
    """The one read that shows 4104A at Q20 or more has it 42 bases from its left end and
    43 from its right (86 bases; a second read, at Q13, is dropped)."""
    profile = BAMAdapter().extract_profile(str(FIXTURE), damage_filter=DamageFilter())
    obs = profile.get_observation(4104)
    assert obs is not None
    assert obs.major_allele == "A"
    assert obs.depth == 1
    assert obs.read_end_distance == 42
