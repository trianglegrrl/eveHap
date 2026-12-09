"""The damage estimate and the library fit count a base only at the BAM adapter's base
quality (TASKS.md A27).

Every read once counted, whatever its quality: reads whose end bases were a Q2 ``T`` at a
reference C read as 100% C>T, verdict ancient, while the adapter drops those bases.
"""

from __future__ import annotations

from pathlib import Path

import pysam

from evehap.adapters.alignments import MIN_BASE_QUALITY
from evehap.adapters.bam import BAMAdapter
from evehap.core.damage import DamageFilter
from evehap.core.library import DOUBLE_STRANDED
from evehap.core.library_fit import fit_library
from evehap.core.roots import rcrs_sequence

READ_LENGTH = 50
#: Reads whose end bases are damaged but below MIN_BASE_QUALITY, and clean Q40 reads
LOW_QUALITY_READS = CLEAN_READS = 300


def _write(path: Path) -> str:
    """Forward reads of rCRS, each starting at a C and ending at a G. The first
    LOW_QUALITY_READS show T and A there at quality 2; the rest show C and G at Q40."""
    rcrs = rcrs_sequence()
    starts = [
        s
        for s in range(len(rcrs) - READ_LENGTH)
        if rcrs[s] == "C" and rcrs[s + READ_LENGTH - 1] == "G"
    ][: LOW_QUALITY_READS + CLEAN_READS]
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrM", "LN": len(rcrs)}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, start in enumerate(starts):
            seq = list(rcrs[start : start + READ_LENGTH])
            quals = [40] * READ_LENGTH
            if k % 2 == 0:  # interleaved, so sampling keeps both kinds
                seq[0], seq[-1] = "T", "A"
                quals[0] = quals[-1] = 2
            read = pysam.AlignedSegment(out.header)
            read.query_name = f"r{k}"
            read.query_sequence = "".join(seq)
            read.flag = 0
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = 60
            read.cigartuples = [(0, READ_LENGTH)]
            read.query_qualities = pysam.qualitystring_to_array("".join(chr(q + 33) for q in quals))
            out.write(read)
    pysam.index(str(path))
    return str(path)


def test_the_estimate_skips_bases_below_the_adapter_s_quality(tmp_path):
    bam = _write(tmp_path / "lowq.bam")
    stats = DamageFilter().estimate_damage(bam)
    first, last = stats.ct_by_position[0], stats.ga_by_position[0]
    assert first.changed == 0
    assert last.changed == 0
    assert first.total == last.total == CLEAN_READS


def test_the_library_fit_skips_them_too(tmp_path):
    bam = _write(tmp_path / "lowq.bam")
    signal = fit_library(bam).signal(DOUBLE_STRANDED)
    assert signal.terminal.changed == 0
    assert signal.terminal.total == CLEAN_READS


def test_the_adapter_and_the_estimate_share_one_threshold():
    assert BAMAdapter().min_base_quality == MIN_BASE_QUALITY == 20
