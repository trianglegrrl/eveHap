"""BAM and CRAM inputs, and the damage command: the errors they cause (TASKS.md M7)."""

from __future__ import annotations

import shutil
from pathlib import Path

import pysam

from tests.error_triggers.base import BAM, FIXTURES, Trigger, _classify, _write


def _bam_no_index(tmp: Path) -> list[str]:
    copy = tmp / "reads.bam"
    shutil.copy(BAM, copy)
    return _classify(str(copy))


def _bam_not_bam(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "reads.bam", "not a bam\n"))


def _bam_truncated(tmp: Path) -> list[str]:
    copy = tmp / "reads.bam"
    copy.write_bytes(BAM.read_bytes()[:-28])
    shutil.copy(str(BAM) + ".bai", str(copy) + ".bai")
    return _classify(str(copy))


def _one_read_bam(tmp: Path, contig: str, length: int) -> str:
    """An indexed BAM of one read on ``contig`` of ``length`` bases."""
    path = tmp / "reads.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": length}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        read = pysam.AlignedSegment(bam.header)
        read.query_name, read.query_sequence, read.flag = "r1", "ACGT", 0
        read.reference_id, read.reference_start, read.mapping_quality = 0, 10, 60
        read.cigarstring, read.query_qualities = "4M", pysam.qualitystring_to_array("IIII")
        bam.write(read)
    pysam.index(str(path))
    return str(path)


def _bam_no_mtdna(tmp: Path) -> list[str]:
    return _classify(_one_read_bam(tmp, "chr1", 1000))


def _bam_contig_length(tmp: Path) -> list[str]:
    return _classify(_one_read_bam(tmp, "chrM", 16571))


def _damage_no_mtdna(tmp: Path) -> list[str]:
    return ["damage", _one_read_bam(tmp, "chr1", 1000)]


def _bam_stale_index(tmp: Path) -> list[str]:
    copy = tmp / "reads.bam"
    shutil.copy(BAM, copy)
    shutil.copy(FIXTURES / "ERR1341819.chrM.bam.bai", str(copy) + ".bai")
    return _classify(str(copy))


def _bam_garbled_index(tmp: Path) -> list[str]:
    copy = tmp / "reads.bam"
    shutil.copy(BAM, copy)
    Path(str(copy) + ".bai").write_bytes(b"not an index")
    return _classify(str(copy))


def _damage_not_bam(tmp: Path) -> list[str]:
    return ["damage", _write(tmp / "reads.bam", "not a bam\n")]


BAM_TRIGGERS = [
    Trigger(
        "bam-no-index",
        _bam_no_index,
        1,
        "reads.bam",
        None,
        "has no index",
        "; index it with",
        sites=("adapters/bam.py:_count_coverage", "cli.py:_write_results"),
    ),
    Trigger(
        "bam-garbled-index",
        _bam_garbled_index,
        1,
        "reads.bam",
        None,
        "its index cannot be read",
        "make the index again with samtools index",
        sites=("adapters/bam.py:_count_coverage", "cli.py:_write_results"),
    ),
    Trigger(
        "bam-stale-index",
        _bam_stale_index,
        1,
        "reads.bam",
        None,
        "damaged or cut short after",
        "make the index again with samtools index",
        sites=(
            "adapters/bam.py:_count_coverage",
            "adapters/alignments.py:_bam_read_errors",
            "cli.py:_write_results",
        ),
    ),
    Trigger(
        "bam-contig-length",
        _bam_contig_length,
        1,
        "reads.bam",
        None,
        "is 16571 bp, not 16569",
        "Realign to rCRS",
        sites=("adapters/alignments.py:check_rcrs_contig", "cli.py:_write_results"),
    ),
    Trigger(
        "damage-no-mtdna",
        _damage_no_mtdna,
        1,
        "reads.bam",
        None,
        "no mtDNA contig",
        "align the reads to rCRS",
        sites=("core/damage.py:count_reads", "cli.py:damage"),
    ),
    Trigger(
        "bam-no-mtdna",
        _bam_no_mtdna,
        1,
        "reads.bam",
        None,
        "no mtDNA contig",
        "align the reads to rCRS",
        sites=("adapters/bam.py:BAMAdapter.extract_profile", "cli.py:_write_results"),
    ),
    Trigger(
        "bam-not-bam",
        _bam_not_bam,
        1,
        "reads.bam",
        None,
        "not a BAM or CRAM alignment file",
        "give a BAM or CRAM file",
        sites=("adapters/alignments.py:_probe", "cli.py:_write_results"),
    ),
    Trigger(
        "bam-truncated",
        _bam_truncated,
        1,
        "reads.bam",
        None,
        "no end-of-file marker",
        "; copy or make the file again",
        sites=("adapters/alignments.py:_probe", "cli.py:_write_results"),
    ),
    Trigger(
        "damage-not-bam",
        _damage_not_bam,
        1,
        "reads.bam",
        None,
        "not a BAM or CRAM alignment file",
        "give a BAM or CRAM file",
        sites=("adapters/alignments.py:_probe", "cli.py:damage"),
    ),
]
