"""Write a coordinate-sorted, indexed BAM of error-free reads tiled over a truth haplotype."""

from __future__ import annotations

from pathlib import Path
from typing import Optional, Sequence, Tuple

import pysam

from tests.truth.haplotype import Haplotype, rcrs_sequence
from tests.truth.writers import CONTIG, RCRS_LENGTH

# A column of the sample-to-rCRS alignment: (rCRS position or None, sample base or None).
Column = Tuple[Optional[int], Optional[str]]
_OP_MATCH, _OP_INS, _OP_DEL = 0, 1, 2


def alignment_columns(hap: Haplotype) -> tuple[Column, ...]:
    """The haplotype as alignment columns against rCRS (3107 ``N`` stays an ``N`` base)."""
    ref = rcrs_sequence()
    subs, dels, ins = dict(hap.substitutions), frozenset(hap.deletions), dict(hap.insertions)
    columns: list[Column] = []
    for pos in range(1, len(ref) + 1):
        columns.append((pos, None) if pos in dels else (pos, subs.get(pos, ref[pos - 1])))
        columns.extend((None, base) for base in ins.get(pos, ""))
    return tuple(columns)


def _trim(window: Sequence[Column]) -> Sequence[Column]:
    """Drop leading and trailing columns that are not aligned bases (a read starts on a match)."""
    start, end = 0, len(window)
    while start < end and (window[start][0] is None or window[start][1] is None):
        start += 1
    while end > start and (window[end - 1][0] is None or window[end - 1][1] is None):
        end -= 1
    return window[start:end]


def _cigar_and_md(window: Sequence[Column]) -> tuple[list[tuple[int, int]], str, str]:
    """CIGAR, MD tag and read sequence for a trimmed window."""
    ref = rcrs_sequence()
    cigar: list[tuple[int, int]] = []
    md: list[str] = []
    run, bases = 0, []
    for pos, base in window:
        op = _OP_INS if pos is None else _OP_DEL if base is None else _OP_MATCH
        if cigar and cigar[-1][0] == op:
            cigar[-1] = (op, cigar[-1][1] + 1)
        else:
            if op == _OP_DEL:
                md.extend([str(run), "^"])
                run = 0
            cigar.append((op, 1))
        if op == _OP_DEL:
            md.append(ref[pos - 1])
        elif op == _OP_MATCH and base == ref[pos - 1]:
            run += 1
        elif op == _OP_MATCH:
            md.extend([str(run), ref[pos - 1]])
            run = 0
        if base is not None:
            bases.append(base)
    md.append(str(run))
    return cigar, "".join(md), "".join(bases)


def _starts(n_columns: int, read_length: int, depth: int) -> tuple[int, ...]:
    step = max(1, read_length // depth)
    starts = list(range(0, n_columns - read_length + 1, step))
    if starts[-1] != n_columns - read_length:
        starts.append(n_columns - read_length)
    return tuple(starts)


def write_bam(path: Path, hap: Haplotype, depth: int = 10, read_length: int = 100) -> Path:
    """Reads of ``read_length`` every ``read_length // depth`` columns, alternating strands.

    The file stem is the sample id eveHap reports for a BAM.
    """
    columns = alignment_columns(hap)
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": CONTIG, "LN": RCRS_LENGTH}],
    }
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, start in enumerate(_starts(len(columns), read_length, depth)):
            window = _trim(columns[start : start + read_length])
            cigar, md, seq = _cigar_and_md(window)
            read = pysam.AlignedSegment(out.header)
            read.query_name = f"r{k}"
            read.query_sequence = seq
            read.flag = 16 if k % 2 else 0
            read.reference_id = 0
            read.reference_start = window[0][0] - 1
            read.mapping_quality = 60
            read.cigartuples = cigar
            read.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            read.set_tag("MD", md)
            out.write(read)
    pysam.index(str(path))
    return Path(path)
