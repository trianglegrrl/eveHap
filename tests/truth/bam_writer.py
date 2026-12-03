"""Write a coordinate-sorted, indexed BAM of error-free reads tiled over a truth haplotype."""

from __future__ import annotations

import random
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


def _header(contig: str = CONTIG) -> dict:
    return {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": RCRS_LENGTH}]}


def _write_read(
    out: pysam.AlignmentFile, k: int, window: Sequence[Column], reverse: bool, md: bool = True
) -> None:
    cigar, md_tag, seq = _cigar_and_md(window)
    read = pysam.AlignedSegment(out.header)
    read.query_name = f"r{k}"
    read.query_sequence = seq
    read.flag = 16 if reverse else 0
    read.reference_id = 0
    read.reference_start = window[0][0] - 1
    read.mapping_quality = 60
    read.cigartuples = cigar
    read.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    if md:
        read.set_tag("MD", md_tag)
    out.write(read)


def write_bam(path: Path, hap: Haplotype, depth: int = 10, read_length: int = 100) -> Path:
    """Reads of ``read_length`` every ``read_length // depth`` columns, alternating strands.

    The file stem is the sample id eveHap reports for a BAM.
    """
    columns = alignment_columns(hap)
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, start in enumerate(_starts(len(columns), read_length, depth)):
            _write_read(out, k, _trim(columns[start : start + read_length]), bool(k % 2))
    pysam.index(str(path))
    return Path(path)


# A typical double-stranded ancient library: C>T at the first read bases, decaying inward
# (Briggs et al. 2007, PNAS 104:14616; mapDamage profiles), and G>A mirrored at the 3' end.
TERMINAL_DAMAGE = (0.30, 0.15, 0.08, 0.04, 0.02)


def deaminate(window: Sequence[Column], rates: Sequence[float], rng: random.Random) -> list[Column]:
    """Deaminate a read's bases, in reference orientation, as a double-stranded library does.

    A read's 5' end shows C>T and its 3' end G>A. In a BAM a reverse read is stored
    reverse-complemented, so its 5' C>T is a G>A at the right end of the alignment and its
    3' G>A a C>T at the left end: on both strands, C>T sits at the alignment's left end
    and G>A at its right end, ``rates[i]`` at the i-th base from that end.
    """
    based = [i for i, (_, base) in enumerate(window) if base is not None]
    out = list(window)
    for depth_in, idx in enumerate(based[: len(rates)]):
        pos, base = out[idx]
        if base == "C" and rng.random() < rates[depth_in]:
            out[idx] = (pos, "T")
    for depth_in, idx in enumerate(reversed(based[-len(rates) :] if rates else [])):
        pos, base = out[idx]
        if base == "G" and rng.random() < rates[depth_in]:
            out[idx] = (pos, "A")
    return out


def add_errors(window: Sequence[Column], rate: float, rng: random.Random) -> list[Column]:
    """Substitute each read base with a random other base at ``rate`` (sequencing error)."""
    out = list(window)
    for idx, (pos, base) in enumerate(out):
        if base is not None and base in "ACGT" and rate and rng.random() < rate:
            out[idx] = (pos, rng.choice([b for b in "ACGT" if b != base]))
    return out


def write_damaged_bam(
    path: Path,
    hap: Haplotype,
    depth: float = 5.0,
    read_length: int = 50,
    rates: Sequence[float] = TERMINAL_DAMAGE,
    seed: int = 0,
    reverse_fraction: float = 0.5,
    md: bool = True,
    contig: str = CONTIG,
    error_rate: float = 0.0,
) -> Path:
    """An ancient-DNA-like BAM: reads at random starts (mean ``depth``), a
    ``reverse_fraction`` of them reverse, terminal deamination at ``rates`` (``()`` for
    none); ``md=False`` leaves out MD tags; ``error_rate`` substitutes each read base with
    a random other base at that rate. Seeded, so it is reproducible."""
    rng = random.Random(seed)
    columns = alignment_columns(hap)
    n_reads = max(1, round(depth * RCRS_LENGTH / read_length))
    starts = sorted(rng.randrange(len(columns) - read_length + 1) for _ in range(n_reads))
    with pysam.AlignmentFile(str(path), "wb", header=_header(contig)) as out:
        for k, start in enumerate(starts):
            window = _trim(columns[start : start + read_length])
            if window:
                damaged = add_errors(deaminate(window, rates, rng), error_rate, rng)
                _write_read(out, k, damaged, rng.random() < reverse_fraction, md)
    pysam.index(str(path))
    return Path(path)
