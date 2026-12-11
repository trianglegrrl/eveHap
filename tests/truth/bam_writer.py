"""Write a coordinate-sorted, indexed BAM of error-free reads tiled over a truth haplotype."""

from __future__ import annotations

import random
from collections.abc import Sequence
from pathlib import Path

import pysam

from tests.truth.haplotype import Haplotype, rcrs_sequence
from tests.truth.writers import CONTIG, RCRS_LENGTH

# A column of the sample-to-rCRS alignment: (rCRS position or None, sample base or None).
Column = tuple[int | None, str | None]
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


def _is_match(column: Column) -> bool:
    return column[0] is not None and column[1] is not None


def _shifted_left(columns: Sequence[Column], i: int, j: int) -> list[Column] | None:
    """Columns ``i - 1 .. j - 1`` with the gap block ``i .. j - 1`` moved one column left,
    if an aligner would: it gives fewer mismatches, or as many and the same alignment score
    with the reference bases equal (a plain left shift in a repeat). None otherwise."""
    ref = rcrs_sequence()
    anchor_pos, base = columns[i - 1]
    assert anchor_pos is not None and base is not None
    before = base != ref[anchor_pos - 1]
    if columns[i][0] is None:  # insertion block: its last base takes the anchor's column
        inserted = [str(b) for _, b in columns[i:j]]
        after = inserted[-1] != ref[anchor_pos - 1]
        if after > before or (after == before and inserted[-1] != base):
            return None
        return [(None, base), *((None, b) for b in inserted[:-1]), (anchor_pos, inserted[-1])]
    last = columns[j - 1][0]
    assert last is not None
    after = base != ref[last - 1]
    if after > before or (after == before and ref[anchor_pos - 1] != ref[last - 1]):
        return None
    return [(p, None) for p in range(anchor_pos, last)] + [(last, base)]


def left_aligned_columns(columns: Sequence[Column]) -> tuple[Column, ...]:
    """The alignment with each insertion and deletion moved 5' as far as an aligner such
    as BWA moves it (it writes an indel in a repeat at its left end): across a repeat,
    and across a substitution the move turns into a match (T2f's 8270T + 8281-8289d is
    written 8270-8278d). An indel never moves past another or before position 2."""
    out = list(columns)
    i = 1
    while i < len(out):
        if _is_match(out[i]) or not _is_match(out[i - 1]) or i < 2:
            i += 1
            continue
        insertion = out[i][0] is None
        j = i
        while j < len(out) and not _is_match(out[j]) and (out[j][0] is None) == insertion:
            j += 1
        shifted = _shifted_left(out, i, j)
        if shifted is None:
            i = j
            continue
        out[i - 1 : j] = shifted
        i -= 1
    return tuple(out)


def _trim(window: Sequence[Column]) -> Sequence[Column]:
    """Drop leading and trailing columns that are not aligned bases (a read starts on a match)."""
    start, end = 0, len(window)
    while start < end and (window[start][0] is None or window[start][1] is None):
        start += 1
    while end > start and (window[end - 1][0] is None or window[end - 1][1] is None):
        end -= 1
    return window[start:end]


def window_start(window: Sequence[Column]) -> int:
    """The first reference position of a trimmed window, which starts on a match."""
    position = window[0][0]
    assert position is not None, window[0]
    return position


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
        ref_base = "" if pos is None else ref[pos - 1]
        if op == _OP_DEL:
            md.append(ref_base)
        elif op == _OP_MATCH and base == ref_base:
            run += 1
        elif op == _OP_MATCH:
            md.extend([str(run), ref_base])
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
    read.reference_start = window_start(window) - 1
    read.mapping_quality = 60
    read.cigartuples = cigar
    read.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    if md:
        read.set_tag("MD", md_tag)
    out.write(read)


def write_bam(
    path: Path, hap: Haplotype, depth: int = 10, read_length: int = 100, left_align: bool = False
) -> Path:
    """Reads of ``read_length`` every ``read_length // depth`` columns, alternating strands.

    The file stem is the sample id eveHap reports for a BAM. Indels are where the tree
    writes them, or with ``left_align`` where an aligner writes them (``left_aligned_columns``).
    """
    columns = alignment_columns(hap)
    if left_align:
        columns = left_aligned_columns(columns)
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, start in enumerate(_starts(len(columns), read_length, depth)):
            _write_read(out, k, _trim(columns[start : start + read_length]), bool(k % 2))
    pysam.index(str(path))
    return Path(path)


# A typical double-stranded ancient library: C>T at a molecule's first bases, decaying inward
# (Briggs et al. 2007, PNAS 104:14616; mapDamage profiles), and G>A mirrored at its 3' end.
# A single-stranded library shows the same C>T rates at both ends (Gansauge and Meyer
# 2013, Nat Protoc 8:737).
TERMINAL_DAMAGE = (0.30, 0.15, 0.08, 0.04, 0.02)

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(bases: str) -> str:
    """The other strand, read 5' to 3'."""
    return bases.translate(_COMPLEMENT)[::-1]


def damage_molecule(
    molecule: str, rates: Sequence[float], rng: random.Random, single_stranded: bool = False
) -> str:
    """Deaminate a molecule read 5' to 3'.

    A C at the i-th base from the 5' end reads T at ``rates[i]``. At the 3' end a
    double-stranded library copies the complementary strand, whose 5' C>T shows as G>A:
    a G at the i-th base from the 3' end reads A at ``rates[i]``. A single-stranded
    library sequences the original strand, so there too a C reads T.
    """
    three_ref, three_alt = ("C", "T") if single_stranded else ("G", "A")
    bases = list(molecule)
    for i, rate in enumerate(rates[: len(bases)]):
        if bases[i] == "C" and rng.random() < rate:
            bases[i] = "T"
    for i, rate in enumerate(rates[: len(bases)]):
        j = len(bases) - 1 - i
        if bases[j] == three_ref and rng.random() < rate:
            bases[j] = three_alt
    return "".join(bases)


def deaminate(
    window: Sequence[Column],
    rates: Sequence[float],
    rng: random.Random,
    reverse: bool,
    single_stranded: bool = False,
) -> list[Column]:
    """Deaminate a read's molecule in its own orientation, then store it as an aligner does.

    The read's bases are taken from the window (reference orientation); a reverse-strand
    molecule is their reverse complement. The molecule is damaged 5' to 3'
    (``damage_molecule``) and a reverse one stored reverse-complemented again. Nothing
    here assumes where the damage ends up in reference orientation: that is what the
    damage estimate and filter are tested on.
    """
    based = [i for i, (_, base) in enumerate(window) if base is not None]
    stored = "".join(str(window[i][1]) for i in based)
    molecule = reverse_complement(stored) if reverse else stored
    molecule = damage_molecule(molecule, rates, rng, single_stranded)
    stored = reverse_complement(molecule) if reverse else molecule
    out = list(window)
    for idx, base in zip(based, stored, strict=True):
        out[idx] = (out[idx][0], base)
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
    single_stranded: bool = False,
) -> Path:
    """An ancient-DNA-like BAM: reads at random starts (mean ``depth``), a
    ``reverse_fraction`` of them reverse, terminal deamination at ``rates`` (``()`` for
    none); ``md=False`` leaves out MD tags; ``error_rate`` substitutes each read base with
    a random other base at that rate; ``single_stranded`` damages both molecule ends C>T.
    Seeded, so it is reproducible."""
    rng = random.Random(seed)
    columns = alignment_columns(hap)
    n_reads = max(1, round(depth * RCRS_LENGTH / read_length))
    starts = sorted(rng.randrange(len(columns) - read_length + 1) for _ in range(n_reads))
    with pysam.AlignmentFile(str(path), "wb", header=_header(contig)) as out:
        for k, start in enumerate(starts):
            window = _trim(columns[start : start + read_length])
            if window:
                reverse = rng.random() < reverse_fraction
                damaged = deaminate(window, rates, rng, reverse, single_stranded)
                damaged = add_errors(damaged, error_rate, rng)
                _write_read(out, k, damaged, reverse, md)
    pysam.index(str(path))
    return Path(path)


def write_mixed_bam(
    path: Path,
    major: Haplotype,
    minor: Haplotype,
    minor_fraction: float,
    depth: float = 20.0,
    read_length: int = 50,
    seed: int = 0,
) -> Path:
    """Error-free, undamaged reads at random starts (mean ``depth``), each drawn from
    ``minor`` at ``minor_fraction`` and from ``major`` otherwise: a true mixture, such as
    heteroplasmy or two individuals. Half the reads are reverse. Seeded."""
    rng = random.Random(seed)
    sources = (alignment_columns(major), alignment_columns(minor))
    reads = []
    for _ in range(max(1, round(depth * RCRS_LENGTH / read_length))):
        columns = sources[rng.random() < minor_fraction]
        start = rng.randrange(len(columns) - read_length + 1)
        window = _trim(columns[start : start + read_length])
        if window:
            reads.append((window, rng.random() < 0.5))
    reads.sort(key=lambda read: window_start(read[0]))
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, (window, reverse) in enumerate(reads):
            _write_read(out, k, window, reverse)
    pysam.index(str(path))
    return Path(path)
