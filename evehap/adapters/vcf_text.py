"""What is wrong with a VCF, said in plain words where htslib would log it (TASKS.md B12).

htslib is silenced while a VCF is open (``vcf_records._open_vcf``). pysam (0.24) has no way to
capture htslib's log: its only logging functions are ``pysam.set_verbosity`` and
``pysam.get_verbosity`` (``pysam/libchtslib.pyi``), and htslib's ``hts_log``
(``htslib/hts_log.h``) writes to the process's stderr, which only a process-wide file
descriptor swap could catch. So what htslib would have said is found here instead: a
record it cannot read by reading the text (``record_fault``), and a FORMAT field the
header does not declare from the placeholder line htslib adds to the header when it
meets one (``undeclared_formats``).
"""

import gzip
import re
import zlib
from collections.abc import Iterator
from typing import Any

# The first bytes of a gzip (and so a bgzip) file
GZIP_MAGIC = b"\x1f\x8b"

# A gzip member's header: its flag byte, the flag that says an extra field follows the
# ten fixed bytes, and the length of those bytes (RFC 1952)
GZIP_FLAGS_AT = 3
GZIP_EXTRA_FLAG = 4
GZIP_FIXED_BYTES = 10
# The subfield of the extra field that makes a gzip member a BGZF block, with its two
# length bytes (the SAM specification, section 4.1)
BGZF_SUBFIELD = b"BC\x02\x00"
# More of a file's start than a BGZF block's header needs
GZIP_HEAD_BYTES = 64

# The longest line looked at when a VCF's text is read again to say what is wrong with it
# (characters): a #CHROM line of a million samples is shorter. A longer line ends the look
LINE_LIMIT = 1 << 24

# Columns of a VCF's #CHROM line before the first sample: CHROM to FORMAT
VCF_FIXED_COLUMNS = 9

# Columns a record needs: CHROM to INFO
VCF_REQUIRED_COLUMNS = 8

# A GT htslib reads, as text: alleles ("." or a number, which may start with "+"; "+"
# alone reads as 0) joined by "/" or "|". It refuses "-1", "x", "1/" and an empty field
# (pysam 0.24.1, htslib 1.24; tests/test_vcf_genotype_probe.py compares the two)
GENOTYPE = re.compile(r"(?:\.|\+[0-9]*|[0-9]+)(?:[/|](?:\.|\+[0-9]*|[0-9]+))*")
GT_SEPARATOR = re.compile("[/|]")

# The largest allele number htslib reads in a GT: it keeps (allele + 1) << 1 in an int32.
# A longer number wraps: htslib reads its value modulo 2**32 (so 4294967296 reads as 0
# and 2147483647 is refused), as probed
GT_ALLELE_MAX = 2**30 - 2
GT_ALLELE_WRAP = 2**32

# The Description of the header line htslib adds for a field the header does not
# declare, with Type=String (seen with pysam 0.24.1, htslib 1.24)
HTSLIB_PLACEHOLDER = "Dummy"


def is_plain_gzip(file_path: str) -> bool:
    """Whether the file is compressed with gzip and does not start with a BGZF block, as
    ``bgzip`` writes: a gzip member whose extra field holds the subfield ``BC``. htslib
    reads a compressed VCF only from such blocks (TASKS.md B26). False for a file that
    cannot be read."""
    try:
        with open(file_path, "rb") as handle:
            head = handle.read(GZIP_HEAD_BYTES)
    except OSError:
        return False
    if not head.startswith(GZIP_MAGIC) or len(head) <= GZIP_FLAGS_AT:
        return False
    if not head[GZIP_FLAGS_AT] & GZIP_EXTRA_FLAG:
        return True
    length = int.from_bytes(head[GZIP_FIXED_BYTES : GZIP_FIXED_BYTES + 2], "little")
    extra = head[GZIP_FIXED_BYTES + 2 : GZIP_FIXED_BYTES + 2 + length]
    return not _has_bgzf_subfield(extra)


def _has_bgzf_subfield(extra: bytes) -> bool:
    """Whether a gzip extra field holds BGZF's subfield, among any others."""
    at = 0
    while at + len(BGZF_SUBFIELD) <= len(extra):
        if extra[at : at + len(BGZF_SUBFIELD)] == BGZF_SUBFIELD:
            return True
        at += len(BGZF_SUBFIELD) + int.from_bytes(extra[at + 2 : at + 4], "little")
    return False


def text_lines(file_path: str, limit: int | None = None) -> Iterator[str]:
    """The lines of a plain or gzipped text file, undecodable bytes replaced. With
    ``limit``, a line of more characters ends them: it is not read whole, so a file
    with no line end (gigabytes of one byte, compressed small) is not held in memory.

    Raises:
        OSError: If the file cannot be read; EOFError if a gzip stream is truncated;
            zlib.error if its data is damaged
    """
    with open(file_path, "rb") as probe:
        gzipped = probe.read(len(GZIP_MAGIC)) == GZIP_MAGIC
    opener = gzip.open if gzipped else open
    with opener(file_path, "rt", errors="replace") as handle:
        if limit is None:
            yield from handle
            return
        while True:
            line = handle.readline(limit + 1)
            if not line or len(line) > limit:
                return
            yield line


def record_fault(file_path: str, contig: str | None = None) -> str | None:
    """The first record of a text VCF that htslib cannot read, in plain words: its line,
    position and fault. None if none is found (a BCF, or a fault not looked for).

    Args:
        file_path: The VCF
        contig: Only this contig's records are looked at (the header always is): with an
            index htslib reads no other, so a fault elsewhere was never met; None for all
    """
    samples: list[str] | None = None
    try:
        for number, line in enumerate(text_lines(file_path, LINE_LIMIT), start=1):
            if line.startswith("##"):
                continue
            columns = line.rstrip("\r\n").split("\t")
            if line.startswith("#"):
                samples = columns[VCF_FIXED_COLUMNS:]
                continue
            if samples is None:
                return None
            if contig is not None and columns[0] != contig:
                continue
            fault = _fault(columns, samples)
            if fault is not None:
                return f"line {number}{fault}"
    except (OSError, EOFError, zlib.error):
        return None
    return None


def _fault(columns: list[str], samples: list[str]) -> str | None:
    """What is wrong with one record's ``columns`` in a VCF of the sample columns
    ``samples``, as the rest of a sentence that begins with its line number; None if
    nothing this module looks for."""
    if len(columns) > 1 and not columns[1].isdigit():
        return f": the position {columns[1]!r} is not a whole number"
    where = f" ({columns[0]}:{columns[1]})" if len(columns) > 1 else ""
    if len(columns) < VCF_REQUIRED_COLUMNS:
        return (
            f"{where}: {len(columns)} columns where a record needs at least {VCF_REQUIRED_COLUMNS}"
        )
    found = max(len(columns) - VCF_FIXED_COLUMNS, 0)
    if samples and found != len(samples):
        plural = "" if found == 1 else "s"
        return f"{where}: {found} sample column{plural} where the header declares {len(samples)}"
    return _genotype_fault(columns, samples, where)


def _genotype_fault(columns: list[str], samples: list[str], where: str) -> str | None:
    """The first sample of a record whose GT htslib cannot read (``-1`` or
    ``x`` gave no line), as ``_fault`` says it; None if every GT reads or there is none."""
    keys = columns[VCF_FIXED_COLUMNS - 1].split(":")
    if "GT" not in keys:
        return None
    slot = keys.index("GT")
    for name, field in zip(samples, columns[VCF_FIXED_COLUMNS:], strict=False):
        values = field.split(":")
        if slot < len(values) and not _htslib_reads_gt(values[slot]):
            return f"{where}: sample {name!r} has GT {values[slot]!r}, not a genotype"
    return None


def _htslib_reads_gt(value: str) -> bool:
    """Whether htslib reads ``value`` as a GT: its form (GENOTYPE), and each allele
    number within GT_ALLELE_MAX once wrapped (GT_ALLELE_WRAP)."""
    if not GENOTYPE.fullmatch(value):
        return False
    numbers = (allele.lstrip("+") for allele in GT_SEPARATOR.split(value) if allele != ".")
    return all(int(number or "0") % GT_ALLELE_WRAP <= GT_ALLELE_MAX for number in numbers)


def undeclared_formats(header: Any) -> tuple[str, ...]:
    """The FORMAT fields htslib met in the records read so far that the header does not
    declare: htslib reads each as text (Type=String) and adds a placeholder line."""
    return tuple(
        name for name, field in header.formats.items() if field.description == HTSLIB_PLACEHOLDER
    )
