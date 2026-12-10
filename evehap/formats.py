"""Which input format a file is: by a specific extension, otherwise by its content
(TASKS.md B8).

A specific extension (``.bam``, ``.vcf.gz``, ``.fasta``, ``.hsd``, ``.sam``) is taken at
its word, so that the format's own reader says what is wrong with a bad file. ``.txt``,
``.csv`` and any other name are read: an HSD, FASTA or VCF saved as ``.txt`` is that
format, a consumer array export is ``microarray``, and anything else is ``unknown``.
"""

import gzip
from pathlib import Path
from typing import Optional, Tuple

from evehap.adapters.fasta_reading import GZIP_ERRORS
from evehap.adapters.hsd import parse_polymorphism, parse_range
from evehap.adapters.microarray import MicroarrayAdapter
from evehap.errors import InputError

#: Formats ``--format`` accepts, ``auto`` included
FORMAT_CHOICES: Tuple[str, ...] = ("auto", "bam", "vcf", "fasta", "hsd", "microarray")
#: What ``detect_format`` returns for a file it cannot tell
UNKNOWN = "unknown"
#: A SAM file: named so that it is refused with how to convert it (it cannot be indexed)
SAM = "sam"

FASTA_SUFFIXES = (".fasta", ".fa", ".fna", ".fas", ".fsa")
GZIPPED_FASTA_SUFFIXES = tuple(f"{suffix}.gz" for suffix in FASTA_SUFFIXES)
VCF_SUFFIXES = (".vcf", ".bcf", ".vcf.gz", ".vcf.bgz")
BAM_SUFFIXES = (".bam", ".cram")

#: Bytes read from the start of a file (decompressed, for a gzipped one) to tell its format
SNIFF_BYTES = 64 * 1024
GZIP_MAGIC = b"\x1f\x8b"
CRAM_MAGIC = b"CRAM"
#: What a BAM or BCF file starts with once its BGZF blocks are decompressed
BAM_MAGIC = b"BAM\x01"
BCF_MAGIC = b"BCF"
VCF_HEADER = "##fileformat=VCF"
#: First header tags of a SAM file
SAM_HEADER_TAGS = ("@HD\t", "@SQ\t", "@RG\t", "@PG\t", "@CO\t")
#: Lines of a file read to tell whether it is HSD
SNIFF_LINES = 20
#: Index of an HSD line's first polymorphism (after id, range and haplogroup)
HSD_POLYS_FROM = 3
#: An HSD range column that says the range is not known (the reader's HSD_NO_RANGE)
UNKNOWN_HSD_RANGE = "?"


def detect_format(file_path: str) -> str:
    """The format of ``file_path``: ``bam`` (BAM or CRAM), ``vcf``, ``fasta``, ``hsd``,
    ``microarray``, ``sam``, or ``unknown`` (also for a path that is not a regular file:
    a pipe would block a reader, and its row says what it is)."""
    name = Path(file_path).name.lower()
    by_name = _by_extension(name)
    if by_name is not None:
        return by_name
    path = Path(file_path)
    if not path.is_file():
        return UNKNOWN
    try:
        with open(path, "rb") as handle:
            head = handle.read(SNIFF_BYTES)
    except OSError:
        return UNKNOWN
    return _by_content(file_path, head)


def _by_extension(name: str) -> Optional[str]:
    """The format a specific extension names; None for ``.txt``, ``.csv`` and others."""
    if name.endswith(BAM_SUFFIXES):
        return "bam"
    if name.endswith(VCF_SUFFIXES):
        return "vcf"
    if name.endswith(FASTA_SUFFIXES + GZIPPED_FASTA_SUFFIXES):
        return "fasta"  # a gzipped one is read through gzip (TASKS.md H8)
    if name.endswith(".hsd"):
        return "hsd"
    if name.endswith(".sam"):
        return SAM
    return None


def _by_content(file_path: str, head: bytes) -> str:
    """The format the first bytes of ``file_path`` show."""
    if head.startswith(CRAM_MAGIC):
        return "bam"
    if head.startswith(GZIP_MAGIC):
        head = _gunzipped_start(file_path)
        if head.startswith(BAM_MAGIC):
            return "bam"
        if head.startswith(BCF_MAGIC):
            return "vcf"
        compressed = _text_format(head.decode("utf-8", errors="replace"))
        return compressed if compressed in ("vcf", "fasta") else UNKNOWN
    text = head.decode("utf-8", errors="replace")
    text_format = _text_format(text)
    if text_format is not None:
        return text_format
    # An array line (rsid, chromosome 1, position) would pass for an HSD line with the
    # range "1", so the array check comes first
    if MicroarrayAdapter()._detect_format(file_path):
        return "microarray"
    return "hsd" if _looks_like_hsd(text) else UNKNOWN


def _gunzipped_start(file_path: str) -> bytes:
    """The first SNIFF_BYTES of a gzipped (or BGZF) file, decompressed: as much as
    decompresses before the data ends early or is damaged, so that a truncated FASTA is
    told as one and its reader says what is wrong."""
    head = b""
    try:
        with gzip.open(file_path, "rb") as handle:
            while len(head) < SNIFF_BYTES:
                piece = handle.read1(SNIFF_BYTES - len(head))
                if not piece:
                    break
                head += piece
    except (OSError, *GZIP_ERRORS):
        pass  # the head so far is all there is to tell the format by
    return head


def _text_format(text: str) -> Optional[str]:
    """``vcf``, ``fasta`` or ``sam`` from a file's first lines; None if none."""
    lines = [line for line in text.splitlines() if line.strip()]
    if not lines:
        return None
    first = lines[0].lstrip("﻿")
    if first.startswith(VCF_HEADER):
        return "vcf"
    if first.startswith(">"):
        return "fasta"
    if first.startswith(SAM_HEADER_TAGS):
        return SAM
    return None


def _looks_like_hsd(text: str) -> bool:
    """Whether ``text`` reads as HSD: most of its sample lines (a first header line
    aside) are an id, a tab, a range, a haplogroup and polymorphisms of which most parse
    (one odd token is skipped by the reader, HSD_SKIPPED_POLYS). A table whose second
    column is a number and whose others are not polymorphisms (an array export) is not.
    """
    lines = [line for line in text.splitlines()[:SNIFF_LINES] if line.strip()]
    lines = [line for line in lines if not line.startswith("#")]
    if lines and not _hsd_range(lines[0]):
        lines = lines[1:]  # a header line (SampleID, Range, ...)
    if not lines:
        return False
    return sum(_is_hsd_line(line) for line in lines) * 2 > len(lines)


def _hsd_range(line: str) -> bool:
    """Whether a line's second tab-separated field is an HSD range as the reader reads
    it (``parse_range``: segments separated by ``;``, ``,`` or spaces), or ``?``."""
    fields = line.split("\t")
    if len(fields) < 2:
        return False
    try:
        positions = parse_range(fields[1])
    except InputError:
        return False
    return positions is not None or fields[1].strip() == UNKNOWN_HSD_RANGE


def _is_hsd_line(line: str) -> bool:
    """Whether a line is an HSD sample: a range, and more than half of its
    polymorphisms (the fields after the haplogroup) parse."""
    if not _hsd_range(line):
        return False
    # A column may hold several, separated by spaces, as the reader splits them
    polys = [token for column in line.split("\t")[HSD_POLYS_FROM:] for token in column.split()]
    readable = sum(_parses(token) for token in polys)
    return not polys or readable * 2 > len(polys)


def _parses(token: str) -> bool:
    """Whether an HSD polymorphism token parses."""
    try:
        parse_polymorphism(token)
    except InputError:
        return False
    return True
