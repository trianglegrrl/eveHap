"""Reading a FASTA file's records, one sequence held at a time (TASKS.md B5), from a plain
file or one compressed with gzip or bgzip (TASKS.md H8).
"""

import gzip
import shlex
import zlib
from collections.abc import Callable, Iterator
from typing import NamedTuple, TextIO, TypeVar

from evehap.adapters.vcf_text import GZIP_MAGIC
from evehap.core.profile import MTDNA_LENGTH
from evehap.errors import InputError

#: Most bases of one record kept while a FASTA is read (TASKS.md B5): about 600 mtDNA
#: genomes, far above a genome padded with a megabase of N (still read), far below a
#: nuclear chromosome (46 Mb and up) given by mistake, whose bases are then not held
MAX_RECORD_BASES = 10_000_000
#: Most records read from one FASTA file (TASKS.md B20): ten times the complete human
#: mtDNA genomes in GenBank. A 76 KB .fa.gz of 10.5 million one-base records ran for
#: minutes; past this the file fails, after reading this many once (about 2 s)
MAX_FILE_RECORDS = 1_000_000
#: Characters read at a time from a FASTA line, so that a record on one unwrapped line
#: is held a piece at a time
READ_CHUNK = 64 * 1024
#: What reading a truncated or damaged gzip stream raises: EOFError at a cut, zlib.error
#: at bad deflate data, BadGzipFile (an OSError) at a bad header or checksum
GZIP_ERRORS = (EOFError, zlib.error, gzip.BadGzipFile)
#: UTF-8, without the byte order mark some editors start a file with
TEXT_ENCODING = "utf-8-sig"

_Item = TypeVar("_Item")


class FastaRecord(NamedTuple):
    """One record of a FASTA file: its id, its sequence, and why it cannot be read (the
    first line holding a byte that is not text), or None."""

    id: str
    sequence: str
    error: str | None


def _records(file_path: str) -> Iterator[FastaRecord]:
    """Each record of a FASTA file in order, one sequence held at a time. The id is the
    header's first word; lines before the first header are ignored. A byte that is not
    UTF-8 text fails its record only (an id shows it as \\xff). A file compressed with
    gzip or bgzip (told by its first bytes) is decompressed as it is read, a piece at a
    time, and read as the plain file is (TASKS.md H8).

    Raises:
        InputError: If compressed data is truncated or damaged, or at a record past
            MAX_FILE_RECORDS (TASKS.md B20)
    """
    return _each(file_path, _handle_records)


def scan(file_path: str) -> Iterator[tuple[str, int]]:
    """The id of each record of a FASTA file and the length of its sequence, in order:
    what ``_records`` gives as ``(record.id, len(record.sequence))``, without building a
    sequence or looking for a byte that is not text (TASKS.md R19). A record over
    MAX_RECORD_BASES has no sequence when it is read, so its length here is 0.

    Raises:
        InputError: As ``_records``
    """
    return _each(file_path, _handle_lengths)


def _each(file_path: str, read: Callable[[TextIO], Iterator[_Item]]) -> Iterator[_Item]:
    """What ``read`` gives from the open file, with the refusals every pass over a FASTA
    has: damaged gzip data, and a record past MAX_FILE_RECORDS."""
    with _open_text(file_path) as handle:
        try:
            for count, item in enumerate(read(handle), start=1):
                if count > MAX_FILE_RECORDS:
                    raise InputError(_too_many(file_path))
                yield item
        except GZIP_ERRORS as error:
            raise InputError(_bad_gzip(file_path, error)) from error


def _too_many(file_path: str) -> str:
    """Why a FASTA of more than MAX_FILE_RECORDS records is not read."""
    return (
        f"{file_path}: more than {MAX_FILE_RECORDS:,} records; eveHap reads at most "
        f"{MAX_FILE_RECORDS:,} from one FASTA file. Split it into files of fewer records"
    )


def _open_text(file_path: str) -> TextIO:
    """``file_path`` opened as text, through gzip if it starts with the gzip magic
    bytes (BGZF too: its blocks are gzip members). A UTF-8 byte order mark at its start
    is dropped; undecodable bytes are kept as surrogates (``_undecoded``)."""
    with open(file_path, "rb") as probe:
        compressed = probe.read(len(GZIP_MAGIC)) == GZIP_MAGIC
    if compressed:
        return gzip.open(file_path, "rt", encoding=TEXT_ENCODING, errors="surrogateescape")
    return open(file_path, encoding=TEXT_ENCODING, errors="surrogateescape")


def _bad_gzip(file_path: str, error: Exception) -> str:
    """Why a gzip-compressed FASTA cannot be read, and what to do."""
    return (
        f"{file_path}: the gzip data {_gzip_fault(error)}; check it with gzip -t "
        f"{shlex.quote(file_path)}, then download or compress the FASTA again"
    )


def _gzip_fault(error: Exception) -> str:
    """What is wrong with gzip data, from what reading it raised: EOFError at a cut,
    BadGzipFile "Not a gzipped file" where a member should start after the last one,
    any other BadGzipFile (a checksum, a length) or zlib.error at damaged data."""
    if isinstance(error, EOFError):
        return "ends early (the file is cut short)"
    if isinstance(error, gzip.BadGzipFile) and str(error).startswith("Not a gzipped file"):
        return "has bytes after the compressed data"
    return "is damaged"


def _handle_records(handle: TextIO) -> Iterator[FastaRecord]:
    """The records of ``_records`` from an open text handle."""
    record: FastaRecord | None = None
    parts: list[str] = []
    length = 0
    for number, line_start, piece in _pieces(handle):
        if line_start and piece.lstrip().startswith(">"):
            if record is not None:
                yield record._replace(sequence="".join(parts))
            header = piece.strip()[1:].split()
            record = FastaRecord(_readable(header[0]) if header else "unknown", "", None)
            parts, length = [], 0
            bases = ""
        else:
            bases = "".join(piece.split())
        if bases and record is not None and length <= MAX_RECORD_BASES:
            parts.append(bases)
            length += len(bases)
            if length > MAX_RECORD_BASES:  # its bases are dropped, not held
                parts = []
                record = record._replace(error=_too_long())
        if record is not None and record.error is None and _undecoded(piece):
            record = record._replace(error=f"line {number}: {_undecoded(piece)}")
    if record is not None:
        yield record._replace(sequence="".join(parts))


def _handle_lengths(handle: TextIO) -> Iterator[tuple[str, int]]:
    """The ids and lengths of ``scan`` from an open text handle: ``_handle_records``
    without its sequences. The length is counted as that builds it, the characters of
    each piece that are not white space, and no further once it is past
    MAX_RECORD_BASES."""
    name: str | None = None
    length = 0
    for _, line_start, piece in _pieces(handle):
        if line_start and piece.lstrip().startswith(">"):
            if name is not None:
                yield name, length if length <= MAX_RECORD_BASES else 0
            header = piece.strip()[1:].split()
            name = _readable(header[0]) if header else "unknown"
            length = 0
        elif name is not None and length <= MAX_RECORD_BASES:
            length += sum(map(len, piece.split()))
    if name is not None:
        yield name, length if length <= MAX_RECORD_BASES else 0


def _pieces(handle: TextIO) -> Iterator[tuple[int, bool, str]]:
    """The file's lines as pieces of at most READ_CHUNK characters, so that one long
    unwrapped line is never held whole (TASKS.md B5): each with its line number and
    whether it starts its line. A header line is given whole up to READ_CHUNK; the rest
    of a longer header is skipped (only its first word is the id)."""
    number, line_start, in_header = 1, True, False
    while True:
        piece = handle.readline(READ_CHUNK)
        if not piece:
            return
        if line_start:
            in_header = piece.lstrip().startswith(">")
            yield number, True, piece
        elif not in_header:
            yield number, False, piece
        line_start = piece.endswith("\n")
        number += line_start


def _too_long() -> str:
    """Why a record over MAX_RECORD_BASES is not read."""
    return (
        f"the record has more than {MAX_RECORD_BASES:,} bases; an mtDNA genome has "
        f"{MTDNA_LENGTH:,}: it is not an mtDNA sequence (a nuclear chromosome or a whole "
        "genome?), and was not read; give the mtDNA sequence alone"
    )


def _undecoded(line: str) -> str | None:
    """What is wrong with a line read with surrogateescape, if a byte was not text."""
    for column, char in enumerate(line, start=1):
        if "\udc80" <= char <= "\udcff":
            return (
                f"byte 0x{ord(char) - 0xDC00:02x} at column {column} is not UTF-8 text; check "
                "the file is not damaged, or save it as plain ASCII or UTF-8 text"
            )
    return None


def _readable(text: str) -> str:
    """``text`` with each undecoded byte shown as \\xNN."""
    return text.encode("utf-8", "surrogateescape").decode("utf-8", "backslashreplace")
