"""Opening a VCF and checking its records for ``evehap.adapters.vcf`` (moved from
there, TASKS.md I4): the file's errors as messages, REF against rCRS, the contig's
length, and the ALTs two records dispute.
"""

import errno
import os
import shlex
import zlib
from collections import Counter
from collections.abc import Iterable, Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass, field
from functools import lru_cache
from typing import (
    Any,
    NamedTuple,
    cast,
)

import pysam

from evehap.adapters.deletions import right_align_deleted
from evehap.adapters.htslib_quiet import htslib_silenced
from evehap.adapters.vcf_calls import (
    allele_observations,
    inserted_bases,
)
from evehap.adapters.vcf_gunzip import can_gunzip, gunzipped
from evehap.adapters.vcf_text import (
    LINE_LIMIT,
    VCF_FIXED_COLUMNS,
    is_plain_gzip,
    record_fault,
    text_lines,
)
from evehap.core.polys import UNKNOWN_BASE
from evehap.core.profile import MTDNA_LENGTH, AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError

#: Bases a REF is compared with rCRS on; N and ambiguity codes are not compared
PLAIN_BASES = frozenset("ACGT")
#: The kinds of entry in an ALT's key (``_alt_key``): a base replaced or deleted, bases
#: inserted
_BASE = "base"
_INSERTED = "inserted"
AltKey = frozenset[tuple[str, int, str]]
#: How many ALTs ``_alt_note`` remembers. Records are read one at a time for every sample,
#: so the ALTs of the record being read are enough; not a threshold on any call
ALT_NOTES_KEPT = 256


class _UnreadableRecord(Exception):
    """A record that htslib could not parse, pysam's ValueError: met through the index
    among ``contig``'s records, or reading the whole file (``contig`` None). Without an
    index pysam raises OSError for some faults, ValueError for others (a record with no
    sample column)."""

    def __init__(self, contig: str | None) -> None:
        super().__init__(contig)
        self.contig = contig


def _every_record(vcf: pysam.VariantFile) -> Iterator[pysam.VariantRecord]:
    """Every record of ``vcf`` in file order.

    Raises:
        _UnreadableRecord: For a record pysam refuses with ValueError
    """
    records = iter(vcf)
    while True:
        try:
            record = next(records)
        except StopIteration:
            return
        except ValueError as e:  # pysam's "Error(s) reading record: ..."
            raise _UnreadableRecord(None) from e
        yield record


class _NamedVcf:
    """A VCF pysam reads from a pipe, under its file's name: ``filename`` is the file's,
    as the errors and the second reads that take it from an open VCF expect, and
    everything else is pysam's (a pipe has no index: ``index`` is None)."""

    def __init__(self, vcf: pysam.VariantFile, file_path: str) -> None:
        self._vcf = vcf
        self.filename = os.fsencode(file_path)

    def __getattr__(self, name: str) -> Any:
        return getattr(self._vcf, name)

    def __iter__(self) -> Iterator[pysam.VariantRecord]:
        return iter(self._vcf)


@contextmanager
def _open_vcf(file_path: str) -> Iterator[pysam.VariantFile]:
    """Open a VCF, htslib silenced while it is open (TASKS.md B12).

    htslib logs to stderr whatever -q says: "Could not retrieve index file" for a
    bgzipped VCF or a BCF without one (none is needed: ``_mtdna_records`` reads the whole
    file), and a line for each record it cannot parse. A file that cannot be opened, or a
    record that cannot be read in the block, raises ValueError naming the file in plain
    words instead of pysam's message.

    A VCF compressed with plain gzip is read through a pipe (``vcf_gunzip``; TASKS.md
    B26): pysam refuses one given by its path. If its gzip data is cut short or damaged,
    that is the error, whatever else the cut text made of the block.
    """
    if not is_plain_gzip(file_path):
        with _opened(file_path, file_path) as vcf:
            yield vcf
        return
    if not can_gunzip():
        raise InputError(_plain_gzip(file_path))
    with gunzipped(file_path) as stream:
        try:
            with _opened(stream.fileno(), file_path) as vcf:
                yield cast(pysam.VariantFile, _NamedVcf(vcf, file_path))
        except (InputError, OSError, zlib.error) as e:
            fault = stream.fault(failed=True)
            if fault is None:
                raise
            raise InputError(fault) from e
        fault = stream.fault(failed=False)
        if fault is not None:
            raise InputError(fault)


@contextmanager
def _opened(source: str | int, file_path: str) -> Iterator[pysam.VariantFile]:
    """``_open_vcf`` for ``file_path`` read from ``source``: its path, or a file
    descriptor its text comes from."""
    try:
        with htslib_silenced():  # a failure still raises in Python
            try:
                vcf = pysam.VariantFile(source)
            except (OSError, ValueError) as e:
                raise InputError(_unopenable(file_path, e)) from e
            except TypeError as e:
                # pysam's own error for a descriptor whose bytes are no VCF at all: it
                # fails to put the descriptor's number in its message
                if isinstance(source, str):
                    raise
                raise InputError(_unopenable(file_path, ValueError(str(e)))) from e
            with vcf:
                yield vcf
    except _UnreadableRecord as e:
        raise _record_error(file_path, e.contig) from e
    except OSError as e:
        if e.errno is not None:  # the file system's, not pysam's parse error
            raise
        raise _record_error(file_path, None) from e


def _record_error(file_path: str, contig: str | None) -> InputError:
    """The error for a record htslib could not read, naming it when ``record_fault``
    finds it among ``contig``'s records (every record's for None)."""
    fault = record_fault(file_path, contig) or "it is malformed, or the file is truncated"
    return InputError(
        f"{file_path}: a VCF record cannot be read: {fault}; check the file with bcftools "
        f"view {shlex.quote(file_path)} > /dev/null"
    )


def _undeclared_notes(file_path: str, names: Sequence[str]) -> tuple[str, ...]:
    """A warning for each FORMAT field in ``names`` that the header does not declare
    (htslib's own warning is silenced, TASKS.md B12)."""
    return tuple(
        f"{file_path}: FORMAT field {name!r} is not declared in the header; htslib reads "
        "it as text, so a number in it (such as a depth) is not used"
        for name in names
    )


def _depth_as_written(record: pysam.VariantRecord, index: int, depth: Any) -> str:
    """The sample's FORMAT DP ``depth`` as the record writes it, text in quotes: ``30,40``,
    not Python's ``30.0,40.0``. From htslib's text of the record, which is the
    file's except that a Float too large for 32 bits is ``inf``; ``_as_written`` if that
    has no DP for the sample."""
    columns = str(record).rstrip("\n").split("\t")
    keys = columns[8].split(":") if len(columns) > 8 else []
    values = columns[9 + index].split(":") if len(columns) > 9 + index else []
    written = values[keys.index("DP")] if "DP" in keys[: len(values)] else _as_written(depth)
    return f"'{written}'" if isinstance(depth, str) else written


def _as_written(value: Any) -> str:
    """A FORMAT value as the VCF writes it: several values comma-separated (``.`` for a
    missing one); never a Python tuple."""
    if isinstance(value, tuple):
        return ",".join("." if item is None else str(item) for item in value)
    return str(value)


def _unopenable(file_path: str, error: Exception) -> str:
    """Why pysam could not open ``file_path``, in plain words: pysam quotes the path as
    a byte string and says nothing of a sample named twice, which htslib refuses."""
    if isinstance(error, OSError) and error.errno not in (None, errno.ENOEXEC):
        return f"{file_path}: cannot be opened: {error.strerror}"
    duplicated = _duplicated_samples(file_path)
    if duplicated:
        return (
            f"{file_path}: the VCF header names sample {duplicated[0]!r} more than once; "
            "rename the copies so that each sample column has its own name (bcftools "
            "reheader -s)"
        )
    return (
        f"{file_path}: not a VCF or BCF file, or its header is malformed or truncated; "
        f"check it with bcftools view -h {shlex.quote(file_path)} > /dev/null"
    )


def _plain_gzip(file_path: str) -> str:
    """Why a VCF compressed with plain gzip is not read where there is no interpreter
    to decompress it with, and the commands that put it right (TASKS.md B26)."""
    quoted = shlex.quote(file_path)
    return (
        f"{file_path}: the VCF is compressed with gzip, not bgzip, and cannot be "
        "decompressed here (this Python has no sys.executable to run). Compress it again "
        f"(gzip -dc {quoted} | bgzip > bgzipped.vcf.gz) or decompress it (gzip -dc "
        f"{quoted} > plain.vcf), and classify the file written"
    )


def _duplicated_samples(file_path: str) -> list[str]:
    """The sample names given more than once on a text or gzipped VCF's #CHROM line, in
    order; none if that line cannot be read."""
    line = ""
    try:
        for line in text_lines(file_path, LINE_LIMIT):
            if not line.startswith("##"):
                break
    except (OSError, EOFError, zlib.error):
        return []
    if not line.startswith("#CHROM"):
        return []
    names = line.rstrip("\n").split("\t")[VCF_FIXED_COLUMNS:]
    return [name for name, n in Counter(names).items() if n > 1]


def _check_contig_length(name: str, length: int | None) -> None:
    """Refuse an mtDNA contig whose declared length is not rCRS's.

    Positions on another mtDNA reference (hg19's chrM is the Yoruba sequence
    NC_001807, 16571 bp) are shifted against rCRS and would be read as wrong alleles.
    """
    if length is not None and length != MTDNA_LENGTH:
        raise InputError(
            f"The VCF declares mtDNA contig {name!r} with length {length}, not "
            f"{MTDNA_LENGTH} (rCRS, NC_012920). Coordinates on another mtDNA reference, "
            "such as hg19 chrM (Yoruba, NC_001807, 16571 bp), are shifted against rCRS. "
            "Call the variants against rCRS or lift them over first."
        )


def _ref_mismatch(record: pysam.VariantRecord, rcrs: str) -> str | None:
    """rCRS's bases under the record's REF if the REF differs from them (the VCF was
    called against another sequence: the RSRS differs at about 52 positions, and every
    position it does not list would be read as rCRS's base); None if it agrees. N and
    ambiguity codes on either side are not compared (rCRS has N at 3107)."""
    ref = _ref(record).upper()
    expected = rcrs[record.pos - 1 : record.pos - 1 + len(ref)]
    for given, base in zip(ref, expected, strict=True):
        if given != base and given in PLAIN_BASES and base in PLAIN_BASES:
            return expected
    return None


def _ref_refusal(path: str, first: tuple[str, int, str, str], count: int) -> InputError:
    """The refusal of a VCF with ``count`` records whose REF is not rCRS's, ``first``
    (contig, position, REF, rCRS's bases) the first of them."""
    chrom, pos, ref, expected = first
    others = f" ({count} records differ)" if count > 1 else ""
    return InputError(
        f"{path}: the REF of the record at {chrom}:{pos} is {ref}, but rCRS has {expected} "
        f"there{others}: the VCF was not called against rCRS (NC_012920). Call the variants "
        "against rCRS (chrM of hg38, MT of GRCh37), or lift the calls over from hg19/Yoruba "
        "chrM to rCRS."
    )


def _in_genome(record: pysam.VariantRecord) -> bool:
    """True if the record's REF lies within rCRS 1-16569."""
    return record.pos >= 1 and record.pos + len(_ref(record)) - 1 <= MTDNA_LENGTH


def _keep_called(
    profile: AlleleProfile,
    observations: Sequence[AlleleObservation],
    variant_positions: dict[int, list[AlleleObservation]],
) -> None:
    """Add each of ``observations`` to ``variant_positions`` by position; one calling N
    marks its position unobserved instead (an ALT of N was scored as a base
    against the tree, where a no-call is not)."""
    for obs in observations:
        if obs.major_allele == UNKNOWN_BASE:
            profile.mark_unobserved(obs.position)
        else:
            variant_positions.setdefault(obs.position, []).append(obs)


@dataclass(frozen=True)
class _Alts:
    """The ALTs of a sample's GT 0 records (``refused``) and of its records calling an
    ALT (``called``), by ``_alt_key``, with the positions each was written at."""

    refused: set[AltKey] = field(default_factory=set)
    called: set[AltKey] = field(default_factory=set)
    positions: dict[AltKey, set[int]] = field(default_factory=dict)

    def note(self, called: bool, pos: int, ref: str, alt: str) -> None:
        """Add ``alt`` of a record with this REF, called or refused."""
        key, positions = _alt_note(pos, ref, alt)
        if key:
            self.add(called, key, positions)

    def add(self, called: bool, key: AltKey, positions: Iterable[int]) -> None:
        """Add an ALT by its key and the positions it is written at, called or refused."""
        (self.called if called else self.refused).add(key)
        self.positions.setdefault(key, set()).update(positions)

    def disputed(self) -> tuple[set[int], list[tuple[int, str]]]:
        """The positions, as written, and the insertions (anchor, bases) of every ALT
        one record refuses and another calls."""
        both = self.refused & self.called
        positions = {p for key in both for p in self.positions[key]}
        insertions = [(a, b) for key in both for kind, a, b in key if kind == _INSERTED]
        return positions, insertions


@lru_cache(maxsize=ALT_NOTES_KEPT)
def _alt_note(pos: int, ref: str, alt: str) -> tuple[AltKey, frozenset[int]]:
    """``_alt_key`` of an ALT and the positions it is written at. They follow from the
    record alone, so they are worked out once a record, not once a sample (TASKS.md R8)."""
    written = allele_observations(pos, ref, alt, 1.0, None, None, "")
    return _alt_key(pos, ref, alt), frozenset(obs.position for obs in written)


def _alt_key(pos: int, ref: str, alt: str) -> AltKey:
    """What calling ``alt`` at a record with this REF says, the same however it is
    padded or wherever in a repeat it is written: (``_BASE``, position, allele) for each
    base it replaces or deletes, deletions at their 3'-most placement
    (``right_align_deleted``), and (``_INSERTED``, anchor, bases) for the bases it
    inserts (``inserted_bases``)."""
    written = allele_observations(pos, ref, alt, 1.0, None, None, "")
    placed = right_align_deleted({obs.position: obs for obs in written}, rcrs_sequence(), True)
    key = {(_BASE, obs.position, obs.major_allele) for obs in placed.values()}
    insertion = inserted_bases(pos, ref, alt)
    if insertion is not None:
        key.add((_INSERTED, insertion[0], insertion[1].upper()))
    return frozenset(key)


def _ref_span(record: pysam.VariantRecord) -> range:
    """Positions covered by the record's REF allele."""
    return range(record.pos, record.pos + len(_ref(record)))


def _ref(record: pysam.VariantRecord) -> str:
    """The record's REF allele.

    Raises:
        ValueError: If the record has none (htslib parses a VCF line without REF)
    """
    if record.ref is None:
        raise InputError(f"VCF record at {record.chrom}:{record.pos} has no REF allele")
    return record.ref


def _merge(observations: list[AlleleObservation]) -> AlleleObservation | None:
    """One observation from the records called at a position, or None if they disagree.

    Records naming the same allele (duplicates) are one call with the highest fraction.
    Records naming different alleles (73 A>G and 73 A>T, or an SNP inside a called
    deletion) cannot both hold, so the position is not called; it is not heteroplasmy.
    (A GT 0 record for the called allele is checked by the caller.)
    """
    called = {allele for obs in observations for allele in obs.alleles}
    if len(called) != 1:
        return None
    best = max(observations, key=lambda obs: max(obs.alleles.values()))
    return best


# Warning raised on the result when records outside rCRS 1-16569 were skipped
OUT_OF_RANGE_WARNING = "OUT_OF_RANGE_RECORDS"


class RecordCounts(NamedTuple):
    """How many of the sample's mtDNA records were skipped or called."""

    filtered: int
    called: int
    out_of_range: int
    conflicting: int


def _add_counts(profile: AlleleProfile, counts: RecordCounts) -> None:
    """Record the record counts in the profile's metadata, and warn of records out of
    range."""
    profile.metadata["vcf_filtered_records"] = counts.filtered
    profile.metadata["vcf_called_records"] = counts.called
    profile.metadata["vcf_out_of_range_records"] = counts.out_of_range
    profile.metadata["vcf_conflicting_positions"] = counts.conflicting
    if counts.out_of_range:
        profile.input_warnings.append(OUT_OF_RANGE_WARNING)


def _mark_filtered(record: pysam.VariantRecord, states: Sequence[Any]) -> None:
    """The caller rejected the site: neither allele is trusted, for any of the samples
    (``states``: each one's ``profile``)."""
    for state in states:
        for position in _ref_span(record):
            state.profile.mark_unobserved(position)


def _depth_notes(
    file_path: str, states: Sequence[Any], header: Any, undeclared: Sequence[str]
) -> tuple[str, ...]:
    """A warning naming the first FORMAT DP that is not a depth (text, several values, or
    a number below zero, infinite or NaN) among the samples' ``states`` (``odd_depth``),
    which is not used; none if DP is undeclared, which ``_undeclared_notes`` already says."""
    odd = next((s.odd_depth for s in states if s.odd_depth is not None), None)
    if odd is None or "DP" in undeclared:
        return ()
    field = header.formats["DP"]
    return (
        f"{file_path}: FORMAT DP {odd} is not a depth (one number of zero or "
        f"more; the header declares DP Type={field.type}, Number={field.number}); it is not "
        "used",
    )
