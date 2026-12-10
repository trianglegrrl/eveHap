"""Opening BAM and CRAM files: the mtDNA contig, its rCRS check, and CRAM decoding.

A CRAM stores reads as differences from its reference, so htslib needs that reference to
decode it. It looks in a FASTA passed in (by contig name), then by the header's M5 in
``REF_PATH``/``REF_CACHE`` (by default a download from the EBI reference server). The
bundled rCRS is named ``rCRS``, not ``chrM`` or ``MT``, so it was never found and a CRAM
could not be read without ``--reference`` (TASKS.md B15). Once the contig is checked to
be rCRS, ``open_alignments`` decodes it with the bundled rCRS written under the file's
own contig name in a temporary directory.
"""

import hashlib
import os
import shlex
import shutil
import sys
import tempfile
import threading
import traceback
from collections.abc import Iterator
from contextlib import contextmanager
from functools import cache
from typing import Any

import pysam

from evehap.adapters.contigs import (
    MTDNA_CONTIGS,  # noqa: F401 - re-exported for bam
    elongation,
    mtdna_candidates,
    refuse_rsrs,
)
from evehap.adapters.htslib_quiet import htslib_silenced
from evehap.core.profile import MTDNA_LENGTH
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError

#: Lowest base quality a base is counted at: by the BAM adapter (its default), the damage
#: estimate and the library fit alike (TASKS.md A27)
MIN_BASE_QUALITY = 20

# htslib's reference lookup. While any CRAM is decoded both point at one empty temporary
# directory: a contig missing from the FASTA is then never downloaded (REF_PATH's default
# is the EBI server) and nothing is written to the user's REF_CACHE.
_REFERENCE_LOOKUP = ("REF_PATH", "REF_CACHE")

# Part of the source path of pysam's own frames (its Cython modules, e.g.
# pysam/libcalignmentfile.pyx)
PYSAM_FRAME = "pysam/"
# The method of pysam's record iterators: an OSError raised in it (htslib's "truncated
# file") is a decoding error. One raised elsewhere in pysam, such as opening another file
# in the caller's block (FastaFile._open), is not.
PYSAM_DECODING_METHOD = "__next__"

# What pysam names, in the unraisable error it reports, the method that frees an
# AlignmentFile (Cython passes it as text: "pysam.libcalignmentfile.AlignmentFile.__dealloc__")
PYSAM_DEALLOC = "AlignmentFile.__dealloc__"

#: Held while ``_no_dealloc_report`` has the process's error hooks swapped
_HOOKS_LOCK = threading.Lock()


class _LookupOverride:
    """The process-wide REF_PATH/REF_CACHE override, shared by every open CRAM.

    The environment is one per process, so the override is counted rather than saved
    and restored per file: the first CRAM opened saves the user's values and sets the
    override, the last one closed restores them, in whatever order and on whatever
    threads they close. A lock guards the count and the environment.
    """

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._users = 0
        self._saved: dict[str, str | None] = {}
        self._directory: str | None = None

    def acquire(self) -> None:
        with self._lock:
            if self._users == 0:
                self._saved = {name: os.environ.get(name) for name in _REFERENCE_LOOKUP}
                self._directory = tempfile.mkdtemp(prefix="evehap-no-ref-")
                os.environ.update(dict.fromkeys(_REFERENCE_LOOKUP, self._directory))
            self._users += 1

    def release(self) -> None:
        with self._lock:
            self._users -= 1
            if self._users:
                return
            for name, value in self._saved.items():
                if value is None:
                    os.environ.pop(name, None)
                else:
                    os.environ[name] = value
            if self._directory is not None:
                shutil.rmtree(self._directory, ignore_errors=True)
            self._saved, self._directory = {}, None


_LOOKUP_OVERRIDE = _LookupOverride()

# In pysam's error for a BGZF file without its end-of-file block: "no BGZF EOF marker;
# file may be truncated"
TRUNCATED = "truncated"


def find_mtdna_contig(bam: pysam.AlignmentFile, preferred: str | None = None) -> str | None:
    """The mtDNA contig of an open BAM: ``preferred`` if present, else a known name,
    else the only contig of rCRS's length (``mtdna_candidates``).

    Args:
        bam: Open pysam AlignmentFile
        preferred: Contig name to try first

    Returns:
        Contig name, or None if no contig of the header can be the mtDNA
    """
    refuse_rsrs(os.fsdecode(bam.filename), bam.references)
    candidates = mtdna_candidates(_contig_lengths(bam), preferred)
    return candidates[0] if candidates else None


def _contig_lengths(bam: pysam.AlignmentFile) -> dict[str, int | None]:
    """Each contig of the header and its length."""
    return dict(zip(bam.references, bam.lengths, strict=True))


def find_rcrs_contig(
    bam: pysam.AlignmentFile, preferred: str | None = None, refuse: bool = True
) -> str | None:
    """The mtDNA contig of an open BAM that is rCRS: among ``preferred`` and the known
    names in the header, in that order (or the only contig of rCRS's length, if none is
    there: ``mtdna_candidates``), the first that passes ``check_rcrs_contig``.

    A header may carry hg19's 16,571-bp ``chrM`` beside an rCRS ``chrMT`` that holds the
    reads; the first known name alone was refused (TASKS.md B16). A candidate that fails
    the check is passed over only if no read is aligned to it (``_has_reads``): reads on
    it are reads on another mtDNA reference, and the file is refused with that contig's
    refusal even if the rCRS contig has reads too, since reads split between two mtDNA
    references cannot be read as one sample.

    Args:
        bam: Open pysam AlignmentFile
        preferred: Contig name to try first
        refuse: If no candidate is rCRS, raise (True) or return the first (False)

    Returns:
        Contig name, or None if no contig of the header can be the mtDNA

    Raises:
        InputError: If a contig is named RSRS and none is rCRS (``refuse_rsrs``)
        ValueError: The first candidate's refusal, if none is rCRS and ``refuse``; the
            refusal of a candidate holding reads, if another is rCRS
    """
    refuse_rsrs(os.fsdecode(bam.filename), bam.references)
    candidates = mtdna_candidates(_contig_lengths(bam), preferred)
    refusals = {contig: _refusal(bam, contig) for contig in candidates}
    accepted = [contig for contig in candidates if refusals[contig] is None]
    if not accepted:
        first = refusals[candidates[0]] if candidates else None
        if first is not None and refuse:
            raise first
        return candidates[0] if candidates else None
    for contig, refusal in refusals.items():
        if refusal is not None:
            _refuse_if_read(bam, contig, refusal, accepted[0])
    return accepted[0]


def _refuse_if_read(
    bam: pysam.AlignmentFile, contig: str, refusal: ValueError, rcrs_contig: str
) -> None:
    """Raise ``refusal``, extended, unless no read is aligned to the refused ``contig``
    beside the accepted ``rcrs_contig`` (``find_rcrs_contig``).

    Raises:
        ValueError: If ``contig`` holds reads, or the file has no index to tell
    """
    reads = _has_reads(bam, contig)
    if reads is None:
        # The index instruction first: the refusal's own advice (realign) is wrong when
        # the reads are on the rCRS contig only
        path = os.fsdecode(bam.filename)
        raise InputError(
            f"{path}: the file has no index: index it (samtools index) and run again. "
            f"Without one, whether any read is on {contig!r} cannot be told, so the rCRS "
            f"contig {rcrs_contig!r} beside it is not read and {contig!r} is refused: "
            f"{str(refusal).removeprefix(f'{path}: ')}"
        )
    if reads:
        raise InputError(
            f"{refusal} {contig!r} holds reads, so the rCRS contig {rcrs_contig!r} "
            "beside it is not read instead."
        )


def _refusal(bam: pysam.AlignmentFile, contig: str) -> ValueError | None:
    """Why ``check_rcrs_contig`` refuses ``contig``; None if it is rCRS."""
    try:
        check_rcrs_contig(bam, contig)
    except InputError as refusal:
        return refusal
    return None


def _has_reads(bam: pysam.AlignmentFile, contig: str) -> bool | None:
    """Whether any read is aligned to ``contig``: the index is asked for its first
    record. A CRAM is read with htslib's reference lookup off: if the index has a slice
    on the contig, decoding it without the contig's reference fails (OSError), which
    says that it holds reads. A file without an index cannot be asked: None (reading
    the whole file to find out would cost as much as a genome's worth of reads).
    """
    try:
        if not bam.is_cram:
            return next(bam.fetch(contig), None) is not None
        with _no_reference_lookup():
            return next(bam.fetch(contig), None) is not None
    except ValueError:  # pysam: fetch called on a file without an index
        return None
    except OSError:  # htslib: a CRAM slice on the contig that cannot be decoded
        return True


@cache
def rcrs_md5() -> str:
    """md5 of the bundled rCRS, upper case without line breaks: what a SAM ``@SQ M5`` tag
    holds for rCRS (c68f52674c9fb33aef52dcf399755519)."""
    return hashlib.md5(rcrs_sequence().encode()).hexdigest()


@cache
def elongated_md5(extra: int) -> str:
    """md5 of rCRS with its first ``extra`` bases appended, as an ``@SQ M5`` holds it."""
    sequence = rcrs_sequence()
    return hashlib.md5((sequence + sequence[:extra]).encode()).hexdigest()


def check_rcrs_contig(bam: pysam.AlignmentFile, contig: str) -> None:
    """Refuse an mtDNA contig that is not rCRS by its ``@SQ`` length or M5 checksum.

    Reads aligned to another mtDNA reference, such as hg19's chrM (the Yoruba sequence
    NC_001807, 16571 bp), are shifted against rCRS and would be read as thousands of
    false variants (TASKS.md A18). A contig of rCRS's length without M5 is accepted, and
    so is CircularMapper's elongated rCRS (``elongation``; TASKS.md H10), whose M5, if
    given, must be that of rCRS with its first N bases appended.

    Raises:
        ValueError: If the contig's length is neither 16569 nor 16569 + N, or its M5 is
            not rCRS's (or the elongated rCRS's); the message begins with the file's path
            (TASKS.md B17)
    """
    path = os.fsdecode(bam.filename)
    length = bam.get_reference_length(contig)
    extra = elongation(length)
    if extra > 0:
        md5 = _header_md5(bam, contig)
        if md5 and md5 != elongated_md5(extra):
            raise InputError(
                f"{path}: the mtDNA contig {contig!r} is {length} bp, rCRS and {extra} bases "
                f"more, but its M5 {md5} is not that of rCRS with its first {extra} bases "
                f"appended ({elongated_md5(extra)}), as CircularMapper's elongated reference "
                "is. Realign to rCRS: chrM of hg38, or MT of GRCh37."
            )
        return
    if extra < 0:
        raise InputError(
            f"{path}: the mtDNA contig {contig!r} is {length} bp, not {MTDNA_LENGTH} (rCRS, "
            "NC_012920). Reads aligned to another mtDNA reference, such as hg19 chrM "
            "(Yoruba, NC_001807, 16571 bp), are shifted against rCRS. Realign to rCRS: "
            "chrM of hg38, or MT of GRCh37."
        )
    md5 = _header_md5(bam, contig)
    if md5 and md5 != rcrs_md5():
        raise InputError(
            f"{path}: the mtDNA contig {contig!r} has M5 {md5}, not rCRS's {rcrs_md5()}: it "
            "is another sequence of rCRS's length. Realign to rCRS: chrM of hg38, or MT "
            "of GRCh37."
        )


def _header_md5(bam: pysam.AlignmentFile, contig: str) -> str:
    """The ``@SQ M5`` of ``contig``, lower case; empty if the header has none."""
    entries: list[dict[str, Any]] = bam.header.to_dict().get("SQ", [])
    sq = next((entry for entry in entries if entry.get("SN") == contig), {})
    return str(sq.get("M5", "")).lower()


@contextmanager
def open_alignments(
    path: str, reference: str | None = None, preferred: str | None = None
) -> Iterator[pysam.AlignmentFile]:
    """Open a BAM or CRAM for reading.

    A BAM is opened as it is (``reference`` is passed on). A CRAM's mtDNA contig is the
    first known name that passes ``check_rcrs_contig`` (``find_rcrs_contig``). It is
    decoded with ``reference`` if given, which must hold that contig by name (with
    ``reference``, a CRAM whose known contigs all fail the check is decoded on the first
    one); otherwise with the bundled rCRS under the contig's name (with its first N bases
    appended for CircularMapper's elongated contig of 16,569 + N bp), and a CRAM without
    an rCRS contig is refused. htslib's own reference lookup is off while it is open.

    Decoding with a sequence other than the file's fails in htslib with "truncated file"
    (TASKS.md B15), so the header's M5 is compared with the decoding sequence first, and
    a decoding error is raised as a ValueError naming the file (``_decoding_errors``). A
    CRAM embedding its reference is refused too if its header has an M5 and ``reference``
    differs from it, though it would decode: the header names the sequence the reads were
    aligned to. Without an M5 (a reheadered file) nothing is compared, and an embedded
    reference decodes with any ``reference``.

    Only errors raised while a record is decoded (a pysam iterator's ``__next__``) inside
    the ``with`` block are translated, so finish iterating inside the block: an iterator
    consumed after it gets htslib's raw OSError, and the temporary FASTA is gone. Read
    only the yielded handle inside the block: another damaged pysam file decoded there
    would be reported as this file's decoding error.

    Args:
        path: BAM or CRAM file
        reference: FASTA to decode a CRAM with (None: the bundled rCRS)
        preferred: mtDNA contig name to try first

    Raises:
        ValueError: For a CRAM: no mtDNA contig, none that is rCRS (no ``reference``),
            a ``reference`` without the contig or not the header's, or a file that cannot
            be decoded
    """
    cram = _cram_layout(path, reference, preferred)
    if cram is None:
        with _bam_read_errors(path):
            with pysam.AlignmentFile(path, "rb", reference_filename=reference) as bam:
                yield bam
        return
    yield from _opened_cram(path, reference, *cram)


def _cram_layout(
    path: str, reference: str | None, preferred: str | None
) -> tuple[str, str, int] | None:
    """For a CRAM, its mtDNA contig (``find_rcrs_contig``), the header's M5 of it and the
    bases its contig is elongated by; None for a BAM. Only the header is read.

    Raises:
        InputError: For a CRAM with no mtDNA contig
    """
    with _probe(path) as probe:  # header only: no record is decoded
        if not probe.is_cram:
            return None
        cram_contig = find_rcrs_contig(probe, preferred, refuse=reference is None)
        if cram_contig is None:
            raise InputError(f"No mtDNA contig in {path}; contigs: {list(probe.references)}")
        header_md5 = _header_md5(probe, cram_contig)
        extra = max(elongation(probe.get_reference_length(cram_contig)), 0)
    return cram_contig, header_md5, extra


def _opened_cram(
    path: str, reference: str | None, cram_contig: str, header_md5: str, extra: int
) -> Iterator[pysam.AlignmentFile]:
    """The CRAM opened as ``open_alignments`` says: decoded with ``reference`` or the
    bundled rCRS under ``cram_contig``, refused if that is not the header's M5.

    Raises:
        ValueError: For a decoding sequence that is not the header's (``_mismatch``), or
            as ``_require_contig`` and ``_decoding_errors``
    """
    with tempfile.TemporaryDirectory(prefix="evehap-ref-") as tmp:
        fasta = reference or _bundled_rcrs_as(cram_contig, tmp, extra)
        label = reference or "the bundled rCRS"
        fasta_md5 = _require_contig(fasta, cram_contig, path)
        if header_md5 and header_md5 != fasta_md5:
            detail = f"its header M5 is {header_md5}, {label}'s is {fasta_md5}"
            raise _mismatch(path, label, detail)
        decoding = _decoding_errors(path, label, bool(header_md5))
        with _no_reference_lookup(), decoding:
            with pysam.AlignmentFile(path, "rc", reference_filename=fasta) as cram:
                yield cram


#: What to do about an alignment file that is cut short or damaged (TASKS.md M7)
REMAKE_FILE = "copy or make the file again"


@contextmanager
def _probe(path: str) -> Iterator[pysam.AlignmentFile]:
    """Open ``path``'s header with htslib silenced (its log goes to stderr whatever -q
    says), and say in plain words why a file that is not a BAM or CRAM cannot be opened
    (TASKS.md B12). An error with an errno (no permission, a directory) is the file
    system's, and is raised as it is.

    Raises:
        ValueError: If htslib cannot read the file's header
    """
    try:
        with htslib_silenced(), _no_dealloc_report():
            handle = pysam.AlignmentFile(path, "r")
    except (OSError, ValueError) as e:
        if isinstance(e, OSError) and e.errno is not None:
            raise
        if TRUNCATED in str(e):
            raise InputError(
                f"{path}: the file is truncated: it has no end-of-file marker; {REMAKE_FILE}"
            ) from e
        raise InputError(
            f"{path}: not a BAM or CRAM alignment file, or its header is damaged or "
            f"truncated; check it with samtools quickcheck {shlex.quote(path)}, and give a BAM "
            "or CRAM file"
        ) from e
    with handle:
        yield handle


@contextmanager
def _no_dealloc_report() -> Iterator[None]:
    """Drop the error pysam raises freeing an AlignmentFile it failed to open (a
    BAM cut inside its header but given an end-of-file marker printed "OSError: ...
    Closing failed", "Exception ignored in: ... AlignmentFile.__dealloc__" and a
    traceback before the plain message). Cython prints such an error twice: through
    sys.excepthook, then sys.unraisablehook. The opening error itself is raised; any
    other unraisable error is reported as before.

    The hooks are the process's: one thread swaps them at a time (_HOOKS_LOCK), so two
    threads opening BAMs at once cannot leave them replaced for good, and they drop
    only what the opening thread reports."""
    with _HOOKS_LOCK:
        previous_unraisable, previous_except = sys.unraisablehook, sys.excepthook
        opening = threading.get_ident()

        def unraisable_hook(unraisable: Any) -> None:
            ours = threading.get_ident() == opening
            if not ours or PYSAM_DEALLOC not in repr(unraisable.object):
                previous_unraisable(unraisable)

        def except_hook(kind: Any, value: BaseException, tb: Any) -> None:
            if threading.get_ident() != opening or not isinstance(value, OSError):
                previous_except(kind, value, tb)

        sys.unraisablehook, sys.excepthook = unraisable_hook, except_hook
        try:
            yield
        finally:
            sys.unraisablehook, sys.excepthook = previous_unraisable, previous_except


@contextmanager
def _bam_read_errors(path: str) -> Iterator[None]:
    """Keep htslib silent while a BAM is read, and say in plain words that its body is
    damaged. htslib stops at a damaged block as if the reads ended, and pysam
    raises only on closing, with a stray errno ("Closing failed: No such file or
    directory"): an OSError raised inside pysam is that, and is raised as a ValueError
    naming how many reads could be read. Errors the caller raises pass through.

    Raises:
        ValueError: If pysam fails while reading or closing the file
    """
    with htslib_silenced():  # _readable_reads too
        try:
            yield
        except OSError as e:
            if not _raised_in_pysam(e):
                raise
            reads = _readable_reads(path)
            raise InputError(
                f"{path}: the file is damaged or cut short after {reads:,} reads, or its "
                "index does not match it; make the index again with samtools index "
                f"{shlex.quote(path)}, or {REMAKE_FILE}"
            ) from e


def _raised_in_pysam(error: BaseException) -> bool:
    """Whether ``error``'s innermost frame is in pysam, not the caller's code."""
    frames = traceback.extract_tb(error.__traceback__)
    return bool(frames) and PYSAM_FRAME in frames[-1].filename.replace(os.sep, "/")


def _readable_reads(path: str) -> int:
    """How many reads of the BAM at ``path`` htslib reads, in file order, before it
    stops (htslib silenced by the caller)."""
    count = 0
    try:
        with pysam.AlignmentFile(path, "rb") as bam:
            for _ in bam.fetch(until_eof=True):
                count += 1
    except (OSError, ValueError):  # the damage itself, met again: the count stands
        pass
    return count


def _mismatch(path: str, label: str, detail: str) -> InputError:
    """The error for a CRAM that ``label`` cannot decode. The command line decodes every
    CRAM with the bundled rCRS (elongated as the contig is), so a CRAM written against
    another sequence is realigned, not decoded with that sequence."""
    return InputError(
        f"Cannot decode CRAM {path}: the reference ({label}) does not match the one the file "
        f"was written with ({detail}), or the file is damaged. eveHap reads rCRS coordinates "
        "only: realign it to rCRS or to CircularMapper's elongated rCRS."
    )


def _raised_decoding(error: BaseException) -> bool:
    """Whether ``error`` was raised while pysam decoded a record (its innermost frame is
    a pysam iterator's ``__next__``), not by pysam opening another file or by the
    caller's own code in the ``with`` block."""
    frames = traceback.extract_tb(error.__traceback__)
    if not frames:
        return False
    innermost = frames[-1]
    in_pysam = PYSAM_FRAME in innermost.filename.replace(os.sep, "/")
    return in_pysam and innermost.name.endswith(PYSAM_DECODING_METHOD)


@contextmanager
def _decoding_errors(path: str, label: str, header_checked: bool) -> Iterator[None]:
    """Raise a decoding error from pysam (an OSError, or a ValueError chained from one) as
    a ValueError naming the file. With the header's M5 checked against the decoding FASTA
    the reference is known to be right, so the file is damaged; without one it may be
    either. Errors the caller raises in the block, and pysam errors raised outside record
    decoding (``_raised_decoding``), pass through unchanged."""
    try:
        yield
    except (OSError, ValueError) as e:
        cause = e if isinstance(e, OSError) else e.__cause__
        if not isinstance(cause, OSError) or not _raised_decoding(cause):
            raise
        if not header_checked:
            detail = "decoding failed; the header has no M5"
            raise _mismatch(path, label, detail) from e
        raise InputError(
            f"Cannot decode CRAM {path}: the file is damaged or truncated (its header M5 "
            f"matches {label}, so the reference is right): {cause}"
        ) from e


def _bundled_rcrs_as(contig: str, directory: str, extra: int = 0) -> str:
    """The bundled rCRS written as a FASTA (and .fai) whose sequence is named ``contig``;
    with ``extra``, followed by its own first ``extra`` bases, as CircularMapper's
    elongated rCRS is (``contigs.elongation``; its M5 is ``elongated_md5(extra)``)."""
    fasta = os.path.join(directory, "rCRS.fa")
    sequence = rcrs_sequence()
    with open(fasta, "w") as handle:
        handle.write(f">{contig}\n{sequence}{sequence[:extra]}\n")
    pysam.faidx(fasta)
    return fasta


def _require_contig(fasta: str, contig: str, path: str) -> str:
    """md5 of ``contig`` in ``fasta`` (upper case, as ``@SQ M5``); refuse a FASTA that
    cannot decode ``contig`` of the CRAM at ``path``."""
    try:
        with pysam.FastaFile(fasta) as handle:
            names = list(handle.references)
            sequence = handle.fetch(contig).upper() if contig in names else ""
    except (OSError, ValueError) as e:
        raise InputError(f"Cannot read the reference {fasta} to decode CRAM {path}: {e}") from e
    if contig not in names:
        raise InputError(
            f"Cannot decode CRAM {path}: the reference {fasta} has no sequence named "
            f"{contig!r} (it has {names[:5]}). Give reference_path a FASTA whose rCRS "
            f"sequence is named {contig!r}, or leave it out to use the bundled rCRS."
        )
    return hashlib.md5(sequence.encode()).hexdigest()


@contextmanager
def _no_reference_lookup() -> Iterator[None]:
    """REF_PATH and REF_CACHE point at an empty directory for the block (``_LookupOverride``)."""
    _LOOKUP_OVERRIDE.acquire()
    try:
        yield
    finally:
        _LOOKUP_OVERRIDE.release()


def is_counted_base(read: pysam.AlignedSegment, query_position: int) -> bool:
    """Whether the base at ``query_position`` of ``read`` is at MIN_BASE_QUALITY or above
    (a read without qualities has every base counted, as in the adapter)."""
    qualities = read.query_qualities
    return qualities is None or qualities[query_position] >= MIN_BASE_QUALITY
