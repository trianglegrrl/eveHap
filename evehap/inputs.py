"""Read and classify each input file given to ``evehap classify``.

The adapter for a format (detected by ``evehap.formats``), and the per-file classification with its
progress lines on stderr. Moved out of ``evehap.cli``, which re-exports ``detect_format``
and ``get_adapter``.
"""

from collections.abc import Iterator, Sequence
from dataclasses import replace
from pathlib import Path
from typing import Any, NamedTuple

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.base import SampleProfile
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.hsd import HSD_FORMAT, HSDAdapter
from evehap.adapters.hsd_guidance import UNALIGNED
from evehap.adapters.hsd_unaligned import unaligned_notes
from evehap.adapters.microarray import MicroarrayAdapter
from evehap.adapters.samples import describe_error
from evehap.adapters.vcf import VCFAdapter
from evehap.adapters.vcf_coverage import read_callable_bed
from evehap.core.classifier import Classifier
from evehap.core.damage import DamageFilter
from evehap.core.library_fit import CANNOT_TELL, fit_library
from evehap.core.profile import AlleleProfile
from evehap.debug import echo_traceback
from evehap.errors import InputError, OptionError
from evehap.formats import SAM, UNKNOWN, detect_format
from evehap.messages import say
from evehap.output.result import (
    HaplogroupResult,
    as_typed_line,
    damage_text,
    format_confidence,
)
from evehap.resources import RCRS_FASTA, RSRS_FASTA

# Warning code: the damage fits the other library type than --library-type (TASKS.md H6)
LIBRARY_MISMATCH = "LIBRARY_MISMATCH"

# The bundled rCRS, used when no reference path is given, and the bundled RSRS FASTA
BUNDLED_REFERENCE = RCRS_FASTA
BUNDLED_RSRS = RSRS_FASTA


#: Formats with one sample per file: --sample-id, which picks one sample of a VCF, HSD or
#: FASTA, has nothing to pick in them (TASKS.md B3)
SINGLE_SAMPLE_FORMATS = ("bam", "microarray")


def run_apart(input_files: Sequence[str], which: str) -> str:
    """What a refusal adds for a batch of several inputs (TASKS.md M6): the inputs that can
    use the option (``which``) may be classified in a run of their own. Empty for one input,
    where leaving the option out is the only fix."""
    return f", or classify the {which} in a run of their own" if len(input_files) > 1 else ""


def refuse_sample_id(sample_id: str | None, input_files: Sequence[str], input_format: str) -> None:
    """Refuse --sample-id (when given) if any input has one sample per file: it was
    ignored for them. An input whose format is unknown gets its failed row instead.

    Raises:
        OptionError: Naming the first such input and its format
    """
    for input_file in input_files if sample_id is not None else ():
        fmt = input_format if input_format != "auto" else detect_format(input_file)
        if fmt in SINGLE_SAMPLE_FORMATS:
            raise OptionError(
                f"--sample-id picks one sample of a multi-sample VCF, HSD or FASTA; "
                f"{as_typed_line(input_file)} is {fmt}, which has one sample per file; "
                f"leave --sample-id out{run_apart(input_files, 'VCF, HSD and FASTA files')}"
            )


def refuse_include_filtered(
    include_filtered: bool, input_files: Sequence[str], input_format: str
) -> None:
    """Refuse --include-filtered (when given) if any input is not a VCF: no other format
    has a FILTER column, so it was ignored for them (TASKS.md M6). An input whose format
    is unknown gets its failed row instead.

    Raises:
        OptionError: Naming the first such input and its format
    """
    for input_file in input_files if include_filtered else ():
        fmt = input_format if input_format != "auto" else detect_format(input_file)
        if fmt not in ("vcf", UNKNOWN, SAM):
            raise OptionError(
                "--include-filtered reads a VCF's records whose FILTER is not PASS; "
                f"{as_typed_line(input_file)} is {fmt}, which has no FILTER column, so it "
                "would do nothing; leave --include-filtered out"
                f"{run_apart(input_files, 'VCFs')}"
            )


def refuse_notation(notation: str | None, input_files: Sequence[str], input_format: str) -> None:
    """Refuse --notation (when given) if any input is not an HSD file: no other format is
    written in either notation, so it would do nothing (TASKS.md B23). An input whose
    format is unknown gets its failed row instead.

    Raises:
        OptionError: Naming the first such input and its format
    """
    for input_file in input_files if notation is not None else ():
        fmt = input_format if input_format != "auto" else detect_format(input_file)
        if fmt not in ("hsd", UNKNOWN, SAM):
            raise OptionError(
                "--notation says how an HSD file's polymorphisms are read; "
                f"{as_typed_line(input_file)} is {fmt}, which is not written in either "
                "notation, so it would do nothing; leave --notation out"
                f"{run_apart(input_files, 'HSD files')}"
            )


def check_callable_bed(
    callable_bed: str | None, input_files: Sequence[str], input_format: str
) -> frozenset[int] | None:
    """The positions of --callable-bed (None when not given), read once for the run;
    refused if it cannot be read as one, or any input is not a VCF, which alone it
    applies to (TASKS.md H1).

    Raises:
        OptionError: If the BED cannot be read or holds no mtDNA interval (naming
            --callable-bed), or naming the first input that is not a VCF and its format
    """
    if callable_bed is None:
        return None
    for input_file in input_files:
        fmt = input_format if input_format != "auto" else detect_format(input_file)
        if fmt != "vcf":
            raise OptionError(
                "--callable-bed states which positions a VCF's calls cover; "
                f"{as_typed_line(input_file)} is {fmt}; leave --callable-bed out for it"
                f"{run_apart(input_files, 'VCFs')}"
            )
    try:
        return read_callable_bed(callable_bed)
    except (OSError, InputError) as e:
        raise OptionError(as_typed_line(str(e)), param_hint="--callable-bed") from e


def get_adapter(
    format_name: str,
    sample_id: str | None = None,
    include_filtered: bool = False,
    bam_options: dict[str, Any] | None = None,
    callable_positions: frozenset[int] | None = None,
    notation: str | None = None,
):
    """Get the appropriate adapter for a format. Every input is read against the bundled
    rCRS, and a CRAM is decoded with it under the CRAM's own contig name.

    Args:
        format_name: Format name
        sample_id: The one sample to read from a multi-sample file (VCF, HSD, FASTA);
            None reads every sample
        include_filtered: VCF only: read records whose FILTER is not PASS
        bam_options: BAM only: BAMAdapter keyword arguments (min_depth,
            min_major_fraction)
        callable_positions: VCF only: the positions the calls cover (a callable-regions
            BED, ``read_callable_bed``)
        notation: HSD only: the convention its polymorphisms are read by (``--notation``)

    Returns:
        InputAdapter instance
    """
    if format_name == "bam":
        return BAMAdapter(**(bam_options or {}))
    elif format_name == "vcf":
        return VCFAdapter(
            reference_path=str(BUNDLED_REFERENCE),
            sample_id=sample_id,
            include_filtered=include_filtered,
            callable_positions=callable_positions,
        )
    elif format_name == "fasta":
        return FASTAAdapter(reference_path=str(BUNDLED_REFERENCE), sample_id=sample_id)
    elif format_name == "hsd":
        return HSDAdapter(sample_id=sample_id, notation=notation)
    elif format_name == "microarray":
        return MicroarrayAdapter()
    elif format_name == SAM:
        raise InputError(SAM_REFUSAL)
    else:
        raise InputError(f"Unknown format: {format_name}")


#: Why a SAM file is not read: reads are fetched by region, which needs an index
SAM_REFUSAL = (
    "a SAM file cannot be indexed, so its reads cannot be fetched; convert it to an "
    "indexed BAM: samtools sort -o reads.bam reads.sam && samtools index reads.bam"
)

#: Why a file whose format cannot be told is not read
UNKNOWN_FORMAT = (
    "cannot tell its format: not BAM/CRAM, VCF, FASTA, HSD or a genotyping array export; "
    "give --format if it is one of them"
)

#: What ``fit_library`` raises for a file it cannot fit: missing or unreadable (OSError,
#: pysam's included), not alignments, no rCRS contig or not decodable (InputError)
FIT_ERRORS = (OSError, InputError)

#: What a file that cannot be read raises: missing or unreadable (OSError, pysam's
#: included), or refused by its reader (InputError, TASKS.md B10). Any other exception
#: from a file, a plain ValueError included, is a bug, and its row says "unexpected
#: error" (``describe_error``)
FILE_ERRORS = (OSError, InputError)


class Run(NamedTuple):
    """The rows of a ``classify`` run, and where it was interrupted (TASKS.md B6)."""

    results: list[HaplogroupResult]
    #: The input being read when Ctrl-C came (None if the run finished)
    interrupted_at: str | None
    #: Inputs not finished: the one interrupted and those not reached
    not_finished: int


def classify_inputs(
    input_files: Sequence[str],
    input_format: str,
    adapter_args: tuple,
    classifier: Classifier,
    dmg_filter: DamageFilter | None,
    quiet: bool,
    workers: int = 1,
) -> Run:
    """Classify every input in order. Ctrl-C stops the run but keeps every row finished
    before it, the samples already classified of the input being read included. With
    ``workers`` above 1 the inputs are read and classified by that many processes
    (``evehap.worker_run``); the rows and stderr are those of one worker."""
    results: list[HaplogroupResult] = []
    if workers > 1:
        return _classify_with_workers(
            input_files, input_format, adapter_args, classifier, dmg_filter, quiet, workers
        )
    for done, path in enumerate(input_files):
        try:
            for result in file_results(
                path, input_format, adapter_args, classifier, dmg_filter, quiet
            ):
                results.append(result)
        except KeyboardInterrupt:
            return Run(results, path, len(input_files) - done)
    return Run(results, None, 0)


def _classify_with_workers(
    input_files: Sequence[str],
    input_format: str,
    adapter_args: tuple,
    classifier: Classifier,
    dmg_filter: DamageFilter | None,
    quiet: bool,
    workers: int,
) -> Run:
    """``classify_inputs`` with a pool of ``workers`` processes."""
    from evehap import workers as pool  # the pool's modules: only when asked
    from evehap.worker_run import RunOptions, run_rows

    options = RunOptions(
        input_format, adapter_args, dmg_filter, quiet, workers, pool.frozen_classifier(classifier)
    )
    results: list[HaplogroupResult] = []
    at = 0
    try:
        for at, row in run_rows(input_files, options, classifier):
            if row is not None:
                results.append(replace(row, input=input_files[at]))
    except KeyboardInterrupt:
        return Run(results, input_files[at], len(input_files) - at)
    return Run(results, None, 0)


def classify_file(
    input_file: str,
    input_format: str,
    adapter_args: tuple,
    classifier: Classifier,
    dmg_filter: DamageFilter | None,
    quiet: bool,
) -> list[HaplogroupResult]:
    """Every row of one input file (``file_results``)."""
    return list(file_results(input_file, input_format, adapter_args, classifier, dmg_filter, quiet))


def file_results(
    input_file: str,
    input_format: str,
    adapter_args: tuple,
    classifier: Classifier,
    dmg_filter: DamageFilter | None,
    quiet: bool,
    workers: int = 1,
    frozen: bytes | None = None,
) -> Iterator[HaplogroupResult]:
    """Classify every sample of one input file, in file order (TASKS.md B3), one row at
    a time; every row's ``input`` is ``input_file`` as given. With ``frozen`` (the
    classifier for worker processes, ``evehap.workers.frozen_classifier``) and ``workers``
    above 1, by a pool (``evehap.worker_run``).

    A sample that cannot be read gets a failed row (status error, TASKS.md B6) naming the
    file and the sample; the others are classified. A file that cannot be read stops
    there with a failed row without a sample id; the samples already classified are kept.
    Every reason also goes to stderr, under -q too.
    """
    if workers > 1 and frozen is not None:
        from evehap.worker_run import RunOptions, run_rows

        options = RunOptions(input_format, adapter_args, dmg_filter, quiet, workers, frozen)
        for _, row in run_rows([input_file], options, classifier):
            if row is not None:
                yield replace(row, input=input_file)
        return
    rows = _file_rows(input_file, input_format, adapter_args, classifier, dmg_filter, quiet)
    for row in rows:
        yield replace(row, input=input_file)


def _file_rows(
    input_file: str,
    input_format: str,
    adapter_args: tuple,
    classifier: Classifier,
    dmg_filter: DamageFilter | None,
    quiet: bool,
) -> Iterator[HaplogroupResult]:
    """The rows of ``file_results``, before their ``input`` is set, read and classified
    here: by the one process of a run, or by a worker given the whole file."""
    say_start(input_file, quiet)
    unreadable = not_a_file(input_file)  # before htslib, which would log its own line
    if unreadable is not None:
        yield _failed("", f"{input_file}: {unreadable}")
        return
    try:
        fmt = input_format if input_format != "auto" else detect_format(input_file)
        if fmt == UNKNOWN:
            yield _failed("", f"{input_file}: {UNKNOWN_FORMAT}")
            return
        adapter = get_adapter(fmt, *adapter_args)
        say_notes(adapter, input_file)
        noted: frozenset = frozenset()
        for sample in adapter.extract_profiles(input_file, damage_filter=dmg_filter):
            noted = _warn_once(sample.notes, noted)
            yield _classify_sample(input_file, sample, classifier, dmg_filter, quiet)
    except Exception as e:  # the file: FILE_ERRORS are bad inputs, others bugs
        yield file_failure(input_file, e)


def say_start(input_file: str, quiet: bool) -> None:
    """The line that opens a file's progress."""
    if not quiet:
        say(f"Processing: {as_typed_line(input_file)}")


def say_notes(adapter: Any, input_file: str) -> None:
    """The file's own warnings (``file_notes``), under -q too: no row records them."""
    for note in adapter.file_notes(input_file):
        say(f"  Warning: {as_typed_line(note)}")


def file_failure(input_file: str, error: Exception) -> HaplogroupResult:
    """The failed row of a file that raised ``error`` while it was read, with its line
    on stderr."""
    reason = file_error_reason(error)
    return _failed("", reason if input_file in reason else f"{input_file}: {reason}")


def not_a_file(input_file: str) -> str | None:
    """Why ``input_file`` is not read: a directory, or not a regular file (a named pipe
    or a device would block a reader waiting for data); None for a file. eveHap does not
    read standard input."""
    path = Path(input_file)
    if path.is_dir():
        return "is a directory, not an input file; give the files in it"
    if not path.is_file():
        return (
            "not a regular file (a pipe, socket or device); save the data to a file and "
            "give that"
        )
    return None


def _warn_once(notes: Sequence[str], noted: frozenset) -> frozenset:
    """Print each of ``notes`` not in ``noted`` (under -q too: no row records it); the
    notes printed so far."""
    for note in notes:
        if note not in noted:
            say(f"  Warning: {as_typed_line(note)}")
    return noted | frozenset(notes)


def file_error_reason(error: Exception) -> str:
    """Why a file could not be read, in plain words (TASKS.md B12): an OSError's own
    reason without "[Errno N]" and the path quoted again, a file that is not UTF-8 text
    said so; any other as ``describe_error`` gives it."""
    if isinstance(error, UnicodeDecodeError):
        echo_traceback(error)
        return f"not a text file: byte {error.start} is not UTF-8"
    if isinstance(error, OSError) and error.strerror:
        echo_traceback(error)
        return f"cannot be read: {error.strerror}"
    return describe_error(error, FILE_ERRORS)


def _failed(sample_id: str, message: str) -> HaplogroupResult:
    """The failed row for ``sample_id``, with ``message`` on stderr."""
    say(f"  Error: {as_typed_line(message)}")
    return HaplogroupResult.failed(sample_id, message)


def _classify_sample(
    input_file: str,
    sample: SampleProfile,
    classifier: Classifier,
    dmg_filter: DamageFilter | None,
    quiet: bool,
) -> HaplogroupResult:
    """Classify one sample of ``input_file``, or its failed row if it could not be read
    or classified. An exception while classifying fails this sample only (TASKS.md B3);
    not being a bad input, it is reported as an unexpected error."""
    error = sample.error
    if sample.profile is not None:
        try:
            return _classified(input_file, sample.profile, classifier, dmg_filter, quiet)
        except Exception as e:  # per sample: the others go on
            error = describe_error(e)
    # Quoted as it is: an id is already shown readable (a FASTA byte as \xff), and repr
    # would double its backslash
    return _failed(sample.sample_id, f"{input_file}: sample '{sample.sample_id}': {error}")


def _classified(
    input_file: str,
    profile: AlleleProfile,
    classifier: Classifier,
    dmg_filter: DamageFilter | None,
    quiet: bool,
) -> HaplogroupResult:
    """The classified row of one sample's profile, with its progress lines."""
    result = classifier.classify(profile)
    if profile.source_format == HSD_FORMAT:
        result = _warned_of_unaligned(input_file, profile, classifier, result)
    if dmg_filter is not None:
        result = warn_on_library_mismatch(input_file, dmg_filter.library, result, quiet)
    if not quiet:
        _echo_result(result)
    return result


def _warned_of_unaligned(
    input_file: str, profile: AlleleProfile, classifier: Classifier, result: HaplogroupResult
) -> HaplogroupResult:
    """``result``, or, when the HSD line writes an insertion or deletion another way than
    the tree writes the same bases, a copy with HSD_UNALIGNED_INDEL and a line on stderr
    for each such place (under -q too, as the line's other notes). The line is not
    re-aligned and the call is the one already made (TASKS.md B23, R-306)."""
    notes = unaligned_notes(input_file, profile, classifier)
    if not notes:
        return result
    for note in notes:
        say(f"  Warning: {as_typed_line(note)}")
    return replace(result, warnings=[*result.warnings, UNALIGNED])


def _echo_result(result: HaplogroupResult) -> None:
    """The per-sample progress lines: the damage filter's count and the call."""
    damage_line = damage_text(result)
    if damage_line:
        say(damage_line)
    say(
        f"  → {as_typed_line(result.haplogroup)} "
        f"(score: {format_confidence(result.confidence)}, quality: {result.quality})"
    )


def warn_on_library_mismatch(
    path: str, library: str, result: HaplogroupResult, quiet: bool
) -> HaplogroupResult:
    """``result``, or, when the damage fits the other library type, a copy with
    LIBRARY_MISMATCH added and, unless ``quiet``, a line on stderr saying so (TASKS.md
    H6). A warning only: the filter keeps the library it was given, and a fit that cannot tell says nothing. Like the other per-sample lines
    (the call, the damage filter's count) the stderr line follows -q; the code stays in
    the result, as BACKED_OFF and the other QC codes do. A fit that could not be measured
    is reported whatever -q says: nothing else records it. A fit that fails on the file
    (FIT_ERRORS) is caught here: the sample is already classified, and the outer handler
    would drop its call. Any other exception is a bug and fails the sample."""
    try:
        fitted = fit_library(path).verdict
    except FIT_ERRORS as e:  # advisory pass: the note names the file, sample and error
        reason = str(e) or type(e).__name__
        shown = as_typed_line(f"{path}: {result.sample_id}: library fit not measured: {reason}")
        say(f"  Warning: {shown}")
        return result
    if fitted in (CANNOT_TELL, library):
        return result
    mismatched = replace(result, warnings=[*result.warnings, LIBRARY_MISMATCH])
    if quiet:
        return mismatched
    say(
        f"  Warning: {as_typed_line(result.sample_id)}: the damage fits a {fitted} library, not "
        f"--library-type {library}; filtered as {library} (see evehap damage)"
    )
    return mismatched
