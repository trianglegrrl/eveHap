"""Command-line interface for eveHap.

Provides a simple CLI for haplogroup classification from various input formats.
"""

import json
import os
import sys
import warnings
from contextlib import contextmanager
from dataclasses import replace
from pathlib import Path
from typing import (
    Any,
    Dict,
    FrozenSet,
    Iterable,
    Iterator,
    List,
    NamedTuple,
    NoReturn,
    Optional,
    Sequence,
    Tuple,
)

import click

from evehap import __version__
from evehap.adapters.bam import DEFAULT_MIN_DEPTH
from evehap.adapters.base import InputAdapter
from evehap.adapters.vcf_calls import MIN_MAJOR_ALLELE_FRACTION
from evehap.core.classifier import Classifier, check_method
from evehap.core.damage import DamageFilter
from evehap.core.library import DOUBLE_STRANDED, LIBRARY_TYPES
from evehap.core.library_fit import measure_libraries
from evehap.core.phylotree import Phylotree, UnweightedTreeWarning
from evehap.core.profile import AlleleProfile
from evehap.core.reported import DEFAULT_TOP_N
from evehap.core.roots import (
    RootNotInferredError,
    RootSequenceError,
    rcrs_sequence,
    rsrs_root_sequence,
)
from evehap.debug import DEBUG_OPTION, DebugGroup, echo_traceback
from evehap.downloads import (  # noqa: F401 - re-exported, as before the move
    DOWNLOAD_RESOURCES,
    download,
    get_resource_path,
    pinned_mismatch,
)
from evehap.errors import InputError, ReferenceDataError
from evehap.exit_codes import EXIT_INPUT_FAILED, EXIT_INTERRUPTED, EXIT_REFERENCE_DATA
from evehap.formats import FORMAT_CHOICES
from evehap.inputs import (  # noqa: F401 - re-exported, as before the move
    BUNDLED_RSRS,
    FILE_ERRORS,
    LIBRARY_MISMATCH,
    SINGLE_SAMPLE_FORMATS,
    Run,
    check_callable_bed,
    classify_file,
    classify_inputs,
    detect_format,
    file_error_reason,
    get_adapter,
    not_a_file,
    refuse_sample_id,
)
from evehap.notice import bundled_sources
from evehap.output import damage_report
from evehap.output.output_path import check_output_path, same_file, write_output
from evehap.output.provenance import Provenance, reference_name, run_provenance
from evehap.output.result import (
    STATUS_ERROR,
    HaplogroupResult,
    as_typed_line,
    backoff_text_lines,
    coverage_text,
    damage_text,
    finite_json,
    format_confidence,
    format_depth,
    one_line,
    second_haplotype_text,
)
from evehap.reference_fasta import ReferenceRefused, rcrs_name
from evehap.resources import (  # noqa: F401 - re-exported, as before the move (TASKS.md I1)
    DATA_DIR,
    PACKAGE_DIR,
    TREE_TYPES,
)
from evehap.skill_install import install_skill

# Legacy aliases for backwards compatibility (cast to Path for type safety)
BUNDLED_TREE_RSRS: Path = Path(TREE_TYPES["rsrs"]["tree"])
BUNDLED_TREE_RCRS: Path = Path(TREE_TYPES["rcrs"]["tree"])
BUNDLED_REFERENCE: Path = Path(TREE_TYPES["rcrs"]["reference"])
DEFAULT_WEIGHTS: Path = Path(TREE_TYPES["rsrs"]["weights"])

#: The bundled tree used without --tree-type (TASKS.md D1, owner decision 2026-12-02)
DEFAULT_TREE_TYPE = "rcrs"

#: The --tree-type of a mitoLeaf JSON tree (TASKS.md A9): not bundled, so it needs
#: --tree, a .json file (``evehap download`` fetches it); scored without weights, because
#: the bundled weights belong to the bundled trees. A .json --tree without --tree-type is
#: read as this type; with rcrs or rsrs it is refused, as is any other file with this type
MITOLEAF_TREE_TYPE = "mitoleaf"

#: Tree file suffixes ``info`` reads as trees, and the format each names
TREE_SUFFIXES = {".xml": "PhyloTree XML", ".json": "mitoLeaf JSON"}

#: --root: the root sequence a --tree XML file is read from, in place of inferring it
ROOT_CHOICES = {"rcrs": rcrs_sequence, "rsrs": rsrs_root_sequence}
#: Added to the error of a tree whose root could not be inferred
ROOT_HINT = "pass --root rcrs or --root rsrs to state the tree's root"

#: Added to the error of a tree that is not JSON and cannot be read
TREE_FORMATS_HINT = "a tree must be a PhyloTree XML file or an eveHap (mitoLeaf) JSON file"

#: What loading a tree (``classify``, ``info``) raises for a file that is not one:
#: the loaders say what is wrong as a TreeError, an InputError (not XML or JSON, another
#: root or shape, a bad name or poly); an OSError from a file they cannot read, a
#: UnicodeDecodeError from a weights file that is not text; RecursionError from nodes
#: nested deeper than Python's recursion goes. A plain ValueError is a bug (B10)
TREE_INFO_ERRORS = (InputError, UnicodeDecodeError, OSError, RecursionError)
#: What ``info`` says of a tree nested deeper than Python's recursion goes
TOO_DEEP = "the tree is nested too deeply to read"

#: What to do about a --tree file that cannot be used
TREE_FIX = "give another --tree, or leave --tree out to use the bundled tree"
#: What to do about a --tree path that does not exist
TREE_NOT_FOUND_FIX = (
    "give the path of a PhyloTree XML or mitoLeaf JSON tree, or leave --tree out to use "
    "the bundled tree"
)
#: What to do about a file ``info`` cannot read as a tree
INFO_TREE_FIX = "check the file, or give another tree"
#: What to do about a mitoLeaf --tree file that cannot be read
MITOLEAF_TREE_FIX = (
    "evehap download fetches the pinned mitoLeaf tree; or leave --tree out to use the "
    "bundled tree"
)

#: Said after a bundled file that is missing
INCOMPLETE_INSTALLATION = "the installation is incomplete: reinstall evehap"

#: --reference's help, on classify and info
REFERENCE_HELP = (
    "Deprecated, to be removed in 2.0: it changes nothing, as every input is read, and a "
    "CRAM decoded, with the bundled rCRS. A FASTA given must hold the rCRS (alone, among "
    "other sequences as chrM or MT, or elongated as CircularMapper writes it), else exit 2. "
    "rcrs names the bundled rCRS"
)
#: Printed when --reference is given, under -q too: it is a warning, not progress
REFERENCE_DEPRECATED = (
    "Warning: --reference is deprecated and will be removed in 2.0: every input is read "
    "against the bundled rCRS (CRAM too), so it changes nothing; leave it out"
)

#: How damage's errors begin
COULD_NOT_ESTIMATE = "could not estimate damage"
#: What to do about a --reference that cannot be found or read
REFERENCE_FIX = "leave --reference out, as every input is read against the bundled rCRS"

#: A gzip file's first bytes: a reference compressed with gzip, not bgzip, cannot be indexed
GZIP_MAGIC = b"\x1f\x8b"
#: The gzip header byte of flags, and the flag for an extra field (RFC 1952)
GZIP_FLAGS = 3
GZIP_FEXTRA = 0x04
#: Where bgzip's extra subfield id sits, and what it is (SAM specification, BGZF)
BGZF_SUBFIELD = slice(12, 14)
BGZF_ID = b"BC"
BGZF_HEADER_BYTES = 14
#: What to do with an unindexed reference whose directory cannot be written
NO_INDEX = (
    "its directory cannot be written, so its index (.fai) cannot be made: run samtools "
    "faidx on it where the directory is writable, or copy it to a writable directory"
)
#: What to do with a gzip, not bgzip, reference
NOT_BGZIP = (
    "a gzip-compressed FASTA must be compressed with bgzip to be indexed: compress it with "
    "bgzip, or decompress it"
)

#: What reading the reference FASTA raises: pysam cannot open or index it (OSError,
#: ValueError) or it holds no sequence (IndexError) (TASKS.md B10)
REFERENCE_ERRORS = (OSError, ValueError, IndexError)


#: ``evehap classify --help``, kept out of the function so that it stays short
CLASSIFY_HELP = """Classify the mtDNA haplogroup of each sample.

    --tree-type chooses the tree:

    \b
      - rcrs (default): PhyloTree 17 Forensic Update, rooted at rCRS, as in
        Haplogrep 3
      - rsrs: PhyloTree Build 17, rooted at RSRS
      - rcrs17: PhyloTree Build 17, rooted at rCRS
      - mitoleaf: a mitoLeaf JSON tree given with --tree (evehap download
        fetches it), scored without weights. A .json --tree is read as
        mitoleaf when --tree-type is not given

    Examples:

    \b
        # Modern DNA, the rCRS tree
        evehap classify sample.bam

    \b
        # Ancient DNA, the RSRS tree, damage filtering
        evehap classify ancient.bam --tree-type rsrs --damage-filter

    \b
        # One sample of a multi-sample VCF
        evehap classify population.vcf.gz --sample-id NA12878

    \b
        # A custom PhyloTree XML tree, scored with the rcrs weights
        evehap classify sample.bam --tree ./custom_tree.xml

    Every sample of every input gets a row. status is ok when the sample was
    classified (an NA call counts) and error when the input or sample could not be
    read or classified; error then says why. tree names the tree: rcrs, rsrs, or
    the --tree path as given.

    score (confidence in JSON) is in [0, 1] and is not a probability. It is the
    Kulczynski similarity of the sample to the call, or, for a call backed off to an
    ancestor, the share of the call's own observed branch sites seen as expected;
    below 50% coverage it is scaled down. quality is read from the printed score: high at 0.9
    or more, medium at 0.7 or more, low below. A backed-off call, a root partly
    shown, or a call resting only on hotspot sites scores at most 0.899 and is never
    high. call_status and the path_ and branch_ counts say what the call rests on.
    coverage is the share of the 16,569 rCRS positions the input gives a base or
    deletion for. It is empty for a plain VCF, which does not say; a gVCF's
    reference blocks, or --callable-bed, measure it.

    In an HSD file a line starting with # is a comment, so a sample id must not
    start with #.

    \b
    Exit codes:
      0    every input and sample classified (an NA call is classified)
      1    at least one input or sample could not be read or classified, or an
           unexpected error (evehap --debug classify ... prints its traceback)
      2    usage error, among them an input path that does not exist or cannot
           be read
      3    the tree or the reference cannot be found or read
      130  interrupted
      141  the output pipe was closed early (as by | head)
"""


def _validate_method(ctx: click.Context, param: click.Parameter, value: str) -> str:
    """Accept METHODS; say why ``traversal`` is refused (TASKS.md A5)."""
    try:
        check_method(value)
    except ValueError as e:
        raise click.BadParameter(str(e)) from e
    return value


@click.group(cls=DebugGroup)
@click.version_option(version=__version__)
@click.option(
    DEBUG_OPTION,
    "debug",
    is_flag=True,
    help="Print each error's traceback as well as its message (for a bug report)",
)
def main(debug: bool) -> None:
    """eveHap: mtDNA haplogroup classifier.

    Classifies mitochondrial DNA haplogroups from BAM, CRAM, VCF, FASTA, HSD and
    consumer genotyping array files.
    """


@main.command(help=CLASSIFY_HELP)
@click.argument("input_files", type=click.Path(exists=True), nargs=-1, required=True)
@click.option(
    "--tree-type",
    default=DEFAULT_TREE_TYPE,
    show_default=True,
    type=click.Choice(["rcrs", "rsrs", "rcrs17", MITOLEAF_TREE_TYPE]),
    help="Tree: rcrs (rCRS-rooted Forensic Update, as in Haplogrep 3), rsrs (RSRS-rooted), "
    "rcrs17 (PhyloTree Build 17, rCRS-rooted) or mitoleaf (a downloaded tree, given with "
    "--tree)",
)
@click.option(
    "--format",
    "input_format",
    default="auto",
    type=click.Choice(FORMAT_CHOICES),
    help="Input format. auto goes by the extension, and reads a .txt, .csv or unknown "
    "file to tell its format. A FASTA may be compressed with gzip or bgzip  [default: auto]",
)
@click.option(
    "--output",
    "-o",
    type=click.Path(dir_okay=False, readable=False),
    callback=check_output_path,
    help="Output file; its directory must exist  [default: standard output]",
)
@click.option(
    "--output-format",
    default="tsv",
    type=click.Choice(["json", "tsv", "text"]),
    show_default=True,
    help="Output format",
)
@click.option(
    "--json-output",
    type=click.Path(dir_okay=False, readable=False),
    callback=check_output_path,
    help="Also write the rows as JSON to this file, from the same run, beside the "
    "--output-format output; its directory must exist",
)
@click.option(
    "--tree",
    required=False,
    help="Tree file to use in place of the bundled one: PhyloTree XML, or mitoLeaf JSON",
)
@click.option(
    "--reference",
    required=False,
    help=f"{REFERENCE_HELP}  [default: rcrs]",
)
@click.option(
    "--root",
    type=click.Choice(sorted(ROOT_CHOICES)),
    default=None,
    help="With an XML --tree: the root its polys are written against (default: inferred "
    "from the tree; a tree that does not show it is refused)",
)
@click.option(
    "--damage-filter",
    is_flag=True,
    help="BAM/CRAM only: ignore read bases within 3 of a read end that may be ancient DNA "
    "damage. In the read's own orientation that is a T at the 5' end or an A at the 3' "
    "end (double-stranded library), or a T at either end (--library-type "
    "single-stranded). Soft-clipped bases count towards the distance. At any distance "
    "from the end, a site's minority bases that are a damage-type change from its "
    "majority base are not counted either: C>T or G>A in the read's orientation "
    "(single-stranded: C>T only). Use only on damaged libraries (see evehap damage).",
)
@click.option(
    "--library-type",
    type=click.Choice(LIBRARY_TYPES),
    default=None,
    help="With --damage-filter: the library it assumes, double-stranded or "
    "single-stranded  [default: double-stranded]",
)
@click.option(
    "--method",
    default="auto",
    callback=_validate_method,
    show_default=True,
    help="Classification method: kulczynski, or auto, which is the same",
)
@click.option(
    "--min-depth",
    type=click.IntRange(min=1),
    default=None,
    help="BAM/CRAM only: reads needed to call a position  [default: 1]",
)
@click.option(
    "--min-major-fraction",
    type=click.FloatRange(0.5, 1.0, min_open=True),
    default=None,
    help="BAM/CRAM only: share of the reads the commonest base needs for a call. Below "
    "1.0, one read disagreeing with all the others is also tolerated from 4 reads up; "
    "at 1.0 every read must agree. A site not called is not scored: it is HETEROPLASMY when 10 or more reads "
    "deep with 3 or more minor-allele reads, else counted in unresolved_mixed_sites  "
    "[default: 0.9]",
)
@click.option(
    "--top-n",
    type=click.IntRange(min=1),
    default=None,
    help="JSON output only: how many alternative haplogroups a row lists, the "
    f"best-scoring nodes other than the call  [default: {DEFAULT_TOP_N}]",
)
@click.option(
    "--sample-id",
    help="Classify only this sample of a multi-sample VCF, HSD or FASTA; refused for "
    "BAM/CRAM and microarray input  [default: every sample, in file order]",
)
@click.option(
    "--include-filtered",
    is_flag=True,
    help="VCF: also read records whose FILTER is not PASS (skipped by default)",
)
@click.option(
    "--callable-bed",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="VCF only: a BED of the positions the calls cover (callable regions). Only "
    "these positions are observed, as the reference where no record says otherwise; "
    "calls outside them are not scored, and the coverage is measured. A gVCF's "
    "reference blocks need no BED",
)
@click.option(
    "--quiet",
    "-q",
    is_flag=True,
    help="Print no progress lines (errors and warnings are still printed)",
)
def classify(
    input_files: tuple,
    tree_type: str,
    input_format: str,
    output: Optional[str],
    output_format: str,
    json_output: Optional[str],
    tree: Optional[str],
    reference: Optional[str],
    root: Optional[str],
    damage_filter: bool,
    library_type: Optional[str],
    min_depth: Optional[int],
    min_major_fraction: Optional[float],
    method: str,
    top_n: Optional[int],
    sample_id: Optional[str],
    include_filtered: bool,
    callable_bed: Optional[str],
    quiet: bool,
) -> None:
    """Classify every input (help text: CLASSIFY_HELP)."""
    _warn_if_reference(reference)
    source = click.get_current_context().get_parameter_source("tree_type")
    options = ClassifyOptions(
        tree_type=None if source == click.core.ParameterSource.DEFAULT else tree_type,
        input_format=input_format,
        tree=tree,
        reference=reference,
        root=root,
        damage_filter=damage_filter,
        library_type=library_type,
        min_depth=min_depth,
        min_major_fraction=min_major_fraction,
        method=method,
        top_n=top_n,
        sample_id=sample_id,
        include_filtered=include_filtered,
        callable_bed=callable_bed,
    )
    checked = check_options(input_files, options)
    _check_outputs_distinct(output, json_output, input_files)
    if top_n is not None and output_format != "json" and json_output is None:
        raise click.UsageError(
            f"--top-n sets how many alternatives a JSON row lists; {output_format} output "
            "lists none. Add --output-format json or --json-output FILE, or leave --top-n out"
        )
    outputs = Outputs(output, output_format, json_output)
    try:
        prepared = load_run(options, checked, quiet)
    except KeyboardInterrupt:  # before any input: no row, exit 130 as for the rest
        run = Run([], "the tree", len(input_files))
        _write_results(run, len(input_files), outputs, quiet)  # exits 130
    except ReferenceDataError as e:
        _exit_reference_data(e)
    run = classify_inputs(
        input_files,
        input_format,
        prepared.adapter_args,
        prepared.classifier,
        prepared.dmg_filter,
        quiet,
    )
    named = prepared.named(run.results)
    _write_results(run._replace(results=named), len(input_files), outputs, quiet)


def _exit_reference_data(error: ReferenceDataError) -> NoReturn:
    """Print why the tree, its weights or the reference cannot be used, and exit 3."""
    click.echo(str(error), err=True)
    sys.exit(EXIT_REFERENCE_DATA)


class ClassifyOptions(NamedTuple):
    """The options of ``evehap classify`` that decide its rows, with its defaults: the
    command and ``evehap.classify`` read their options into one, and share the steps
    below, so that their rows cannot differ (TASKS.md I1). ``tree_type`` None is
    --tree-type not given: rcrs, or mitoleaf for a .json --tree."""

    tree_type: Optional[str] = None
    input_format: str = "auto"
    tree: Optional[str] = None
    reference: Optional[str] = None
    root: Optional[str] = None
    damage_filter: bool = False
    library_type: Optional[str] = None
    min_depth: Optional[int] = None
    min_major_fraction: Optional[float] = None
    method: str = "auto"
    top_n: Optional[int] = None
    sample_id: Optional[str] = None
    include_filtered: bool = False
    callable_bed: Optional[str] = None


class CheckedOptions(NamedTuple):
    """What ``check_options`` makes of the options: the tree type the tree is read as,
    the BAMAdapter keywords given, the read-level damage filter, and the --callable-bed
    positions."""

    tree_type: str
    bam_options: Dict[str, Any]
    dmg_filter: Optional[DamageFilter]
    callable_positions: Optional[FrozenSet[int]]


class PreparedRun(NamedTuple):
    """A run ready to read its inputs (``load_run``): the classifier, the damage filter,
    the adapter's arguments (``get_adapter``), the rows' ``tree`` and provenance."""

    classifier: Classifier
    dmg_filter: Optional[DamageFilter]
    adapter_args: tuple
    tree: str
    provenance: Provenance

    def named(self, rows: Iterable[HaplogroupResult]) -> List[HaplogroupResult]:
        """``rows`` with the run's tree and provenance."""
        return [replace(row, tree=self.tree, provenance=self.provenance) for row in rows]


def check_options(input_files: Sequence[str], options: ClassifyOptions) -> CheckedOptions:
    """Refuse what the options cannot do for ``input_files`` (click.UsageError, exit 2),
    before any tree is loaded; what they come to."""
    bam_options, dmg_filter = _read_options(
        input_files,
        options.input_format,
        options.damage_filter,
        options.library_type,
        options.min_depth,
        options.min_major_fraction,
    )
    refuse_sample_id(options.sample_id, input_files, options.input_format)
    callable_positions = check_callable_bed(options.callable_bed, input_files, options.input_format)
    tree_type = _tree_type_for(options.tree, options.tree_type)
    _check_root(options.root, options.tree, tree_type)
    return CheckedOptions(tree_type, bam_options, dmg_filter, callable_positions)


def load_run(options: ClassifyOptions, checked: CheckedOptions, quiet: bool) -> PreparedRun:
    """Check the reference, hash the tree and weights, and load the classifier; exit 3 if
    one cannot be read. Unless ``quiet``, say which tree and reference are used."""
    tree, tree_type, root = options.tree, checked.tree_type, options.root
    bam_options, dmg_filter = checked.bam_options, checked.dmg_filter
    recorded = (
        ("format", options.input_format),
        ("method", "kulczynski"),  # auto is the same
        ("damage_filter", options.damage_filter),
        ("library_type", dmg_filter.library if dmg_filter is not None else None),
        ("min_depth", bam_options.get("min_depth", DEFAULT_MIN_DEPTH)),
        ("min_major_fraction", bam_options.get("min_major_fraction", MIN_MAJOR_ALLELE_FRACTION)),
        ("include_filtered", options.include_filtered),
        # With --tree the row's tree is a path; the type it was read as, whose weights
        # scored it, is recorded here (TASKS.md E6)
        *((("tree_type", tree_type),) if tree else ()),
        *((("root", root),) if root else ()),
        *((("callable_bed", options.callable_bed),) if options.callable_bed else ()),
    )
    # The reference is checked first, the quickest refusal; then the tree and weights
    # are hashed before anything is read, so the rows name the files as they were
    # loaded and a Ctrl-C here loses no finished row (TASKS.md G5)
    reference_path = _reference_path(options.reference, tree_type)
    sequence = _check_reference(reference_path)
    provenance = _provenance(tree, tree_type, options.reference, sequence, recorded)
    top_n = options.top_n or DEFAULT_TOP_N
    classifier = _load_classifier(
        tree, tree_type, reference_path, options.method, quiet, top_n, root
    )
    adapter_args = (
        options.sample_id,
        options.include_filtered,
        bam_options,
        checked.callable_positions,
    )
    return PreparedRun(classifier, dmg_filter, adapter_args, tree or tree_type, provenance)


def _check_outputs_distinct(
    output: Optional[str], json_output: Optional[str], input_files: tuple
) -> None:
    """Refuse an --output or --json-output file that is one of the inputs, or the two
    outputs as one file, by a symlink, a hard link or a name in another case too (TASKS.md
    H7): writing it would replace the input, or the first output.

    Raises:
        click.UsageError: If one is
    """
    named = (("--output", output), ("--json-output", json_output))
    for option, path in named:
        if path is not None and any(same_file(name, path) for name in input_files):
            raise click.UsageError(
                f"{option} {as_typed_line(path)} is an input; writing it would replace the "
                "input. Give another file"
            )
    if output is not None and json_output is not None and same_file(output, json_output):
        raise click.UsageError(
            f"--json-output and --output are the same file, {as_typed_line(json_output)}: "
            "give each its own"
        )


def _provenance(
    tree: Optional[str],
    tree_type: str,
    reference: Optional[str],
    sequence: str,
    options: Tuple[Tuple[str, object], ...],
) -> Provenance:
    """The run's provenance (TASKS.md G5): the tree and weights ``_load_classifier``
    reads, hashed, the reference as given and its rCRS ``sequence``, and ``options``;
    exit 3, as for a file that cannot be loaded, if one cannot be read."""
    weights_path = _weights_path(tree_type)
    shown = reference_name(reference, BUNDLED_REFERENCE)
    tree_path = _tree_path(tree, tree_type)
    try:
        return run_provenance(tree_path, weights_path, shown, sequence, options)
    except OSError as e:
        unread = str(e.filename) if e.filename is not None else str(tree_path)
        given = tree is not None and unread == str(tree_path)
        fix = TREE_FIX if given else INCOMPLETE_INSTALLATION
        reason = file_error_reason(e)
        raise ReferenceDataError(f"Error reading {as_typed_line(unread)}: {reason}; {fix}") from e


def _read_options(
    input_files: Sequence[str],
    input_format: str,
    damage_filter: bool,
    library_type: Optional[str],
    min_depth: Optional[int],
    min_major_fraction: Optional[float],
) -> Tuple[Dict[str, Any], Optional[DamageFilter]]:
    """The BAMAdapter keyword arguments given and the read-level damage filter (TASKS.md
    A7), after refusing read-only options for any input without reads, and --library-type
    without --damage-filter."""
    bam_options = {
        name: value
        for name, value in (("min_depth", min_depth), ("min_major_fraction", min_major_fraction))
        if value is not None
    }
    if library_type is not None and not damage_filter:
        raise click.UsageError("--library-type sets what --damage-filter drops; give both")
    for option, given in (
        ("--damage-filter", damage_filter),
        ("--library-type", library_type is not None),
        ("--min-depth", min_depth is not None),
        ("--min-major-fraction", min_major_fraction is not None),
    ):
        if given:
            _require_reads(option, input_files, input_format)
    dmg_filter = DamageFilter(library=library_type or DOUBLE_STRANDED) if damage_filter else None
    return bam_options, dmg_filter


def _tree_path(tree: Optional[str], tree_type: str) -> str:
    """The --tree override, or the bundled tree for --tree-type; exit 3 if it is missing.

    Raises:
        click.UsageError: For --tree-type mitoleaf without --tree
    """
    if tree_type == MITOLEAF_TREE_TYPE and not tree:
        raise click.UsageError(
            "--tree-type mitoleaf needs --tree PATH, the mitoLeaf tree file "
            "(evehap download fetches it)"
        )
    if tree:
        if Path(tree).exists():
            return tree
        # --tree takes a path; a bundled tree's name is chosen with --tree-type
        hint = f" (did you mean --tree-type {tree}?)" if tree in TREE_TYPES else ""
        raise ReferenceDataError(
            f"Error: Tree file not found: {as_typed_line(tree)}{hint}; {TREE_NOT_FOUND_FIX}"
        )
    tree_path = str(TREE_TYPES[tree_type]["tree"])
    if not Path(tree_path).exists():
        raise ReferenceDataError(
            f"Error: Bundled {tree_type} tree not found at {as_typed_line(tree_path)}; "
            f"{INCOMPLETE_INSTALLATION}"
        )
    return tree_path


def _check_root(root: Optional[str], tree: Optional[str], tree_type: str) -> None:
    """Refuse --root but with a PhyloTree XML --tree: the bundled trees' roots are known,
    and a mitoLeaf tree is rooted at rCRS.

    Raises:
        click.UsageError: For --root without --tree, or with a mitoLeaf tree
    """
    if root is None:
        return
    if not tree:
        raise click.UsageError(
            "--root states the root of a --tree file; give --tree, or leave --root out"
        )
    if tree_type == MITOLEAF_TREE_TYPE:
        raise click.UsageError(
            "--root applies to a PhyloTree XML --tree; mitoLeaf is rCRS; leave --root out"
        )


def _reference_path(reference: Optional[str], tree_type: str) -> str:
    """The --reference override (``rcrs`` for the bundled one), or the bundled reference;
    exit 3 if it is missing."""
    if reference:
        if reference == "rcrs":
            return str(BUNDLED_REFERENCE)
        if Path(reference).exists():
            return reference
        raise ReferenceDataError(
            f"Error: Reference file not found: {as_typed_line(reference)}; {REFERENCE_FIX}"
        )
    reference_path = str(TREE_TYPES.get(tree_type, TREE_TYPES[DEFAULT_TREE_TYPE])["reference"])
    if not Path(reference_path).exists():
        raise ReferenceDataError(
            f"Error: Bundled reference not found at {as_typed_line(reference_path)}; "
            f"{INCOMPLETE_INSTALLATION}"
        )
    return reference_path


def _tree_type_for(tree: Optional[str], tree_type: Optional[str]) -> str:
    """The tree type a --tree file is read as: ``mitoleaf`` for a JSON file when
    --tree-type was not given (``tree_type`` None), else --tree-type (rcrs when not
    given).

    Raises:
        click.UsageError: For --tree-type mitoleaf with a file that is not .json, or
            --tree-type rcrs or rsrs with a .json file
    """
    if not tree:
        return tree_type or DEFAULT_TREE_TYPE
    is_json = tree.lower().endswith(".json")
    if is_json and tree_type is None:
        return MITOLEAF_TREE_TYPE
    tree_type = tree_type or DEFAULT_TREE_TYPE
    if tree_type == MITOLEAF_TREE_TYPE and not is_json:
        raise click.UsageError(
            "--tree-type mitoleaf reads a mitoLeaf JSON tree (a .json file); "
            f"{as_typed_line(tree)} is not one; give --tree-type rcrs or rsrs for a "
            "PhyloTree XML tree"
        )
    if tree_type != MITOLEAF_TREE_TYPE and is_json:
        raise click.UsageError(
            f"--tree-type {tree_type} reads a PhyloTree XML tree; {as_typed_line(tree)} is a "
            "JSON tree: give --tree-type mitoleaf, or leave --tree-type out"
        )
    return tree_type


def _weights_path(tree_type: str) -> Optional[str]:
    """The weights file a tree is scored with: the --tree-type's, for a bundled or a
    custom XML tree; none for a mitoLeaf tree (``MITOLEAF_TREE_TYPE``). It is what
    ``_load_classifier`` loads and ``_provenance`` hashes. Exit 3, naming
    the file, if it is missing (a tree error's hint about tree formats does not apply)."""
    if tree_type == MITOLEAF_TREE_TYPE:
        return None
    weights_path = str(TREE_TYPES[tree_type]["weights"])
    if not Path(weights_path).is_file():
        shown = as_typed_line(weights_path)
        raise ReferenceDataError(
            f"Error: Weights file not found: {shown} (the {tree_type} tree's weights); "
            f"{INCOMPLETE_INSTALLATION}"
        )
    return weights_path


def _tree_line(tree: Optional[str], tree_type: str) -> str:
    """The progress line naming the tree used: the bundled one for --tree-type, or the
    --tree file with the weights it is scored with (TASKS.md D1)."""
    if tree and tree_type == MITOLEAF_TREE_TYPE:
        return f"Tree: {as_typed_line(tree)} (a mitoLeaf tree, unweighted)"
    if tree:
        return f"Tree: {as_typed_line(tree)} (a custom tree, with the {tree_type} weights)"
    return f"Tree type: {tree_type} ({TREE_TYPES[tree_type]['description']})"


@contextmanager
def _tree_warnings(tree_path: str, ignore: Tuple[type, ...] = ()) -> Iterator[None]:
    """Say what loading ``tree_path`` warns of as one line each on stderr, naming the
    file, in place of Python's warning format (TASKS.md B19); a warning of the ``ignore``
    class is dropped. They follow ``-q``'s rule for the tree's own notes: always said."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        yield
    for item in caught:
        if not issubclass(item.category, ignore):
            click.echo(f"Warning: {as_typed_line(f'{tree_path}: {item.message}')}", err=True)


def _load_phylotree(
    tree_path: str,
    weights_path: Optional[str],
    reference_path: str,
    tree_line: str,
    quiet: bool,
    root: Optional[str] = None,
) -> Phylotree:
    """Load the tree, from the --root ``root`` if given, and, unless ``quiet``, say which
    tree and reference are used (``tree_line``); exit 3 if the tree cannot be read, its
    root cannot be inferred, or it has no haplogroup."""
    root_sequence = ROOT_CHOICES[root]() if root else None
    try:
        with _tree_warnings(tree_path):
            phylotree = Phylotree.load(tree_path, weights_path, root_sequence)
        if len(phylotree.nodes) <= 1:
            raise ReferenceDataError(
                f"Error: the tree {as_typed_line(tree_path)} has no haplogroups; {TREE_FIX}"
            )
        _warn_if_not_pinned(tree_path)
        if not quiet:
            shown_tree = as_typed_line(Path(tree_path).name)
            # The loader adds a top node, "root", that is not one of the file's haplogroups
            click.echo(
                f"Using phylotree: {shown_tree} ({len(phylotree.nodes) - 1} haplogroups"
                f"{_unscored_text(phylotree)})",
                err=True,
            )
            click.echo(f"Using reference: {as_typed_line(Path(reference_path).name)}", err=True)
            click.echo(tree_line, err=True)
    except TREE_INFO_ERRORS as e:  # a bad tree exits 3 (B10); the parsers say what is
        # wrong as ValueError, a JSON tree's shape is checked first (core/mitoleaf_json.py);
        # anything else is a bug, reported as an unexpected error (evehap.debug)
        echo_traceback(e)
        hint = _tree_hint(e, root, _tree_fix(tree_path))
        hint = f"; {hint}" if hint else ""
        reason = as_typed_line(f"{tree_path}: {e}")
        raise ReferenceDataError(f"Error loading phylotree {reason}{hint}") from e
    return phylotree


def _tree_fix(tree_path: str) -> str:
    """What to do about a tree file that cannot be read: reinstall for a bundled tree,
    fetch the mitoLeaf tree for a JSON one, else give a tree of a format eveHap reads."""
    resolved = Path(tree_path).resolve()
    if any(resolved == Path(t["tree"]).resolve() for t in TREE_TYPES.values()):
        return INCOMPLETE_INSTALLATION
    if tree_path.lower().endswith(".json"):
        return MITOLEAF_TREE_FIX
    return f"{TREE_FORMATS_HINT}; {TREE_FIX}"


def _tree_hint(error: BaseException, root: Optional[str], default: str) -> str:
    """What to do about a tree that could not be loaded: for a root error, give the other
    --root or none (with --root), or pass --root (without); else ``default``."""
    if root is not None and isinstance(error, RootSequenceError):
        other = "rsrs" if root == "rcrs" else "rcrs"
        return f"the tree does not fit --root {root}: give --root {other} or leave --root out"
    if isinstance(error, RootNotInferredError):
        return ROOT_HINT
    return default


def _warn_if_build17_under_another_type(tree_path: str, tree_type: str) -> None:
    """Warn when a --tree file is the bundled Build 17 rCRS tree, byte for byte, read as
    another --tree-type: it is then scored with that type's weights (TASKS.md E6). The
    exit code does not change."""
    bundled = Path(TREE_TYPES["rcrs17"]["tree"])
    if tree_type == "rcrs17" or not bundled.is_file():
        return
    path = Path(tree_path)
    try:
        if path.stat().st_size != bundled.stat().st_size:
            return
        if path.read_bytes() != bundled.read_bytes():
            return
    except OSError:  # an unreadable tree is reported when it is loaded
        return
    click.echo(
        f"Warning: {as_typed_line(tree_path)}: this is the PhyloTree Build 17 rCRS tree; give "
        "--tree-type rcrs17 to score it with its own weights",
        err=True,
    )


def _warn_if_not_pinned(tree_path: str) -> None:
    """Warn when a file named as ``evehap download`` names the mitoLeaf tree is not the
    tree it pins (an older eveHap downloaded whatever the site served)."""
    resource = DOWNLOAD_RESOURCES["mitoleaf-tree"]
    if Path(tree_path).name != resource["filename"]:
        return
    stale = pinned_mismatch(Path(tree_path), resource["sha256"])
    if stale is not None:
        click.echo(
            f"Warning: {as_typed_line(tree_path)} is not the pinned mitoLeaf tree ({stale}); "
            "evehap download fetches it",
            err=True,
        )


def _unscored_text(phylotree: Phylotree) -> str:
    """``, N polys unscored`` for a tree with polys it never scores, else nothing."""
    unscored = phylotree.unscored_poly_count()
    return f", {unscored:,} polys unscored" if unscored else ""


def _warn_if_reference(reference: Optional[str]) -> None:
    """Say on stderr, under -q too, that --reference is deprecated, if it was given."""
    if reference is not None:
        click.echo(REFERENCE_DEPRECATED, err=True)


def _check_reference(reference_path: str) -> str:
    """The name of the reference FASTA's rCRS sequence (``reference_fasta.rcrs_name``,
    TASKS.md M6); exit 2 if it holds none, 3 if it cannot be read."""
    try:
        return rcrs_name(reference_path)
    except ReferenceRefused as e:
        raise click.UsageError(
            f"--reference {as_typed_line(str(e))}. eveHap reads every input in rCRS "
            "coordinates: leave --reference out, or give --reference rcrs, to use the "
            "bundled rCRS (a CRAM is then decoded with it under its own contig name)"
        ) from e
    except REFERENCE_ERRORS as e:
        echo_traceback(e)
        hint = _unreadable_hint(reference_path) or f"; {REFERENCE_FIX}"
        raise ReferenceDataError(
            f"Error loading reference {as_typed_line(f'{reference_path}: {e}')}{hint}"
        ) from e


def _unreadable_hint(path: str) -> str:
    """What to do about a reference pysam cannot read: compress it with bgzip, or index it
    where an index can be written; empty when neither applies."""
    if _is_plain_gzip(path):
        return f"; {NOT_BGZIP}"
    directory = os.path.dirname(os.path.abspath(path))
    if not os.path.exists(f"{path}.fai") and not os.access(directory, os.W_OK):
        return f"; {NO_INDEX}"
    return ""


def _is_plain_gzip(path: str) -> bool:
    """Whether the file at ``path`` is gzip-compressed but not with bgzip, whose header
    carries a ``BC`` extra field (SAM specification, BGZF)."""
    try:
        with open(path, "rb") as handle:
            header = handle.read(BGZF_HEADER_BYTES)
    except OSError:
        return False
    if header[: len(GZIP_MAGIC)] != GZIP_MAGIC:
        return False
    has_extra = len(header) > GZIP_FLAGS and header[GZIP_FLAGS] & GZIP_FEXTRA
    return not (has_extra and header[BGZF_SUBFIELD] == BGZF_ID)


def _load_classifier(
    tree: Optional[str],
    tree_type: str,
    reference_path: str,
    method: str,
    quiet: bool,
    top_n: int = DEFAULT_TOP_N,
    root: Optional[str] = None,
) -> Classifier:
    """The classifier for the tree chosen (read from the --root ``root`` if given),
    listing ``top_n`` alternatives. It is given the bundled rCRS; ``reference_path``,
    already checked to hold it, is only named."""
    tree_path = _tree_path(tree, tree_type)
    if tree:
        _warn_if_build17_under_another_type(tree_path, tree_type)
    # A custom --tree is scored with the --tree-type's weights; a missing file exits 3
    weights_path = _weights_path(tree_type)
    tree_line = _tree_line(tree, tree_type)
    phylotree = _load_phylotree(tree_path, weights_path, reference_path, tree_line, quiet, root)
    return Classifier(
        phylotree,
        method=method,
        reference=rcrs_sequence(),
        weights_path=weights_path,
        top_n=top_n,
    )


class Outputs(NamedTuple):
    """Where ``classify`` writes its rows: ``output`` (stdout when None) in
    ``output_format``, and also ``json_output`` as JSON when given (TASKS.md H7)."""

    output: Optional[str]
    output_format: str
    json_output: Optional[str]


def _write_results(run: Run, inputs: int, outputs: Outputs, quiet: bool) -> None:
    """Write the rows to the output or stdout, and to the --json-output file, those
    finished before Ctrl-C included; then exit 130 if interrupted, 1 if any row failed. A
    run that finishes has a row for every input at least (a file that cannot be read has
    one)."""
    results = run.results
    output_text = format_output(results, outputs.output_format)
    if outputs.output:
        _write_file(outputs.output, output_text, quiet)
        _write_json_file(outputs.json_output, results, quiet)
    else:
        # The JSON file before stdout: a reader that stops early (| head) must not cost it
        _write_json_file(outputs.json_output, results, quiet)
        click.echo(output_text.rstrip("\n"))  # one final newline, as a file has
    if run.interrupted_at is not None:
        click.echo(
            f"Interrupted while reading {as_typed_line(run.interrupted_at)}: "
            f"{run.not_finished} of {inputs} "
            f"inputs not finished; the {len(results)} rows finished were written",
            err=True,
        )
        sys.exit(EXIT_INTERRUPTED)
    failed = sum(1 for r in results if r.status == STATUS_ERROR)
    if failed:
        click.echo(f"{failed} of {len(results)} rows could not be classified", err=True)
        sys.exit(EXIT_INPUT_FAILED)


def _write_json_file(path: Optional[str], results: List[HaplogroupResult], quiet: bool) -> None:
    """Write the rows as JSON to ``path`` (--json-output), if it is given."""
    if path is not None:
        _write_file(path, format_output(results, "json"), quiet)


def _write_file(path: str, text: str, quiet: bool) -> None:
    """Write ``text`` to ``path`` and, unless ``quiet``, say so on stderr."""
    replaced = write_output(path, text)
    if replaced and not quiet:
        click.echo(f"Replaced the existing file {as_typed_line(path)}", err=True)
    if not quiet:
        click.echo(f"Results written to: {as_typed_line(path)}", err=True)


def _require_reads(option: str, input_files: Sequence[str], input_format: str) -> None:
    """Refuse an option that only reads can honour for any input without them.

    --damage-filter drops deaminated bases at read ends (TASKS.md A7); --min-depth and
    --min-major-fraction count reads (A19). A VCF, FASTA, HSD or array file has no reads,
    so the option would silently do nothing.

    Raises:
        click.UsageError: If any input is not BAM/CRAM
    """
    for input_file in input_files:
        fmt = input_format if input_format != "auto" else detect_format(input_file)
        if fmt != "bam":
            raise click.UsageError(
                f"{option} needs reads: it works on BAM/CRAM input only, and "
                f"{as_typed_line(input_file)} is {fmt}; leave {option} out for it"
            )


def format_output(results: List[HaplogroupResult], fmt: str) -> str:
    """Format results for output.

    Args:
        results: List of HaplogroupResult
        fmt: Output format ('json', 'tsv', 'text')

    Returns:
        Formatted output string
    """
    if fmt == "json":
        rows = [finite_json(r.to_dict()) for r in results]
        return json.dumps(rows, indent=2, allow_nan=False)

    elif fmt == "tsv":
        lines = [HaplogroupResult.tsv_header()]
        for r in results:
            lines.append(r.to_tsv_row())
        return "\n".join(lines)

    else:  # text
        lines = []
        for r in results:
            named = (("Input", r.input), ("Sample", r.sample_id))
            lines.extend(f"{k}: {as_typed_line(v)}" for k, v in named if v)
            tree_text = f"  Tree: {as_typed_line(r.tree)}"
            if r.status == STATUS_ERROR:
                lines.extend(
                    [tree_text, f"  Status: {r.status}", f"  Error: {one_line(r.error)}", ""]
                )
                continue
            lines.append(f"  Haplogroup: {as_typed_line(r.haplogroup)}")
            lines.extend(backoff_text_lines(r))
            lines.append(f"  Score: {format_confidence(r.confidence)}")
            lines.append(f"  Quality: {r.quality}")
            lines.append(f"  Method: {r.method}")
            lines.append(tree_text)
            lines.append(f"  Coverage: {coverage_text(r.coverage_fraction)}")
            damage_line = damage_text(r)
            if damage_line:
                lines.append(damage_line)
            second_line = second_haplotype_text(r)
            if second_line:
                lines.append(second_line)
            if r.warnings:
                lines.append(f"  Warnings: {', '.join(r.warnings)}")
            lines.append("")
        return "\n".join(lines)


@main.command()
@click.argument("input_file", type=click.Path(exists=True))
@click.option("--reference", help=f"{REFERENCE_HELP}  [default: rcrs]")
@click.option(
    "--root",
    type=click.Choice(sorted(ROOT_CHOICES)),
    default=None,
    help="For a PhyloTree XML file: the root its polys are written against (default: "
    "inferred from the tree)",
)
def info(input_file: str, reference: Optional[str], root: Optional[str]) -> None:
    """Show information about an input or tree file.

    For an input: its format, size, sample count, and the first sample's coverage,
    depth and variants. For a tree (.xml or .json): its haplogroups, root and polys.
    Exits 2 if the file does not exist or cannot be read, or --reference holds no rCRS
    or is given with a tree file; 1 if it is a directory or not an input or tree file
    eveHap can read; 3 if --reference cannot be found or read.
    """
    _warn_if_reference(reference)
    path = Path(input_file)
    unreadable = not_a_file(input_file)
    if unreadable is not None:
        click.echo(f"Error reading file: {as_typed_line(input_file)}: {unreadable}", err=True)
        sys.exit(EXIT_INPUT_FAILED)
    if root is not None and path.suffix.lower() != ".xml":
        raise click.UsageError(
            "--root states the root of a PhyloTree XML tree (a .xml file); leave --root out "
            "for any other file"
        )
    if path.suffix.lower() in TREE_SUFFIXES:
        if reference:
            raise click.UsageError(
                "--reference is for an input file; a tree is read without one; leave "
                "--reference out"
            )
        try:
            # info scores nothing: weights do not matter
            with _tree_warnings(input_file, ignore=(UnweightedTreeWarning,)):
                tree = Phylotree.load(input_file, root_sequence=root and ROOT_CHOICES[root]())
        except TREE_INFO_ERRORS as e:  # not a tree (this was a traceback)
            echo_traceback(e)
            detail = TOO_DEEP if isinstance(e, RecursionError) else e
            reason = as_typed_line(f"{input_file}: {detail}")
            hint = _tree_hint(e, root, f"{TREE_FORMATS_HINT}; {INFO_TREE_FIX}")
            click.echo(f"Error reading file: {reason}; {hint}", err=True)
            sys.exit(EXIT_INPUT_FAILED)
        _tree_info(path, tree)
        return
    fmt = detect_format(input_file)
    try:
        _check_reference(_reference_path(reference, DEFAULT_TREE_TYPE))
    except ReferenceDataError as e:
        _exit_reference_data(e)

    click.echo(f"File: {as_typed_line(path.name)}")
    click.echo(f"Format: {fmt}")
    click.echo(f"Size: {path.stat().st_size:,} bytes")

    try:
        adapter = get_adapter(fmt)
        samples = _sample_count(adapter, fmt, input_file)
        profile = _first_profile(adapter, input_file)

        shown = " (the lines below describe the first; classify reads every sample)"
        click.echo(f"Samples: {samples}{shown if samples > 1 else ''}")
        click.echo(f"Sample ID: {as_typed_line(profile.sample_id)}")
        # A variant-only VCF's records are not the positions it covers (TASKS.md G7)
        if profile.coverage_is_measured:  # a gVCF's blocks count (TASKS.md H1)
            click.echo(f"Positions covered: {profile.covered_count():,}")
        else:
            click.echo(f"Positions with a record: {len(profile.covered_positions):,}")
        click.echo(f"Coverage: {coverage_text(profile.reported_coverage())}")

        mean_depth = profile.mean_depth()
        shown_depth = "" if mean_depth is None else format_depth(mean_depth)  # 0 is one
        if shown_depth:
            click.echo(f"Mean depth: {shown_depth}x")

        variants = profile.get_variants()
        click.echo(f"Variants from reference: {len(variants)}")

    except BrokenPipeError:  # stdout closed (| head): the group ends quietly, exit 141
        raise
    except FILE_ERRORS as e:  # a file that cannot be read exits 1 with its reason (B10);
        # anything else is a bug, reported as an unexpected error (evehap.debug)
        echo_traceback(e)
        click.echo(f"Error reading file: {as_typed_line(str(e))}", err=True)
        sys.exit(EXIT_INPUT_FAILED)


def _first_profile(adapter: InputAdapter, input_file: str) -> AlleleProfile:
    """The first sample's profile, its warnings printed as classify prints them
    (``info`` dropped a VCF depth that is not one without a word).

    Raises:
        InputError: If the file has no sample, or the first cannot be read (its error)
    """
    first = next(iter(adapter.extract_profiles(input_file)), None)
    if first is None:
        raise InputError(f"{input_file}: no sample to show")
    for note in first.notes:
        click.echo(f"  Warning: {as_typed_line(note)}", err=True)
    if first.profile is None:
        raise InputError(f"{input_file}: sample '{first.sample_id}': {first.error}")
    return first.profile


def _sample_count(adapter: Any, fmt: str, input_file: str) -> int:
    """How many samples ``input_file`` holds: 1 for a format with one per file, the
    header's for a VCF or HSD, the sequences read for a FASTA."""
    if fmt in SINGLE_SAMPLE_FORMATS:
        return 1
    if hasattr(adapter, "list_samples"):
        return len(adapter.list_samples(input_file))
    return sum(1 for _ in adapter.extract_profiles(input_file))


def _tree_info(path: Path, tree: Phylotree) -> None:
    """Print a tree file's metadata (``tree``, read from ``path``): size, root, polys and
    their oddities, among them the polys never scored."""
    root = tree.polarity.root if tree.polarity else ""
    names = {rcrs_sequence(): "rCRS", rsrs_root_sequence(): "RSRS"}
    click.echo(f"File: {as_typed_line(path.name)}")
    click.echo(f"Format: {TREE_SUFFIXES[path.suffix.lower()]}")
    click.echo(f"Haplogroups: {len(tree.nodes) - 1:,}")
    click.echo(f"Root: {names.get(root, 'given sequence')}")
    counts = ", ".join(f"{kind} {n:,}" for kind, n in sorted(tree.poly_counts().items()))
    click.echo(f"Polys: {counts}")
    click.echo(f"Unscored polys: {tree.unscored_poly_count():,}")
    unresolved = tree.unresolved_back_mutations
    click.echo(f"Back mutations with nothing to revert: {len(unresolved)}")
    for haplogroup, notation in unresolved:
        click.echo(f"  {as_typed_line(haplogroup)} {as_typed_line(str(notation))}")


@main.command(short_help="Estimate ancient DNA damage from a BAM or CRAM file.")
@click.argument("bam_file", type=click.Path(exists=True))
@click.option(
    "--library-type",
    type=click.Choice(LIBRARY_TYPES),
    default=DOUBLE_STRANDED,
    show_default=True,
    help="Library the rates are reported for. double-stranded: C->T at the 5' end, G->A "
    "at the 3' end; single-stranded: C->T at both ends",
)
@click.option(
    "--output-format",
    type=click.Choice(["text", "json"]),
    default="text",
    show_default=True,
    help="json also gives both library models, the library fit and the classify options "
    "it suggests",
)
def damage(bam_file: str, library_type: str, output_format: str) -> None:
    """Estimate ancient DNA damage rates from a BAM or CRAM file aligned to rCRS.

    Counts C->T at the 5' end of reads and, at the 3' end, G->A (double-stranded library)
    or C->T (single-stranded), on both strands, against the bundled rCRS, and subtracts
    the rate inside reads (true variants and errors). Also says which library type the
    damage fits, from the substitutions only one type makes, or "cannot tell"; this
    never changes --library-type. Exits 2 if BAM_FILE does not exist or cannot be
    opened; 1 if it is not a regular file or not alignments eveHap can read, or if
    nothing could be measured.
    """
    unreadable = not_a_file(bam_file)
    if unreadable is not None:
        shown = as_typed_line(bam_file)
        click.echo(f"Error: {COULD_NOT_ESTIMATE}: {shown}: {unreadable}", err=True)
        sys.exit(EXIT_INPUT_FAILED)
    if output_format == "text":
        click.echo(f"Analyzing: {as_typed_line(bam_file)}")
        click.echo(f"Library: {library_type}")
    try:
        stats, fit = measure_libraries(bam_file, library=library_type)
    except (OSError, InputError) as e:
        echo_traceback(e)
        message = as_typed_line(str(e))
        if not message.lower().startswith(COULD_NOT_ESTIMATE):  # the message says it already
            message = f"{COULD_NOT_ESTIMATE}: {message}"
        click.echo(f"Error: {message}", err=True)
        sys.exit(1)
    if output_format == "json":
        report = damage_report.json_report(bam_file, stats, fit, library_type)
        click.echo(json.dumps(report, indent=2))
        return
    for line in damage_report.text_lines(stats, fit, library_type):
        click.echo(line)


main.add_command(download)
main.add_command(install_skill)


@main.command()
def version() -> None:
    """Show version information and bundled resources."""
    click.echo(f"eveHap v{__version__}")
    click.echo(f"Package directory: {as_typed_line(str(PACKAGE_DIR))}")

    # Show bundled resources (always available, no download required)
    click.echo("\nBundled resources (offline-ready):")

    click.echo("\n  Phylotrees:")
    for alias, path in [
        ("rsrs", BUNDLED_TREE_RSRS),
        ("rcrs", BUNDLED_TREE_RCRS),
        ("rcrs17", Path(TREE_TYPES["rcrs17"]["tree"])),
    ]:
        if path.exists():
            size_kb = path.stat().st_size / 1024
            click.echo(f"    ✓ --tree-type {alias}  ({path.name}, {size_kb:.1f} KB)")
        else:
            click.echo(f"    ✗ --tree-type {alias}  (not found)")

    click.echo("\n  References:")
    if BUNDLED_REFERENCE.exists():
        size_kb = BUNDLED_REFERENCE.stat().st_size / 1024
        click.echo(
            f"    ✓ {BUNDLED_REFERENCE.name}  (the rCRS every input is read against, "
            f"{size_kb:.1f} KB)"
        )
    else:
        click.echo(f"    ✗ {BUNDLED_REFERENCE.name}  (not found)")
    if BUNDLED_RSRS.exists():
        size_kb = BUNDLED_RSRS.stat().st_size / 1024
        shown = as_typed_line(str(BUNDLED_RSRS))
        click.echo(f"    ✓ {BUNDLED_RSRS.name}  ({shown}, {size_kb:.1f} KB)")
    else:
        click.echo(f"    ✗ {BUNDLED_RSRS.name}  (not found)")

    click.echo("\n  Sources (full notices: evehap/data/NOTICE):")
    for source in bundled_sources():
        click.echo(
            f"    Source: {source.file}  {source.source}  ({source.short_commit}; {source.short_licence})"
        )

    click.echo("\nDownloadable resources:")
    for name, info in DOWNLOAD_RESOURCES.items():
        click.echo(f"    {name}: {info['description']}")

    click.echo("\nExample usage:")
    click.echo("  # Using bundled resources (offline-ready):")
    click.echo("  evehap classify sample.bam")
    click.echo("")
    click.echo("  # Download and use the mitoLeaf tree (6,409 nodes):")
    click.echo("  evehap download --outdir ./evehap_data/")
    click.echo(
        "  evehap classify sample.bam --tree-type mitoleaf "
        "--tree ./evehap_data/mitoleaf_tree.json"
    )


if __name__ == "__main__":
    main()
