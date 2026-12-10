"""Command-line interface for eveHap.

Provides a simple CLI for haplogroup classification from various input formats.
"""

import json
import sys
from pathlib import Path
from typing import (
    Any,
    List,
    NamedTuple,
    NoReturn,
    Optional,
    Union,
)

import click

from evehap import __version__
from evehap.adapters.base import InputAdapter
from evehap.core.classifier import check_method
from evehap.core.library import DOUBLE_STRANDED, LIBRARY_TYPES
from evehap.core.library_fit import measure_libraries
from evehap.core.phylotree import Phylotree, UnweightedTreeWarning
from evehap.core.profile import AlleleProfile
from evehap.core.reported import DEFAULT_TOP_N
from evehap.core.roots import (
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
from evehap.errors import InputError, OptionError, ReferenceDataError
from evehap.exit_codes import EXIT_INPUT_FAILED, EXIT_INTERRUPTED, EXIT_REFERENCE_DATA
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
from evehap.resources import (  # noqa: F401 - re-exported, as before the move (TASKS.md I1)
    DATA_DIR,
    PACKAGE_DIR,
    TREE_TYPES,
)
from evehap.run import (  # noqa: F401 - re-exported, as before the move (TASKS.md I1)
    BUNDLED_REFERENCE,
    DEFAULT_TREE_TYPE,
    INCOMPLETE_INSTALLATION,
    MITOLEAF_TREE_TYPE,
    OPTION_CHOICES,
    OPTION_RANGES,
    ROOT_CHOICES,
    TREE_FIX,
    TREE_FORMATS_HINT,
    TREE_INFO_ERRORS,
    TREE_NOT_FOUND_FIX,
    ClassifyOptions,
    _check_reference,
    _reference_path,
    _tree_hint,
    _tree_warnings,
    check_options,
    load_run,
)
from evehap.skill_install import install_skill

# Legacy aliases for backwards compatibility (cast to Path for type safety)
BUNDLED_TREE_RSRS: Path = Path(TREE_TYPES["rsrs"]["tree"])
BUNDLED_TREE_RCRS: Path = Path(TREE_TYPES["rcrs"]["tree"])
DEFAULT_WEIGHTS: Path = Path(TREE_TYPES["rsrs"]["weights"])


#: Tree file suffixes ``info`` reads as trees, and the format each names
TREE_SUFFIXES = {".xml": "PhyloTree XML", ".json": "mitoLeaf JSON"}


#: What ``info`` says of a tree nested deeper than Python's recursion goes
TOO_DEEP = "the tree is nested too deeply to read"

#: What to do about a file ``info`` cannot read as a tree
INFO_TREE_FIX = "check the file, or give another tree"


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


def _click_range(name: str) -> Union[click.IntRange, click.FloatRange]:
    """The click type of a numeric option, from its range in ``OPTION_RANGES``."""
    low, high, low_open, integer = OPTION_RANGES[name]
    if integer:
        return click.IntRange(int(low), None if high is None else int(high), min_open=low_open)
    return click.FloatRange(low, high, min_open=low_open)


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
    type=click.Choice(OPTION_CHOICES["tree_type"]),
    help="Tree: rcrs (rCRS-rooted Forensic Update, as in Haplogrep 3), rsrs (RSRS-rooted), "
    "rcrs17 (PhyloTree Build 17, rCRS-rooted) or mitoleaf (a downloaded tree, given with "
    "--tree)",
)
@click.option(
    "--format",
    "input_format",
    default="auto",
    type=click.Choice(OPTION_CHOICES["input_format"]),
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
    type=click.Choice(sorted(OPTION_CHOICES["root"])),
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
    type=click.Choice(OPTION_CHOICES["library_type"]),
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
    type=_click_range("min_depth"),
    default=None,
    help="BAM/CRAM only: reads needed to call a position  [default: 1]",
)
@click.option(
    "--min-major-fraction",
    type=_click_range("min_major_fraction"),
    default=None,
    help="BAM/CRAM only: share of the reads the commonest base needs for a call. Below "
    "1.0, one read disagreeing with all the others is also tolerated from 4 reads up; "
    "at 1.0 every read must agree. A site not called is not scored: it is HETEROPLASMY when 10 or more reads "
    "deep with 3 or more minor-allele reads, else counted in unresolved_mixed_sites  "
    "[default: 0.9]",
)
@click.option(
    "--top-n",
    type=_click_range("top_n"),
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
    try:
        checked = check_options(input_files, options)
    except OptionError as e:
        raise _usage_error(e) from e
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
    except OptionError as e:
        raise _usage_error(e) from e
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


def _usage_error(error: OptionError) -> click.UsageError:
    """The usage error (exit 2) of an option that cannot be used: "Invalid value for" the
    option when the error names one."""
    if error.param_hint is not None:
        return click.BadParameter(str(error), param_hint=error.param_hint)
    return click.UsageError(str(error))


def _exit_reference_data(error: ReferenceDataError) -> NoReturn:
    """Print why the tree, its weights or the reference cannot be used, and exit 3."""
    click.echo(str(error), err=True)
    sys.exit(EXIT_REFERENCE_DATA)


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


def _warn_if_reference(reference: Optional[str]) -> None:
    """Say on stderr, under -q too, that --reference is deprecated, if it was given."""
    if reference is not None:
        click.echo(REFERENCE_DEPRECATED, err=True)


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
    except OptionError as e:
        raise _usage_error(e) from e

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
