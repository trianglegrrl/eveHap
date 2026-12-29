"""The steps of a classify run, shared by ``evehap classify`` and ``evehap.classify``
(TASKS.md I1): check the options, load the tree, its weights and the reference, and name
the rows. The command and the function read their options into one ``ClassifyOptions``
and call the same steps, so that their rows cannot differ.

Nothing here exits or uses click. An option that cannot be used raises ``OptionError``
(the command's usage error, exit 2; a ValueError from Python); a tree, weights or
reference that cannot be loaded raises ``ReferenceDataError`` (exit 3). Warnings and
progress lines go to stderr as they happen.
"""

import os
import warnings
from collections.abc import Iterable, Iterator, Sequence
from contextlib import contextmanager
from dataclasses import replace
from pathlib import Path
from typing import (
    Any,
    NamedTuple,
)

from evehap.adapters.bam import DEFAULT_MIN_DEPTH
from evehap.adapters.vcf_calls import MIN_MAJOR_ALLELE_FRACTION
from evehap.core.classifier import UNWEIGHTED_LOW_DEPTH, WEIGHTS_MIN_READ_DEPTH, Classifier
from evehap.core.damage import DamageFilter
from evehap.core.derived_weights import weights_sha256
from evehap.core.library import DOUBLE_STRANDED, LIBRARY_TYPES
from evehap.core.phylotree import Phylotree
from evehap.core.reported import DEFAULT_TOP_N
from evehap.core.roots import (
    RootNotInferredError,
    RootSequenceError,
    rcrs_sequence,
    rsrs_root_sequence,
)
from evehap.debug import echo_traceback
from evehap.download_pins import DOWNLOAD_RESOURCES, pinned_mismatch
from evehap.errors import InputError, OptionError, ReferenceDataError
from evehap.formats import FORMAT_CHOICES, detect_format
from evehap.inputs import (
    check_callable_bed,
    file_error_reason,
    refuse_include_filtered,
    refuse_sample_id,
    run_apart,
)
from evehap.messages import say
from evehap.output.provenance import Provenance, reference_name, run_provenance
from evehap.output.result import HaplogroupResult, as_typed_line
from evehap.reference_fasta import ReferenceRefused, rcrs_name
from evehap.resources import TREE_TYPES
from evehap.tree_store import looked_in, manifest_note, resolve_tree

BUNDLED_REFERENCE: Path = Path(TREE_TYPES["rcrs"]["reference"])


#: The bundled tree used without --tree-type (TASKS.md D1, owner decision 2026-12-02)
DEFAULT_TREE_TYPE = "rcrs"


#: The --tree-type of a mitoLeaf JSON tree (TASKS.md A9): not bundled, so it needs
#: --tree, a .json file (``evehap download`` fetches it); scored with weights derived from
#: its own branch counts (``evehap.core.derived_weights``, TASKS.md A35), because the
#: bundled weights belong to the bundled trees. A .json --tree without --tree-type is read
#: as this type; with rcrs or rsrs it is refused, as is any other file with this type
MITOLEAF_TREE_TYPE = "mitoleaf"


#: --root: the root sequence a --tree XML file is read from, in place of inferring it
ROOT_CHOICES = {"rcrs": rcrs_sequence, "rsrs": rsrs_root_sequence}

#: --tree-type's choices: the bundled trees, then mitoLeaf
TREE_TYPE_CHOICES = (*TREE_TYPES, MITOLEAF_TREE_TYPE)

#: The choices of the options that take one, by keyword: the command's click.Choice and
#: ``evehap.classify``'s check are both made from these (TASKS.md I1)
OPTION_CHOICES: dict[str, tuple[str, ...]] = {
    "tree_type": TREE_TYPE_CHOICES,
    "input_format": FORMAT_CHOICES,
    "root": tuple(ROOT_CHOICES),
    "library_type": LIBRARY_TYPES,
}


class Range(NamedTuple):
    """The numbers an option takes: from ``low`` (excluded if ``low_open``) up to
    ``high`` (None: no limit), integers only if ``integer``."""

    low: float
    high: float | None
    low_open: bool
    integer: bool


#: The ranges of the numeric options, by keyword, for click's IntRange or FloatRange and
#: ``evehap.classify``'s check alike
OPTION_RANGES: dict[str, Range] = {
    "min_depth": Range(1, None, False, True),
    "min_major_fraction": Range(0.5, 1.0, True, False),
    "top_n": Range(1, None, False, True),
}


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


#: What to do about a --tree file that cannot be used
TREE_FIX = "give another --tree, or leave --tree out to use the bundled tree"


#: What to do about a --tree path that does not exist
TREE_NOT_FOUND_FIX = (
    "give the path of a PhyloTree XML or mitoLeaf JSON tree, or leave --tree out to use "
    "the bundled tree"
)


#: What to do about a mitoLeaf --tree file that cannot be read
MITOLEAF_TREE_FIX = (
    "evehap download fetches the pinned mitoLeaf tree; or give another --tree, or a "
    "bundled --tree-type"
)


#: Said after a bundled file that is missing
INCOMPLETE_INSTALLATION = "the installation is incomplete: reinstall evehap"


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


class ClassifyOptions(NamedTuple):
    """The options of ``evehap classify`` that decide its rows, with its defaults: the
    command and ``evehap.classify`` read their options into one, and share the steps
    below, so that their rows cannot differ (TASKS.md I1). ``tree_type`` None is
    --tree-type not given: rcrs, or mitoleaf for a .json --tree."""

    tree_type: str | None = None
    input_format: str = "auto"
    tree: str | None = None
    reference: str | None = None
    root: str | None = None
    damage_filter: bool = False
    library_type: str | None = None
    min_depth: int | None = None
    min_major_fraction: float | None = None
    method: str = "auto"
    top_n: int | None = None
    sample_id: str | None = None
    include_filtered: bool = False
    callable_bed: str | None = None


class CheckedOptions(NamedTuple):
    """What ``check_options`` makes of the options: the tree type the tree is read as,
    the BAMAdapter keywords given, the read-level damage filter, and the --callable-bed
    positions."""

    tree_type: str
    bam_options: dict[str, Any]
    dmg_filter: DamageFilter | None
    callable_positions: frozenset[int] | None


class PreparedRun(NamedTuple):
    """A run ready to read its inputs (``load_run``): the classifier, the damage filter,
    the adapter's arguments (``get_adapter``), the rows' ``tree`` and provenance."""

    classifier: Classifier
    dmg_filter: DamageFilter | None
    adapter_args: tuple
    tree: str
    provenance: Provenance

    def named(self, rows: Iterable[HaplogroupResult]) -> list[HaplogroupResult]:
        """``rows`` with the run's tree and provenance. A row scored unweighted because
        its reads are below the depth floor (``UNWEIGHTED_LOW_DEPTH``, TASKS.md A35) names
        no weights: the derived table did not score it."""
        unweighted = replace(self.provenance, weights_sha256=None)
        return [
            replace(
                row,
                tree=self.tree,
                provenance=unweighted if UNWEIGHTED_LOW_DEPTH in row.warnings else self.provenance,
            )
            for row in rows
        ]


def check_options(input_files: Sequence[str], options: ClassifyOptions) -> CheckedOptions:
    """Refuse what the options cannot do for ``input_files`` (OptionError, exit 2),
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
    refuse_include_filtered(options.include_filtered, input_files, options.input_format)
    callable_positions = check_callable_bed(options.callable_bed, input_files, options.input_format)
    if options.tree == "":
        raise OptionError(
            "--tree is empty: give a tree file's path or name, or leave --tree out to use "
            "the bundled tree"
        )
    tree_type = _tree_type_for(options.tree, options.tree_type)
    _check_root(options.root, options.tree, tree_type)
    return CheckedOptions(tree_type, bam_options, dmg_filter, callable_positions)


def load_run(options: ClassifyOptions, checked: CheckedOptions, quiet: bool) -> PreparedRun:
    """Check the reference, hash the tree and weights, and load the classifier;
    ReferenceDataError (exit 3) if one cannot be read. Unless ``quiet``, say which tree
    and reference are used."""
    tree_type, root = checked.tree_type, options.root
    # A tree named without its path is found in the data directory first (TASKS.md H11):
    # the rows are then those of the same run given that path
    tree, found_notes = resolve_tree(options.tree, tree_type == MITOLEAF_TREE_TYPE)
    for note in () if quiet else found_notes:
        say(note)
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
    provenance = _naming_derived_weights(provenance, classifier.phylotree)
    return PreparedRun(classifier, dmg_filter, adapter_args, tree or tree_type, provenance)


def _naming_derived_weights(provenance: Provenance, phylotree: Phylotree) -> Provenance:
    """``provenance`` for a tree scored with weights derived from its own branch counts
    (a mitoLeaf tree, TASKS.md A35): no weights file was read, so ``weights_sha256`` is
    that of the derived table as text, which only the loaded tree gives. Any other
    tree's is returned as it is."""
    derived = phylotree.derived_weights
    if derived is None or provenance.weights_sha256 is not None:
        return provenance
    return replace(provenance, weights_sha256=weights_sha256(derived))


def _provenance(
    tree: str | None,
    tree_type: str,
    reference: str | None,
    sequence: str,
    options: tuple[tuple[str, object], ...],
) -> Provenance:
    """The run's provenance (TASKS.md G5): the tree and weights ``_load_classifier``
    reads, hashed, the reference as given and its rCRS ``sequence``, and ``options``;
    ReferenceDataError (exit 3), as for a file that cannot be loaded, if one cannot be
    read."""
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
    library_type: str | None,
    min_depth: int | None,
    min_major_fraction: float | None,
) -> tuple[dict[str, Any], DamageFilter | None]:
    """The BAMAdapter keyword arguments given and the read-level damage filter (TASKS.md
    A7), after refusing read-only options for any input without reads, and --library-type
    without --damage-filter."""
    bam_options = {
        name: value
        for name, value in (("min_depth", min_depth), ("min_major_fraction", min_major_fraction))
        if value is not None
    }
    if library_type is not None and not damage_filter:
        raise OptionError("--library-type sets what --damage-filter drops; give both")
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


def _tree_path(tree: str | None, tree_type: str) -> str:
    """The --tree file (``load_run`` has looked a bare name up in the data directory), or
    the bundled tree for --tree-type; ReferenceDataError (exit 3) if it is missing."""
    if tree:
        if Path(tree).exists():
            return tree
        # --tree takes a path; a bundled tree's name is chosen with --tree-type
        hint = f" (did you mean --tree-type {tree}?)" if tree in TREE_TYPES else ""
        where = looked_in() if Path(tree).name == tree and not hint else ""
        raise ReferenceDataError(
            f"Error: Tree file not found: {as_typed_line(tree)}{where}{hint}; "
            f"{TREE_NOT_FOUND_FIX}"
        )
    tree_path = str(TREE_TYPES[tree_type]["tree"])
    if not Path(tree_path).exists():
        raise ReferenceDataError(
            f"Error: Bundled {tree_type} tree not found at {as_typed_line(tree_path)}; "
            f"{INCOMPLETE_INSTALLATION}"
        )
    return tree_path


def _check_root(root: str | None, tree: str | None, tree_type: str) -> None:
    """Refuse --root but with a PhyloTree XML --tree: the bundled trees' roots are known,
    and a mitoLeaf tree is rooted at rCRS.

    Raises:
        OptionError: For --root without --tree, or with a mitoLeaf tree
    """
    if root is None:
        return
    if not tree:
        raise OptionError(
            "--root states the root of a --tree file; give --tree, or leave --root out"
        )
    if tree_type == MITOLEAF_TREE_TYPE:
        raise OptionError(
            "--root applies to a PhyloTree XML --tree; mitoLeaf is rCRS; leave --root out"
        )


def _reference_path(reference: str | None, tree_type: str) -> str:
    """The --reference override (``rcrs`` for the bundled one), or the bundled reference;
    ReferenceDataError (exit 3) if it is missing."""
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


def _tree_type_for(tree: str | None, tree_type: str | None) -> str:
    """The tree type a --tree file is read as: ``mitoleaf`` for a JSON file when
    --tree-type was not given (``tree_type`` None), else --tree-type (rcrs when not
    given).

    Raises:
        OptionError: For --tree-type mitoleaf with a file that is not .json, or
            --tree-type rcrs or rsrs with a .json file
    """
    if not tree:
        return tree_type or DEFAULT_TREE_TYPE
    is_json = tree.lower().endswith(".json")
    if is_json and tree_type is None:
        return MITOLEAF_TREE_TYPE
    tree_type = tree_type or DEFAULT_TREE_TYPE
    if tree_type == MITOLEAF_TREE_TYPE and not is_json:
        raise OptionError(
            "--tree-type mitoleaf reads a mitoLeaf JSON tree (a .json file); "
            f"{as_typed_line(tree)} is not one; give --tree-type rcrs or rsrs for a "
            "PhyloTree XML tree"
        )
    if tree_type != MITOLEAF_TREE_TYPE and is_json:
        raise OptionError(
            f"--tree-type {tree_type} reads a PhyloTree XML tree; {as_typed_line(tree)} is a "
            "JSON tree: give --tree-type mitoleaf, or leave --tree-type out"
        )
    return tree_type


def _weights_path(tree_type: str) -> str | None:
    """The weights file a tree is scored with: the --tree-type's, for a bundled or a
    custom XML tree; none for a mitoLeaf tree (``MITOLEAF_TREE_TYPE``), which derives its
    weights from its own branch counts. It is what ``_load_classifier`` loads and
    ``_provenance`` hashes. Exit 3, naming the file, if it is missing (a tree error's hint
    about tree formats does not apply)."""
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


def _tree_line(tree: str | None, tree_type: str) -> str:
    """The progress line naming the tree used: the bundled one for --tree-type, or the
    --tree file with the weights it is scored with (TASKS.md D1)."""
    if tree and tree_type == MITOLEAF_TREE_TYPE:
        return (
            f"Tree: {as_typed_line(tree)} (a mitoLeaf tree, weighted by its own branch counts; "
            f"reads below {WEIGHTS_MIN_READ_DEPTH:g}x mean depth are scored unweighted)"
        )
    if tree:
        return f"Tree: {as_typed_line(tree)} (a custom tree, with the {tree_type} weights)"
    return f"Tree type: {tree_type} ({TREE_TYPES[tree_type]['description']})"


@contextmanager
def _tree_warnings(tree_path: str, ignore: tuple[type, ...] = ()) -> Iterator[None]:
    """Say what loading ``tree_path`` warns of as one line each on stderr, naming the
    file, in place of Python's warning format (TASKS.md B19); a warning of the ``ignore``
    class is dropped. They follow ``-q``'s rule for the tree's own notes: always said."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        yield
    for item in caught:
        if not issubclass(item.category, ignore):
            say(f"Warning: {as_typed_line(f'{tree_path}: {item.message}')}")


def _load_phylotree(
    tree_path: str,
    weights_path: str | None,
    reference_path: str,
    tree_line: str,
    quiet: bool,
    root: str | None = None,
) -> Phylotree:
    """Load the tree, from the --root ``root`` if given, and, unless ``quiet``, say which
    tree and reference are used (``tree_line``); ReferenceDataError (exit 3) if the tree
    cannot be read, its root cannot be inferred, or it has no haplogroup."""
    root_sequence = ROOT_CHOICES[root]() if root else None
    try:
        with _tree_warnings(tree_path):
            phylotree = Phylotree.load(tree_path, weights_path, root_sequence)
        if len(phylotree.nodes) <= 1:
            raise ReferenceDataError(
                f"Error: the tree {as_typed_line(tree_path)} has no haplogroups; {TREE_FIX}"
            )
        _warn_if_not_pinned(tree_path)
        _say_tree_source(tree_path, quiet)
        if not quiet:
            shown_tree = as_typed_line(Path(tree_path).name)
            # The loader adds a top node, "root", that is not one of the file's haplogroups
            say(
                f"Using phylotree: {shown_tree} ({len(phylotree.nodes) - 1} haplogroups"
                f"{_unscored_text(phylotree)})"
            )
            say(f"Using reference: {as_typed_line(Path(reference_path).name)}")
            say(tree_line)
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


def _tree_hint(error: BaseException, root: str | None, default: str) -> str:
    """What to do about a tree that could not be loaded: for a root error, give the other
    --root or none (with --root), or pass --root (without); else ``default``."""
    if root is not None and isinstance(error, RootSequenceError):
        other = "rsrs" if root == "rcrs" else "rcrs"
        return f"the tree does not fit --root {root}: give --root {other} or leave --root out"
    if isinstance(error, RootNotInferredError):
        return ROOT_HINT
    return default


def _is_bundled_tree(tree_path: str, tree_type: str) -> bool:
    """Whether the file at ``tree_path`` is ``tree_type``'s bundled tree, byte for byte;
    False for one that cannot be read (it is reported when it is loaded)."""
    bundled = Path(TREE_TYPES[tree_type]["tree"])
    path = Path(tree_path)
    try:
        if path.stat().st_size != bundled.stat().st_size:
            return False
        return path.read_bytes() == bundled.read_bytes()
    except OSError:
        return False


def _warn_if_build17_under_another_type(tree_path: str, tree_type: str) -> bool:
    """Warn when a --tree file is the bundled Build 17 rCRS tree, byte for byte, read as
    another --tree-type: it is then scored with that type's weights (TASKS.md E6). The
    exit code does not change. Whether it warned."""
    if tree_type == "rcrs17" or not _is_bundled_tree(tree_path, "rcrs17"):
        return False
    say(
        f"Warning: {as_typed_line(tree_path)}: this is the PhyloTree Build 17 rCRS tree; give "
        "--tree-type rcrs17 to score it with its own weights"
    )
    return True


def _warn_of_another_trees_weights(tree_path: str, tree_type: str) -> None:
    """Warn, under -q too, that a --tree file which is not ``tree_type``'s bundled tree
    is scored with that type's weights (TASKS.md H11): only the "Tree:" information line
    said so, and -q hides it. A mitoLeaf tree is scored with weights of its own."""
    if tree_type == MITOLEAF_TREE_TYPE or _is_bundled_tree(tree_path, tree_type):
        return
    say(
        f"Warning: {as_typed_line(tree_path)}: this is not the bundled {tree_type} tree, and "
        f"is scored with the weights of --tree-type {tree_type}, which were made for that tree"
    )


def _warn_if_not_pinned(tree_path: str) -> None:
    """Warn when a file named as ``evehap download`` names the mitoLeaf tree is not the
    tree it pins (an older eveHap downloaded whatever the site served)."""
    resource = DOWNLOAD_RESOURCES["mitoleaf-tree"]
    if Path(tree_path).name != resource["filename"]:
        return
    stale = pinned_mismatch(Path(tree_path), resource["sha256"])
    if stale is not None:
        say(
            f"Warning: {as_typed_line(tree_path)} is not the pinned mitoLeaf tree ({stale}); "
            "evehap download fetches it"
        )


def _say_tree_source(tree_path: str, quiet: bool) -> None:
    """Say what the manifest beside a downloaded tree records (TASKS.md H11): its source
    and sha256 unless ``quiet``; always, as a warning, that the file has changed since."""
    note = manifest_note(tree_path)
    if note is not None and (note[1] or not quiet):
        say(note[0])


def _unscored_text(phylotree: Phylotree) -> str:
    """``, N polys unscored`` for a tree with polys it never scores, else nothing."""
    unscored = phylotree.unscored_poly_count()
    return f", {unscored:,} polys unscored" if unscored else ""


def _check_reference(reference_path: str) -> str:
    """The name of the reference FASTA's rCRS sequence (``reference_fasta.rcrs_name``,
    TASKS.md M6); OptionError (exit 2) if it holds none, ReferenceDataError (exit 3) if it
    cannot be read."""
    try:
        return rcrs_name(reference_path)
    except ReferenceRefused as e:
        raise OptionError(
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
    tree: str | None,
    tree_type: str,
    reference_path: str,
    method: str,
    quiet: bool,
    top_n: int = DEFAULT_TOP_N,
    root: str | None = None,
) -> Classifier:
    """The classifier for the tree chosen (read from the --root ``root`` if given),
    listing ``top_n`` alternatives. It is given the bundled rCRS; ``reference_path``,
    already checked to hold it, is only named."""
    tree_path = _tree_path(tree, tree_type)
    said = bool(tree) and _warn_if_build17_under_another_type(tree_path, tree_type)
    # A custom --tree is scored with the --tree-type's weights; a missing file exits 3
    weights_path = _weights_path(tree_type)
    tree_line = _tree_line(tree, tree_type)
    phylotree = _load_phylotree(tree_path, weights_path, reference_path, tree_line, quiet, root)
    if tree and not said:  # once the tree has loaded: one that cannot gets its error alone
        _warn_of_another_trees_weights(tree_path, tree_type)
    return Classifier(
        phylotree,
        method=method,
        reference=rcrs_sequence(),
        weights_path=weights_path,
        top_n=top_n,
    )


def _require_reads(option: str, input_files: Sequence[str], input_format: str) -> None:
    """Refuse an option that only reads can honour for any input without them.

    --damage-filter drops deaminated bases at read ends (TASKS.md A7); --min-depth and
    --min-major-fraction count reads (A19). A VCF, FASTA, HSD or array file has no reads,
    so the option would silently do nothing.

    Raises:
        OptionError: If any input is not BAM/CRAM
    """
    for input_file in input_files:
        fmt = input_format if input_format != "auto" else detect_format(input_file)
        if fmt != "bam":
            raise OptionError(
                f"{option} needs reads: it works on BAM/CRAM input only, and "
                f"{as_typed_line(input_file)} is {fmt}; leave {option} out for it"
                f"{run_apart(input_files, 'BAM and CRAM files')}"
            )
