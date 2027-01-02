"""A tree's own weights file: which file scores a ``--tree``, and the check of a file
someone gives (TASKS.md H12, ``docs/design/tree-own-weights.md``).

The bundled weights files are read as they always were (``evehap.core.weights``). A file
given with ``--weights``, or saved by ``evehap download`` from a tree's archive, is
untrusted input: it is read once, whole, and checked line by line here before it scores
anything, and then checked against the tree. The pin of a downloaded file, the check, the
row's ``weights_sha256`` and the table the scorer is given all come from those bytes: the
file is not opened again, so what was checked is what scores. Nothing here uses click or
exits.
"""

import hashlib
import math
import re
from pathlib import Path
from typing import TYPE_CHECKING, NamedTuple

from evehap.core.derived_weights import branch_counts, weight_keys
from evehap.core.weights import BACK_MUTATION_MARK
from evehap.errors import InputError, ReferenceDataError
from evehap.messages import say
from evehap.output.result import as_typed_line
from evehap.tree_store import read_manifest

if TYPE_CHECKING:
    from evehap.core.phylotree import Phylotree

#: ``--weights none``: every mutation weighs the same (a file of this name is ``./none``)
NO_WEIGHTS = "none"

#: Most bytes of a weights file read: the bundled ones are 130 to 150 KB
MAX_WEIGHTS_BYTES = 16 * 1024 * 1024

#: The weights of Haplogrep's files, which a mutation without a line is in the middle of
#: (``KulczynskiScorer.DEFAULT_WEIGHT``)
LIGHTEST, HEAVIEST = 1.0, 10.0

#: The last position of the rCRS
LAST_POSITION = 16569

#: A mutation as a weights file spells one: a position, ``.N`` or ``.X`` for an insertion,
#: letters (bases, IUPAC codes, ``d`` for a deletion; Haplogrep's files also have a bare
#: position), and back-mutation marks
MUTATION = re.compile(r"([1-9][0-9]{0,4})(\.(?:[1-9][0-9]{0,3}|X))?[A-Za-z]{0,64}!{0,4}")

#: How many mutations a warning names of each kind
SHOWN = 5

#: What follows the name of a tree's file, without its suffix, in the name of the weights
#: file ``evehap download`` saves from the same archive
WEIGHTS_SUFFIX = ".weights.txt"

#: The weights file of a Haplogrep 3 tree package, beside its ``tree.xml``
PACKAGE_WEIGHTS_NAME = "weights.txt"

#: The fields a tree's manifest records of the weights saved with it
#: (``evehap.tree_store.MANIFEST_TEXT``)
MANIFEST_FILE, MANIFEST_MEMBER, MANIFEST_SHA256 = (
    "weights_file",
    "weights_member",
    "weights_sha256",
)


#: How a run's weights were chosen (``Weights.how``): the --tree-type's (a mitoLeaf tree:
#: derived from the tree), the --weights file, --weights none, or the file a download
#: saved with the tree
BY_TYPE, GIVEN, NONE, RECORDED = "type", "given", "none", "recorded"

#: What to do about a --weights file that cannot be used
WEIGHTS_FIX = (
    "give the tree's own weights file with --weights, or --weights none to weigh every "
    "mutation the same"
)


class WeightsRefused(InputError):
    """A weights file cannot be used: the message says what is wrong with it."""


class _NotPinned(Exception):
    """A downloaded weights file is not the one its manifest records: the sha256 found."""


class Checked(NamedTuple):
    """A weights file that passed the check: each mutation's weight as the scorer looks it
    up, and the mutations as the file writes them, in its order."""

    weights: dict[str, float]
    written: tuple[str, ...]


class Fit(NamedTuple):
    """How a weights file fits a tree: how many mutations the tree scores, how many of the
    file's lines name a mutation the tree writes, the tree's mutations without a line (they
    weigh the default) and the lines that name no mutation of the tree, both sorted."""

    mutations: int
    named: int
    no_weight: tuple[str, ...]
    unknown: tuple[str, ...]


def weights_name(tree_name: str) -> str:
    """The name of the weights file saved with the tree file named ``tree_name``."""
    return str(Path(tree_name).with_suffix("")) + WEIGHTS_SUFFIX


def _content(path: str) -> bytes:
    """The file's bytes, read once: at most ``MAX_WEIGHTS_BYTES``, and one more of a file
    that is too large.

    Raises:
        WeightsRefused: If it is not a regular file
        OSError: If it cannot be read
    """
    file = Path(path)
    if not file.exists():
        raise WeightsRefused("no such file")
    if not file.is_file():
        raise WeightsRefused("not a file")
    with open(file, "rb") as handle:
        return handle.read(MAX_WEIGHTS_BYTES + 1)


def checked_text(content: bytes) -> str:
    """``content`` as the text of a weights file.

    Raises:
        WeightsRefused: If it is too large or is not UTF-8 text
    """
    if len(content) > MAX_WEIGHTS_BYTES:
        raise WeightsRefused(f"more than {MAX_WEIGHTS_BYTES} bytes: not read")
    try:
        return content.decode("utf-8")
    except UnicodeDecodeError as e:
        raise WeightsRefused(f"not UTF-8 text (byte {e.start + 1})") from e


def _line_weight(number: int, line: str) -> tuple[str, float]:
    """The mutation and weight of a line that is not blank or a comment.

    Raises:
        WeightsRefused: Naming the line, if either cannot be read or the weight is outside
            Haplogrep's range
    """
    parts = line.split("\t")
    mutation = parts[0].strip()
    shown = ascii(mutation[:40])
    match = MUTATION.fullmatch(mutation)
    if match is None or int(match[1]) > LAST_POSITION:
        raise WeightsRefused(
            f"line {number}: {shown} is not a mutation as a weights file spells one "
            "(73G, 8281d, 573.XC, 152C!)"
        )
    if len(parts) < 2:
        raise WeightsRefused(f"line {number}: {shown} has no weight: a tab, then a number")
    try:
        weight = float(parts[1])
    except ValueError:
        raise WeightsRefused(
            f"line {number}: the weight of {shown}, {ascii(parts[1][:40])}, is not a number"
        ) from None
    if math.isnan(weight) or not LIGHTEST <= weight <= HEAVIEST:
        raise WeightsRefused(
            f"line {number}: the weight of {shown} is {weight:g}; a weight is a number "
            f"from {LIGHTEST:g} to {HEAVIEST:g}"
        )
    return mutation, weight


def weights_of_text(text: str) -> Checked:
    """The weights in the text of a weights file, every line checked: a mutation, a tab and
    a weight, further columns ignored; blank and ``#`` lines skipped. A back mutation
    (``X!``) gives ``X`` its weight when ``X`` has no line, as the lenient reader does
    (``evehap.core.weights``).

    Raises:
        WeightsRefused: Naming the first line that cannot be used; for a mutation given two
            weights; for a file with no mutation
    """
    weights: dict[str, float] = {}
    first_line: dict[str, int] = {}
    for number, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        mutation, weight = _line_weight(number, line)
        if weights.get(mutation, weight) != weight:
            raise WeightsRefused(
                f"line {number}: {mutation} has another weight on line {first_line[mutation]}"
            )
        weights[mutation] = weight
        first_line.setdefault(mutation, number)
    if not weights:
        raise WeightsRefused("no mutation in the file: each line is a mutation, a tab, a weight")
    written = tuple(weights)
    for mutation in written:
        if mutation.endswith(BACK_MUTATION_MARK):
            weights.setdefault(mutation[: -len(BACK_MUTATION_MARK)], weights[mutation])
    return Checked(weights, written)


def checked_weights(path: str) -> Checked:
    """The weights file at ``path``, checked whole.

    Raises:
        WeightsRefused: If the file cannot be used; the message does not name the file
        OSError: If it cannot be read
    """
    return weights_of_text(checked_text(_content(path)))


def fit_to_tree(checked: Checked, phylotree: "Phylotree") -> Fit:
    """How the checked file fits ``phylotree``: the mutations are spelled as the scorer
    looks a weight up (``evehap.core.derived_weights.weight_keys``)."""
    scored: set[str] = set()
    for node in phylotree.nodes.values():
        for mutation in node.defining_mutations:
            if mutation.state is not None and not mutation.is_backmutation:
                scored.update(weight_keys(mutation))
    in_tree = set(branch_counts(phylotree)) | scored
    unknown = sorted(set(checked.written) - in_tree)
    return Fit(
        mutations=len(scored),
        named=len(checked.written) - len(unknown),
        no_weight=tuple(sorted(scored - set(checked.weights))),
        unknown=tuple(unknown),
    )


def _some(mutations: tuple[str, ...]) -> str:
    """The first few of ``mutations`` and how many more there are."""
    more = len(mutations) - SHOWN
    return ", ".join(mutations[:SHOWN]) + (f" and {more} more" if more > 0 else "")


def fit_warning(fit: Fit, default_weight: float) -> str | None:
    """What to say of a file that does not fit its tree line for line; None if it does."""
    parts = []
    if fit.no_weight:
        one = len(fit.no_weight) == 1
        parts.append(
            f"{len(fit.no_weight)} of the tree's {fit.mutations} mutations "
            f"{'has' if one else 'have'} no line and {'weighs' if one else 'weigh'} "
            f"{default_weight:.1f} ({_some(fit.no_weight)})"
        )
    if fit.unknown:
        one = len(fit.unknown) == 1
        parts.append(
            f"{len(fit.unknown)} line{'' if one else 's'} name{'s' if one else ''} no "
            f"mutation of the tree ({_some(fit.unknown)})"
        )
    return "; ".join(parts) or None


class Weights(NamedTuple):
    """The weights a run scores its tree with: the file (None: no file) and how it was
    chosen; for a file someone gave (``GIVEN``, ``RECORDED``), which was read once, its
    checked content and the sha256 of the bytes read. The run reads such a file no more:
    it scores with ``checked.weights`` and records ``sha256``."""

    path: str | None
    how: str = BY_TYPE
    checked: Checked | None = None
    sha256: str | None = None

    @property
    def own(self) -> bool:
        """Whether the tree was given weights of its own, or none, in place of its
        --tree-type's."""
        return self.how != BY_TYPE


def _read_once(path: str, how: str, fix: str, pin: str | None = None) -> Weights:
    """The weights file at ``path``, read once: checked, with the sha256 of the bytes
    read. ``pin`` is the sha256 those bytes must have (a download's record); a file with
    another raises ``_NotPinned``. ReferenceDataError (exit 3) naming the file and ``fix``
    if it cannot be read or used."""
    try:
        content = _content(path)
        sha256 = hashlib.sha256(content).hexdigest()
        if pin is not None and sha256 != pin and len(content) <= MAX_WEIGHTS_BYTES:
            raise _NotPinned(sha256)
        return Weights(path, how, weights_of_text(checked_text(content)), sha256)
    except (WeightsRefused, OSError) as e:
        reason = e.strerror if isinstance(e, OSError) and e.strerror else str(e)
        raise ReferenceDataError(
            f"Error reading the weights file {as_typed_line(f'{path}: {reason}')}; {fix}"
        ) from e


def recorded_weights(tree: str) -> Weights | None:
    """The weights ``evehap download`` saved with the tree file ``tree``, if its manifest
    records any: the file named after the tree, beside it, whatever name the manifest
    gives. None without a manifest or without weights in it.

    Raises:
        ReferenceDataError: If the file is gone, is not the one downloaded (the bytes read
            once do not have the manifest's sha256), or fails the check (exit 3): the run
            is not scored with other weights instead
    """
    manifest = read_manifest(Path(tree)) or {}
    recorded = manifest.get(MANIFEST_SHA256)
    if recorded is None:
        return None
    path = Path(tree).with_name(weights_name(Path(tree).name))
    shown, shown_tree = as_typed_line(str(path)), as_typed_line(tree)
    fix = (
        f"give --weights {shown} to use the file as it is, --weights none for no weights, "
        "or run the evehap download command again with --force"
    )
    try:
        return _read_once(str(path), RECORDED, fix, pin=recorded)
    except _NotPinned as e:
        raise ReferenceDataError(
            f"Error: {shown} is not the weights file downloaded with {shown_tree} (sha256 "
            f"{e}; its manifest records {recorded}); {fix}"
        ) from e


def given_weights(given: str) -> Weights:
    """The weights --weights names: no file for ``none``, else the file, checked;
    ReferenceDataError (exit 3) if it cannot be used."""
    if given == NO_WEIGHTS:
        return Weights(None, NONE)
    return _read_once(given, GIVEN, WEIGHTS_FIX)


def check_fit(weights: Weights, tree_path: str, phylotree: "Phylotree", default: float) -> None:
    """Refuse a weights file someone gave that names no mutation of the tree
    (ReferenceDataError, exit 3), and warn on stderr of one that does not fit it line for
    line; nothing for weights that were not given."""
    if weights.checked is None or weights.path is None:
        return
    fit = fit_to_tree(weights.checked, phylotree)
    shown = as_typed_line(weights.path)
    if fit.named == 0:
        raise ReferenceDataError(
            f"Error: the weights file {shown} names no mutation of the tree "
            f"{as_typed_line(tree_path)}: it was made for something else; {WEIGHTS_FIX}"
        )
    warning = fit_warning(fit, default)
    if warning is not None:
        say(f"Warning: {shown}: {warning}")
