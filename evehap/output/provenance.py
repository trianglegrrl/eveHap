"""What a run's rows were made with, for every row (TASKS.md G5).

Each row carries it, rather than a header the format has no room for: rows merged from
several runs (the pipelines' merge keeps only the first file's header) keep their own.
"""

import hashlib
from dataclasses import dataclass
from pathlib import Path

from evehap import __version__
from evehap.core.roots import rcrs_sequence

#: Bytes hashed at a time
_CHUNK = 1 << 20

#: The TSV columns of a Provenance, in order; JSON has the same keys under ``provenance``
PROVENANCE_COLUMNS: tuple[str, ...] = (
    "evehap_version",
    "tree_sha256",
    "weights_sha256",
    "reference",
    "reference_sequence",
    "reference_md5",
    "options",
)


def file_sha256(path: str | None) -> str | None:
    """The sha256 of the file at ``path`` as hex; None for no path."""
    if path is None:
        return None
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(_CHUNK), b""):
            digest.update(chunk)
    return digest.hexdigest()


@dataclass(frozen=True)
class Provenance:
    """The program, data and options a row was classified with.

    Attributes:
        evehap_version: The eveHap version
        tree_sha256: sha256 of the tree file (the tree's name is the row's ``tree``)
        weights_sha256: sha256 of the weights file; for a mitoLeaf tree, which has none,
            of the table derived from the tree as text
            (``evehap.core.derived_weights.weights_sha256``)
        reference: ``rcrs`` for the bundled rCRS, else the --reference path as given
        reference_sequence: The name of the reference's rCRS sequence
            (``evehap.reference_fasta.rcrs_name``)
        reference_md5: md5 of the rCRS every input was read against (upper case, as a
            SAM ``@SQ M5``): the bundled rCRS, whatever the reference file holds besides
        options: The options that can change a call, with the values used (defaults
            filled in), as ``name=value`` pairs separated by ``;`` in a fixed order
    """

    evehap_version: str
    tree_sha256: str | None
    weights_sha256: str | None
    reference: str
    reference_sequence: str
    reference_md5: str
    options: str

    def to_dict(self) -> dict[str, str | None]:
        """The JSON object: PROVENANCE_COLUMNS and their values."""
        return {name: getattr(self, name) for name in PROVENANCE_COLUMNS}


def options_text(options: tuple[tuple[str, object], ...]) -> str:
    """``name=value`` pairs joined by ``;``: True and False as on and off, None as empty."""

    def shown(value: object) -> str:
        if isinstance(value, bool):
            return "on" if value else "off"
        return "" if value is None else str(value)

    return ";".join(f"{name}={shown(value)}" for name, value in options)


def run_provenance(
    tree_path: str,
    weights_path: str | None,
    reference: str,
    reference_sequence: str,
    options: tuple[tuple[str, object], ...],
) -> Provenance:
    """The Provenance of a run: hashes of the tree and weights it read, the reference as
    named and its rCRS sequence, and its options. The reference file is not hashed: a
    whole-genome FASTA is gigabytes, and nothing but the bundled rCRS is read from it.

    Args:
        tree_path: The tree file read
        weights_path: The weights file read, or None
        reference: How the row names the reference (``rcrs`` or the path given)
        reference_sequence: The name of the reference's rCRS sequence
        options: (name, value) of each option that can change a call
    """
    return Provenance(
        evehap_version=__version__,
        tree_sha256=file_sha256(tree_path),
        weights_sha256=file_sha256(weights_path),
        reference=reference,
        reference_sequence=reference_sequence,
        reference_md5=hashlib.md5(rcrs_sequence().encode()).hexdigest(),
        options=options_text(options),
    )


def reference_name(reference: str | None, bundled: Path) -> str:
    """``rcrs`` for the bundled reference (no --reference, or --reference rcrs or its
    path, however reached), else the --reference path as given."""
    if reference is None or reference == "rcrs" or Path(reference).resolve() == bundled.resolve():
        return "rcrs"
    return reference
