"""What a run's rows were made with, for every row (TASKS.md G5).

Each row carries it, rather than a header the format has no room for: rows merged from
several runs (the pipelines' merge keeps only the first file's header) keep their own.
"""

import hashlib
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, Tuple

from evehap import __version__

#: Bytes hashed at a time
_CHUNK = 1 << 20

#: The TSV columns of a Provenance, in order; JSON has the same keys under ``provenance``
PROVENANCE_COLUMNS: Tuple[str, ...] = (
    "evehap_version",
    "tree_sha256",
    "weights_sha256",
    "reference",
    "reference_sha256",
    "options",
)


def file_sha256(path: Optional[str]) -> Optional[str]:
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
        weights_sha256: sha256 of the weights file; None when the tree is scored without one
        reference: ``rcrs`` for the bundled rCRS, else the --reference path as given
        reference_sha256: sha256 of the reference FASTA
        options: The options that can change a call, with the values used (defaults
            filled in), as ``name=value`` pairs separated by ``;`` in a fixed order
    """

    evehap_version: str
    tree_sha256: Optional[str]
    weights_sha256: Optional[str]
    reference: str
    reference_sha256: Optional[str]
    options: str

    def to_dict(self) -> Dict[str, Optional[str]]:
        """The JSON object: PROVENANCE_COLUMNS and their values."""
        return {name: getattr(self, name) for name in PROVENANCE_COLUMNS}


def options_text(options: Tuple[Tuple[str, object], ...]) -> str:
    """``name=value`` pairs joined by ``;``: True and False as on and off, None as empty."""

    def shown(value: object) -> str:
        if isinstance(value, bool):
            return "on" if value else "off"
        return "" if value is None else str(value)

    return ";".join(f"{name}={shown(value)}" for name, value in options)


def run_provenance(
    tree_path: str,
    weights_path: Optional[str],
    reference: str,
    reference_path: str,
    options: Tuple[Tuple[str, object], ...],
) -> Provenance:
    """The Provenance of a run: hashes of the files it read, and its options.

    Args:
        tree_path: The tree file read
        weights_path: The weights file read, or None
        reference: How the row names the reference (``rcrs`` or the path given)
        reference_path: The reference FASTA read
        options: (name, value) of each option that can change a call
    """
    return Provenance(
        evehap_version=__version__,
        tree_sha256=file_sha256(tree_path),
        weights_sha256=file_sha256(weights_path),
        reference=reference,
        reference_sha256=file_sha256(reference_path),
        options=options_text(options),
    )


def reference_name(reference: Optional[str], bundled: Path) -> str:
    """``rcrs`` for the bundled reference (no --reference, or --reference rcrs or its
    path), else the --reference path as given."""
    if reference is None or reference == "rcrs" or Path(reference) == bundled:
        return "rcrs"
    return reference
