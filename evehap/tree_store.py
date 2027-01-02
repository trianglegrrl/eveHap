"""The trees in the data directory: which file a name means, and what each file is
(TASKS.md H11).

``evehap classify --tree-type mitoleaf`` without ``--tree`` reads the pinned mitoLeaf tree
there, and only that one; ``--tree NAME`` reads the file of that name there when ``NAME``
is not an existing path. A tree downloaded at another mitoLeaf version or from a URL has
a manifest beside it (``<file>.manifest.json``) saying where it came from and its sha256,
so a later run can say which tree it read. Nothing here uses click, exits or downloads.
"""

import json
import os
import uuid
from pathlib import Path
from typing import Any, NamedTuple

from evehap.data_dir import DATA_DIR_ENV, NoDataDirectory, data_dir
from evehap.download_pins import (
    DOWNLOAD_RESOURCES,
    MITOLEAF_COMMIT,
    MITOLEAF_TREE_SHA256,
    file_sha256,
    pinned_mismatch,
)
from evehap.errors import ReferenceDataError
from evehap.output.result import as_typed_line

#: The suffixes of the tree files ``--tree`` reads
TREE_FILE_SUFFIXES = (".xml", ".json")

#: What follows a tree's file name in its manifest's
MANIFEST_SUFFIX = ".manifest.json"

#: The pinned mitoLeaf tree's file name, and how every mitoLeaf tree's begins
PINNED_TREE_NAME = str(DOWNLOAD_RESOURCES["mitoleaf-tree"]["filename"])
MITOLEAF_PREFIX = "mitoleaf_"

#: The mitoLeaf tables' file names: JSON, but not trees
NOT_TREES = frozenset(
    str(info["filename"]) for name, info in DOWNLOAD_RESOURCES.items() if name != "mitoleaf-tree"
)

#: Characters of a commit shown, as in a non-pinned mitoLeaf tree's file name
SHORT_COMMIT = 12

#: The text fields of a manifest; ``size`` is its one number. ``url`` is without its query
#: string and ``url_sha256`` the sha256 of the whole URL as given; ``member`` is the archive
#: member read and ``member_requested`` the --member asked for (empty: none given)
MANIFEST_TEXT = (
    "file",
    "source",
    "url",
    "url_sha256",
    "commit",
    "requested",
    "sha256",
    "verified",
    "member",
    "member_requested",
    "archive_sha256",
    # The weights.txt saved from the same archive (TASKS.md H12, evehap.tree_weights)
    "weights_file",
    "weights_member",
    "weights_sha256",
)

#: The command that fetches the pinned mitoLeaf tree
FETCH_PINNED = "evehap download --resource mitoleaf-tree"

#: Most bytes of a manifest read: one is a few hundred
MAX_MANIFEST_BYTES = 64 * 1024


class StoredTree(NamedTuple):
    """A tree file in a directory: its path, its sha256, and what it is in words."""

    path: Path
    sha256: str
    source: str


class Resolved(NamedTuple):
    """The tree a run reads: its path (None: a bundled tree), and the lines that say how
    it was found, for stderr unless the run is quiet."""

    tree: str | None
    notes: tuple[str, ...] = ()


def versioned_tree_name(commit: str) -> str:
    """The file name of the mitoLeaf tree at ``commit``, when it is not the pinned one."""
    return f"mitoleaf_tree.{commit[:SHORT_COMMIT]}.json"


def manifest_path(tree: Path) -> Path:
    """Where the manifest of the tree file ``tree`` is kept."""
    return tree.with_name(tree.name + MANIFEST_SUFFIX)


def read_manifest(tree: Path) -> dict[str, Any] | None:
    """The manifest beside ``tree``: its text fields and ``size``; None if there is none
    or it cannot be read as one (it is a file anyone may have edited)."""
    try:
        with open(manifest_path(tree), "rb") as handle:
            data = json.loads(handle.read(MAX_MANIFEST_BYTES))
    except (OSError, ValueError, RecursionError):
        return None
    if not isinstance(data, dict) or not isinstance(data.get("sha256"), str):
        return None
    fields: dict[str, Any] = {k: data[k] for k in MANIFEST_TEXT if isinstance(data.get(k), str)}
    size = data.get("size")
    return {**fields, "size": size} if type(size) is int else fields


def write_manifest(tree: Path, fields: dict[str, Any]) -> Path:
    """Write ``fields`` as the manifest beside ``tree``, whole or not at all; its path."""
    dest = manifest_path(tree)
    part = dest.with_name(f".{dest.name}.{uuid.uuid4().hex}.part")
    try:
        part.write_text(json.dumps(fields, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        os.replace(part, dest)
    finally:
        part.unlink(missing_ok=True)
    return dest


def source_text(tree: Path, sha256: str) -> str:
    """What the tree file ``tree`` with ``sha256`` is, in words: the pinned mitoLeaf tree
    (by its sha256, whatever its name), what its manifest records, or unknown."""
    if sha256 == MITOLEAF_TREE_SHA256:
        return f"the pinned mitoLeaf tree (commit {MITOLEAF_COMMIT[:SHORT_COMMIT]})"
    manifest = read_manifest(tree)
    if manifest is None:
        return "source not recorded (no manifest)"
    if manifest["sha256"] != sha256:
        return f"changed since it was downloaded (the manifest records sha256 {manifest['sha256']})"
    checked = "sha256 checked" if manifest.get("verified") == "sha256" else "not verified"
    if manifest.get("source") == "mitoleaf" and "commit" in manifest:
        return f"mitoLeaf commit {manifest['commit']}, not the pinned tree ({checked})"
    return f"from {manifest.get('url', 'a URL not recorded')} ({checked})"


def _is_tree_file(path: Path) -> bool:
    """Whether ``path`` is named as a tree: .xml or .json, not hidden, not a manifest or
    a mitoLeaf table."""
    name = path.name
    return (
        name.lower().endswith(TREE_FILE_SUFFIXES)
        and not name.startswith(".")
        and not name.endswith(MANIFEST_SUFFIX)
        and name not in NOT_TREES
        and path.is_file()
    )


def tree_names(directory: Path) -> list[str]:
    """The names of the tree files in ``directory``, sorted; none if it cannot be read."""
    try:
        return sorted(path.name for path in directory.iterdir() if _is_tree_file(path))
    except OSError:
        return []


def stored_trees(directory: Path) -> list[StoredTree]:
    """Every tree file in ``directory`` by name, hashed; one that cannot be read is left
    out."""
    found = []
    for name in tree_names(directory):
        path = directory / name
        try:
            sha256 = file_sha256(path)
        except OSError:
            continue
        found.append(StoredTree(path, sha256, source_text(path, sha256)))
    return found


def _other_versions(directory: Path) -> list[str]:
    """The mitoLeaf trees in ``directory`` other than the pinned one, by name."""
    return [
        name
        for name in tree_names(directory)
        if name.startswith(MITOLEAF_PREFIX) and name != PINNED_TREE_NAME
    ]


def _pinned_tree(directory: Path) -> Resolved:
    """The pinned mitoLeaf tree in ``directory``, for --tree-type mitoleaf without --tree.

    Raises:
        ReferenceDataError: If it is not there; other versions are listed, never picked
    """
    path = directory / PINNED_TREE_NAME
    others = _other_versions(directory)
    if path.is_file():
        _require_pinned(path)
    if not path.is_file():
        listed = "".join(f"\n  --tree {as_typed_line(name)}" for name in others)
        intro = "; other mitoLeaf versions are there, each used by name:" if others else ""
        other_text = f"{intro}{listed}"
        raise ReferenceDataError(
            f"Error: no mitoLeaf tree in the data directory {as_typed_line(str(directory))}: "
            f"run {FETCH_PINNED}, or give --tree PATH{other_text}"
        )
    notes = [f"Tree found in the data directory: {as_typed_line(str(path))}"]
    if others:
        notes.append(
            f"Other mitoLeaf versions there are not used ({as_typed_line(', '.join(others))}): "
            "give one with --tree NAME"
        )
    return Resolved(str(path), tuple(notes))


def _require_pinned(path: Path) -> None:
    """Refuse a file of the pinned tree's name that is not the pinned tree: without
    --tree nothing but the pin says which tree is meant, and another tree under that
    name was read with only a warning (a 56-node tree called an H1a1 sample H).

    Raises:
        ReferenceDataError: If its sha256 is not the pinned one, or it cannot be read
    """
    stale = pinned_mismatch(path, MITOLEAF_TREE_SHA256)
    if stale is not None:
        shown = as_typed_line(str(path))
        raise ReferenceDataError(
            f"Error: {shown} is not the pinned mitoLeaf tree ({as_typed_line(stale)}): run "
            f"{FETCH_PINNED} --force to fetch it again, or give that file with --tree PATH "
            "to read it as it is"
        )


def resolve_tree(tree: str | None, mitoleaf: bool) -> Resolved:
    """The tree file a run reads, for ``--tree`` as given and whether the tree type is
    mitoLeaf. An existing path, or none with a bundled type, is as given. A name that is
    not a path is looked for in the data directory; without ``--tree`` a mitoLeaf run
    reads the pinned tree there.

    Raises:
        ReferenceDataError: If the tree is not found (exit 3)
    """
    if tree is None and not mitoleaf:
        return Resolved(None)
    if tree is not None and (Path(tree).exists() or Path(tree).name != tree):
        return Resolved(tree)  # an existing path wins; a path is never looked up
    try:
        directory = data_dir()
    except NoDataDirectory as e:
        if tree is not None:
            return Resolved(tree)
        raise ReferenceDataError(
            f"Error: --tree-type mitoleaf without --tree reads the tree in the data "
            f"directory, but {e}, or give --tree PATH ({FETCH_PINNED} --outdir DIR fetches it)"
        ) from e
    if tree is None:
        return _pinned_tree(directory)
    found = directory / tree
    if _is_tree_file(found):
        return Resolved(
            str(found), (f"Tree found in the data directory: {as_typed_line(str(found))}",)
        )
    return Resolved(tree)


def looked_in() -> str:
    """``, nor in the data directory DIR`` for the error of a tree name not found; empty
    when there is no data directory."""
    try:
        return f", nor in the data directory {as_typed_line(str(data_dir()))}"
    except NoDataDirectory:
        return f" (no data directory: {DATA_DIR_ENV} is not set)"


def manifest_note(tree_path: str) -> tuple[str, bool] | None:
    """What the manifest beside the tree a run reads says of it, and whether that is a
    warning (the file is no longer the one downloaded); None without a manifest."""
    path = Path(tree_path)
    manifest = read_manifest(path)
    if manifest is None:
        return None
    try:
        sha256 = file_sha256(path)
    except OSError:  # an unreadable tree is reported when it is loaded
        return None
    shown = as_typed_line(tree_path)
    if sha256 != manifest["sha256"]:
        changed = as_typed_line(source_text(path, sha256))
        return f"Warning: {shown} has {changed}; its sha256 is {sha256}", True
    return f"Tree source: {as_typed_line(source_text(path, sha256))}; sha256 {sha256}", False
