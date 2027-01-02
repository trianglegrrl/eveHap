"""Downloading a tree eveHap is not pinned to (TASKS.md H11): the mitoLeaf tree at a named
or the latest commit (``evehap download --tree-version``), or a tree file from a URL the
user gives (``--url``, a ``.xml`` or ``.json`` file, or a zip archive holding one).

eveHap records no checksum for either, so each is saved with a manifest beside it
(``evehap.tree_store``) holding where it came from and the sha256 of what was fetched,
and the messages say it is not verified unless ``--sha256`` was given. The body is read
within the limits of ``evehap.downloads``, checked in memory, written to a temporary file
and renamed. A file name never comes from the server; nothing fetched is executed, and
an archive is never unpacked: the tree member is read, up to its limit, and the
``weights.txt`` beside it, if there is one, which is checked line by line and saved under
the tree's name (TASKS.md H12, ``evehap.tree_weights``).
"""

import hashlib
import io
import os
import re
import tempfile
import urllib.parse
import urllib.request
import uuid
import zipfile
import zlib
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, NamedTuple

from evehap import __version__
from evehap.core.mitoleaf_json import tree_from_bytes
from evehap.core.phylotree import Phylotree
from evehap.download_checks import DownloadFailed
from evehap.download_http import Deadline, scheme_opener
from evehap.download_pins import BYTES_PER_MB, MAX_TREE_JSON_BYTES
from evehap.downloads import (
    DOWNLOAD_DEADLINE,
    DOWNLOAD_ERRORS,
    DOWNLOAD_TIMEOUT,
    IDENTITY,
    BodySize,
    _check_deadline,
    _check_declared,
    _check_encoding,
    _content_length,
    _stream_body,
)
from evehap.tree_store import (
    MANIFEST_SUFFIX,
    MITOLEAF_PREFIX,
    TREE_FILE_SUFFIXES,
    read_manifest,
    versioned_tree_name,
    write_manifest,
)
from evehap.tree_weights import (
    MANIFEST_FILE,
    MANIFEST_MEMBER,
    MANIFEST_SHA256,
    MAX_WEIGHTS_BYTES,
    PACKAGE_WEIGHTS_NAME,
    WeightsRefused,
    checked_text,
    weights_name,
    weights_of_text,
)

#: The schemes a URL, and a redirect from it, may have
ALLOWED_SCHEMES: tuple[str, ...] = ("https",)

#: Most bytes of a file fetched from a URL, and of a tree read out of an archive; a JSON
#: tree is held to the pinned tree's limit, which its check's memory was measured at
MAX_URL_BYTES = 64 * BYTES_PER_MB

#: Where a mitoLeaf commit is resolved (a branch, ``HEAD`` or a short commit to the full
#: one) and where the tree at a commit is served
MITOLEAF_COMMITS_API = "https://api.github.com/repos/forensicgenomics/mitoLeaf/commits"
MITOLEAF_TREE_AT = (
    "https://raw.githubusercontent.com/forensicgenomics/mitoLeaf/{commit}/docs/data/tree.json"
)

#: --tree-version's words, and what a commit given in full or in part looks like
PINNED, LATEST = "pinned", "latest"
COMMIT_PATTERN = re.compile(r"[0-9a-f]{7,40}")
FULL_COMMIT = re.compile(r"[0-9a-f]{40}")
SHA256_PATTERN = re.compile(r"[0-9a-f]{64}")

#: Most bytes of the reply that names a commit: it is 40 characters
MAX_COMMIT_REPLY = 1024

#: A file name eveHap will write: letters, digits, dot, underscore and hyphen, not
#: starting with a dot or hyphen
SAFE_NAME = re.compile(r"[A-Za-z0-9_][A-Za-z0-9._-]{0,99}")
UNSAFE_CHARACTER = re.compile(r"[^A-Za-z0-9._-]")
ARCHIVE_SUFFIX = ".zip"

#: How an archive member may be compressed: a deflated member is read a piece at a time,
#: so the limit on its size bounds the memory; bzip2 and LZMA expand a whole block first
#: (a 291-byte archive with a forged size took 437 MB)
ARCHIVE_COMPRESSIONS = (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED)

#: Said of a tree no checksum was given or recorded for
NOT_VERIFIED = "Not verified"


class BadRequest(ValueError):
    """An option that cannot be used: the command's usage error (exit 2)."""


class Fetched(NamedTuple):
    """A tree fetched and checked, not yet saved: its bytes, what was downloaded (the
    archive, when the tree was read out of one) and the archive member it was; the
    ``weights.txt`` that lay beside it in the archive, checked, and its member name."""

    tree: bytes
    downloaded: bytes
    member: str | None = None
    weights: bytes | None = None
    weights_member: str | None = None


def checked_version(value: str) -> str:
    """--tree-version as used: ``pinned``, ``latest`` or a commit in lower case.

    Raises:
        BadRequest: If it is none of those
    """
    version = value.strip().lower()
    if version in (PINNED, LATEST) or COMMIT_PATTERN.fullmatch(version):
        return version
    raise BadRequest(
        f"--tree-version takes {PINNED}, {LATEST} or a mitoLeaf commit (7 to 40 hex digits), "
        f"not {value!r}"
    )


def checked_sha256(value: str | None) -> str | None:
    """--sha256 in lower case; BadRequest if it is not 64 hex digits."""
    if value is None:
        return None
    if not SHA256_PATTERN.fullmatch(value.strip().lower()):
        raise BadRequest("--sha256 takes the 64 hex digits of a sha256")
    return value.strip().lower()


def checked_url(url: str) -> urllib.parse.SplitResult:
    """``url`` split, if it is one a tree may be fetched from: an allowed scheme, a host,
    no user name or password.

    Raises:
        BadRequest: If it is not
    """
    try:
        parts = urllib.parse.urlsplit(url.strip())
        host = parts.hostname
    except ValueError as e:
        raise BadRequest(f"--url is not a URL: {e}") from e
    allowed = " or ".join(ALLOWED_SCHEMES)
    if parts.scheme.lower() not in ALLOWED_SCHEMES or not host:
        raise BadRequest(f"--url takes an {allowed} URL (https://HOST/PATH)")
    if "@" in parts.netloc:
        raise BadRequest("--url must not hold a user name or password")
    return parts


def recorded_url(parts: urllib.parse.SplitResult) -> str:
    """The URL as a manifest and a message give it: without its query and fragment, which
    may hold a token."""
    return urllib.parse.urlunsplit((parts.scheme, parts.netloc, parts.path, "", ""))


def tree_file_name(name: str | None, parts: urllib.parse.SplitResult) -> str:
    """The file name a URL's tree is saved under: ``--name``, else the last part of the
    URL's path with every other character made ``_`` (an archive's ``.zip`` becomes
    ``.xml``). Never anything the server sent.

    Raises:
        BadRequest: If the name is not a safe .xml or .json file name, or is one of
            eveHap's own (``mitoleaf_...``, a manifest)
    """
    if name is None:
        last = urllib.parse.unquote(parts.path).rstrip("/").rpartition("/")[2]
        derived = UNSAFE_CHARACTER.sub("_", last).lstrip(".-")
        if derived.lower().endswith(ARCHIVE_SUFFIX):
            derived = derived[: -len(ARCHIVE_SUFFIX)] + ".xml"
        chosen, how = derived, "the URL does not end in a usable file name: give --name NAME"
    else:
        chosen, how = name, "--name takes a file name of letters, digits, '.', '_' and '-'"
    if not SAFE_NAME.fullmatch(chosen) or not chosen.lower().endswith(TREE_FILE_SUFFIXES):
        raise BadRequest(f"{how}, ending .xml (PhyloTree XML) or .json (mitoLeaf JSON)")
    lower = chosen.lower()  # a file system may not tell the cases apart
    if lower.startswith(MITOLEAF_PREFIX) or lower.endswith(MANIFEST_SUFFIX):
        raise BadRequest(
            f"{chosen} is a name eveHap keeps for its own files: give another with --name"
        )
    return chosen


def read_url(url: str, most: int, what: str, accept: str | None = None) -> bytes:
    """The body at ``url``, at most ``most`` bytes, read within DOWNLOAD_DEADLINE;
    redirects go only to ALLOWED_SCHEMES. ``what`` names it in a refusal.

    Raises:
        DownloadFailed: Past a limit, cut short or sent encoded
        OSError: If the server cannot be reached or answers with an error
    """
    headers = {"Accept-Encoding": IDENTITY, **({"Accept": accept} if accept else {})}
    body = io.BytesIO()
    with Deadline(DOWNLOAD_DEADLINE) as deadline:
        try:
            request = urllib.request.Request(url, headers=headers)
            opener = scheme_opener(deadline, ALLOWED_SCHEMES)
            with opener.open(request, timeout=DOWNLOAD_TIMEOUT) as response:
                _check_encoding(response.headers)
                declared = _content_length(response.headers.get("Content-Length"))
                size = BodySize(declared, most, what)
                _check_declared(size)
                _stream_body(response, body, size, deadline)
        except DOWNLOAD_ERRORS:
            _check_deadline(deadline)
            raise
    content = body.getvalue()
    if declared is not None and len(content) < declared:
        raise DownloadFailed(f"the server sent {len(content)} of the {declared} bytes it announced")
    if not content:
        raise DownloadFailed("the server returned an empty file")
    return content


def resolve_commit(version: str) -> str:
    """The full mitoLeaf commit ``version`` names: itself when given in full, else what
    the GitHub API answers for it (``latest`` is the default branch's newest).

    Raises:
        DownloadFailed: If the reply is not a commit
        OSError: If the API cannot be reached, or knows no such commit (HTTP 404, 422)
    """
    if FULL_COMMIT.fullmatch(version):
        return version
    ref = "HEAD" if version == LATEST else version
    reply = read_url(
        f"{MITOLEAF_COMMITS_API}/{ref}",
        MAX_COMMIT_REPLY,
        "a commit's name",
        accept="application/vnd.github.sha",
    )
    commit = reply.decode("ascii", "replace").strip().lower()
    if not FULL_COMMIT.fullmatch(commit):
        raise DownloadFailed("the GitHub API did not answer with a commit (40 hex digits)")
    return commit


def _check_tree(content: bytes, name: str) -> None:
    """Raise DownloadFailed unless ``content`` is a tree of the format ``name``'s suffix
    says: a mitoLeaf JSON tree eveHap loads whole, or XML with a haplogroup element."""
    if name.lower().endswith(".json"):
        _check_mitoleaf(content)
        return
    head = content[:4096].lstrip(b"\xef\xbb\xbf \t\r\n").lower()
    if not head.startswith(b"<") or head.startswith((b"<!doctype html", b"<html")):
        raise DownloadFailed("the file is not XML (an HTML page, or another format)")
    if b"<haplogroup" not in content:
        raise DownloadFailed("the file is not a PhyloTree XML tree: it has no <haplogroup> element")


def _check_mitoleaf(content: bytes) -> None:
    """Raise DownloadFailed unless eveHap's mitoLeaf reader loads ``content`` whole: its
    shape, every poly, and H2a2a1 replayed to rCRS (a version it cannot read is refused
    here, not at classify)."""
    try:
        tree_from_bytes(content)
        with tempfile.TemporaryDirectory(prefix="evehap-tree-") as directory:
            scratch = Path(directory) / "tree.json"
            scratch.write_bytes(content)
            Phylotree.load_mitoleaf(str(scratch))
    except (ValueError, RecursionError) as e:
        raise DownloadFailed(f"eveHap cannot read it as a mitoLeaf tree: {e}") from e


def _tree_member(archive: zipfile.ZipFile, member: str | None) -> zipfile.ZipInfo:
    """The one member of ``archive`` to read: ``member`` by its exact name, else the only
    ``tree.xml`` or ``tree.json``, else the only .xml or .json file.

    Raises:
        DownloadFailed: If there is no such member, or more than one
    """
    files = [info for info in archive.infolist() if not info.is_dir()]
    if member is not None:
        named = [info for info in files if info.filename == member]
        if len(named) != 1:
            raise DownloadFailed(f"the archive has no member named {member!r}")
        return named[0]
    trees = [i for i in files if i.filename.lower().endswith(TREE_FILE_SUFFIXES)]
    usual = [i for i in trees if i.filename.rpartition("/")[2].lower() in ("tree.xml", "tree.json")]
    chosen = usual if len(usual) == 1 else trees
    if len(chosen) != 1:
        names = ", ".join(repr(i.filename) for i in trees[:10]) or "none"
        raise DownloadFailed(
            f"the archive holds {len(trees)} .xml or .json files ({names}): name the tree "
            "with --member"
        )
    return chosen[0]


def _member_bytes(archive: zipfile.ZipFile, info: zipfile.ZipInfo, most: int, what: str) -> bytes:
    """The member ``info`` of ``archive``, at most ``most`` bytes; ``what`` names what it
    would be.

    Raises:
        DownloadFailed: If it is compressed in a way eveHap does not read, or too large
    """
    if info.compress_type not in ARCHIVE_COMPRESSIONS:
        raise DownloadFailed(
            f"{info.filename!r} in the archive is compressed in a way eveHap does "
            "not read (only stored and deflated members are): unpack it yourself "
            "and give the tree with --tree PATH"
        )
    if info.file_size > most:
        raise DownloadFailed(
            f"{info.filename!r} in the archive is {info.file_size} bytes, more than "
            f"the {most} {what} can be"
        )
    with archive.open(info) as handle:
        content = handle.read(most + 1)
    if len(content) > most:
        raise DownloadFailed(f"{info.filename!r} in the archive is more than {most} bytes")
    return content


def _weights_beside(archive: zipfile.ZipFile, tree: zipfile.ZipInfo) -> zipfile.ZipInfo | None:
    """The one ``weights.txt`` in the directory of ``archive`` that holds the XML tree
    member ``tree``, as a Haplogrep 3 tree package has it; None if there is none, two of
    that name, or the tree is not XML."""
    if not tree.filename.lower().endswith(".xml"):
        return None
    wanted = tree.filename.rpartition("/")[0:2]
    beside = [
        info
        for info in archive.infolist()
        if not info.is_dir()
        and info.filename.rpartition("/")[0:2] == wanted
        and info.filename.rpartition("/")[2] == PACKAGE_WEIGHTS_NAME
    ]
    return beside[0] if len(beside) == 1 else None


def _checked_weights(content: bytes, member: str) -> bytes:
    """``content``, the archive member ``member``, if it passes the check of a weights
    file someone gives (``evehap.tree_weights``).

    Raises:
        DownloadFailed: If it does not: a tree is not kept with weights that cannot score it
    """
    try:
        weights_of_text(checked_text(content))
    except WeightsRefused as e:
        raise DownloadFailed(
            f"{member!r} in the archive, the tree's weights, cannot be used: {e}"
        ) from e
    return content


def tree_from_archive(content: bytes, member: str | None, most: int) -> Fetched:
    """The tree in the zip archive ``content`` with its member name, and the weights
    beside it: the tree member read, at most ``most`` bytes, and its ``weights.txt``;
    nothing is unpacked to disk.

    Raises:
        DownloadFailed: If it is not a zip, the member is not found, or it is too large;
            if the weights beside the tree cannot be used
    """
    weights, weights_member = None, None
    try:
        with zipfile.ZipFile(io.BytesIO(content)) as archive:
            info = _tree_member(archive, member)
            tree = _member_bytes(archive, info, most, "a tree")
            beside = _weights_beside(archive, info)
            if beside is not None:
                weights_member = beside.filename
                weights = _member_bytes(archive, beside, MAX_WEIGHTS_BYTES, "a weights file")
    except (zipfile.BadZipFile, zlib.error, NotImplementedError, RuntimeError, EOFError) as e:
        raise DownloadFailed(f"the file is not a zip archive eveHap can read: {e}") from e
    if weights is not None and weights_member is not None:
        weights = _checked_weights(weights, weights_member)
    return Fetched(tree, content, info.filename, weights, weights_member)


def fetch_url_tree(url: str, name: str, sha256: str | None, member: str | None) -> Fetched:
    """The tree at ``url``, checked: against ``sha256`` when given (of the file
    downloaded, the archive if it is one), then as a tree of ``name``'s format.

    Raises:
        DownloadFailed: If a check fails
        OSError: If the download fails
    """
    most = MAX_TREE_JSON_BYTES if name.lower().endswith(".json") else MAX_URL_BYTES
    is_archive = urllib.parse.urlsplit(url).path.lower().endswith(ARCHIVE_SUFFIX)
    downloaded = read_url(url, MAX_URL_BYTES if is_archive else most, name)
    found = hashlib.sha256(downloaded).hexdigest()
    if sha256 is not None and found != sha256:
        raise DownloadFailed(f"sha256 {found} ({len(downloaded)} bytes), expected {sha256}")
    if member is not None and not is_archive:
        raise DownloadFailed("--member names a file in a .zip archive; the URL is not one")
    fetched = (
        tree_from_archive(downloaded, member, most)
        if is_archive
        else Fetched(downloaded, downloaded)
    )
    _check_tree(fetched.tree, name)
    return fetched


def fetch_mitoleaf_tree(commit: str) -> Fetched:
    """The mitoLeaf tree at ``commit``, loaded whole by eveHap's reader before it is kept.

    Raises:
        DownloadFailed: If it is not a tree eveHap reads
        OSError: If the download fails
    """
    name = versioned_tree_name(commit)
    content = read_url(MITOLEAF_TREE_AT.format(commit=commit), MAX_TREE_JSON_BYTES, name)
    _check_tree(content, name)
    return Fetched(content, content)


def _write_whole(dest: Path, content: bytes) -> None:
    """Write ``content`` to ``dest`` through a temporary file beside it, then rename."""
    part = dest.with_name(f".{dest.name}.{uuid.uuid4().hex}.part")
    try:
        with open(part, "xb") as handle:
            handle.write(content)
        os.replace(part, dest)
    finally:
        part.unlink(missing_ok=True)


def save_tree(dest: Path, fetched: Fetched, record: dict[str, Any]) -> dict[str, Any]:
    """Write the fetched tree to ``dest`` through a temporary file, the weights fetched
    with it under the tree's name (``weights_name``), then its manifest (``record`` and
    the sha256, size, date and version); the manifest written."""
    manifest = {
        **record,
        "file": dest.name,
        "sha256": hashlib.sha256(fetched.tree).hexdigest(),
        "size": len(fetched.tree),
        "downloaded": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "evehap_version": __version__,
    }
    if fetched.member is not None:
        archive_sha256 = hashlib.sha256(fetched.downloaded).hexdigest()
        manifest = {**manifest, "member": fetched.member, "archive_sha256": archive_sha256}
    if fetched.weights is not None:
        manifest = {
            **manifest,
            MANIFEST_FILE: weights_name(dest.name),
            MANIFEST_MEMBER: fetched.weights_member,
            MANIFEST_SHA256: hashlib.sha256(fetched.weights).hexdigest(),
        }
        _write_whole(dest.with_name(weights_name(dest.name)), fetched.weights)
    _write_whole(dest, fetched.tree)
    write_manifest(dest, manifest)
    return manifest


def _weights_kept(dest: Path, manifest: dict[str, Any]) -> bool:
    """Whether the weights the manifest of ``dest`` records are there unchanged; True when
    it records none."""
    recorded = manifest.get(MANIFEST_SHA256)
    if recorded is None:
        return True
    try:
        weights = dest.with_name(weights_name(dest.name)).read_bytes()
    except OSError:
        return False
    return bool(hashlib.sha256(weights).hexdigest() == recorded)


def kept_as_recorded(dest: Path, expected: dict[str, str | None]) -> bool:
    """Whether ``dest`` is there, unchanged since its manifest was written, as are the
    weights saved with it, and the manifest's fields are ``expected``. A None is not
    compared: only a --sha256 not given is passed so, since the same request without it
    asks for the same file."""
    manifest = read_manifest(dest) if dest.is_file() else None
    if manifest is None:
        return False
    try:
        unchanged = hashlib.sha256(dest.read_bytes()).hexdigest() == manifest["sha256"]
    except OSError:
        return False
    asked = all(manifest.get(k) == value for k, value in expected.items() if value is not None)
    return unchanged and _weights_kept(dest, manifest) and asked
