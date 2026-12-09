"""``evehap download``: reference sequences and phylotree resources from the web.

Moved out of ``evehap.cli`` unchanged (TASKS.md I8); ``evehap.cli`` registers the command
and re-exports the names below.
"""

import glob
import hashlib
import http.client
import os
import re
import shlex
import stat
import sys
import time
import uuid
from pathlib import Path
from typing import Any, BinaryIO, Dict, List, NamedTuple, Optional, Tuple

import click

from evehap.download_checks import DownloadFailed, check_body
from evehap.download_http import Deadline, opener
from evehap.download_metadata import (
    InterruptedAfterSaving,
    load_metadata,
    read_metadata,
    record_metadata,
)
from evehap.exit_codes import EXIT_INTERRUPTED
from evehap.output.result import as_typed_line

# Where get_resource_path looks by default: the package's data directory, as evehap.cli's
DATA_DIR = Path(__file__).parent / "data"

#: What a download raises: no network, an HTTP error or a file not written (OSError,
#: URLError included), a broken response (HTTPException) or a bad URL or size header
#: (ValueError) (TASKS.md B10)
DOWNLOAD_ERRORS = (OSError, http.client.HTTPException, ValueError)

BYTES_PER_MB = 1024 * 1024

#: Seconds to wait for the server before a download fails
DOWNLOAD_TIMEOUT = 60

#: Seconds to wait for a reply to the HEAD request that reads a resource's metadata,
#: and the most that request may take in all when it is not part of a download
#: (``--check-updates``)
METADATA_TIMEOUT = 10
METADATA_DEADLINE = 60

#: Bytes read from the server at a time: the body goes to disk a piece at a time, so a
#: download never holds more than this in memory before the format check
READ_CHUNK_BYTES = 64 * 1024

#: Seconds one download may take in all. DOWNLOAD_TIMEOUT bounds each read only, so a
#: server sending a little at a time was never stopped; the mitoLeaf tree,
#: the largest resource, takes seconds on an ordinary connection. A read already
#: waiting when the time runs out can add up to DOWNLOAD_TIMEOUT more.
DOWNLOAD_DEADLINE = 600

#: Seconds after which a download's temporary file left unchanged is one a killed
#: download left: twice as long as any download can read (DOWNLOAD_DEADLINE, then one
#: read), leaving the format check after it as long again
STALE_PART_SECONDS = 2 * (DOWNLOAD_DEADLINE + DOWNLOAD_TIMEOUT)

#: The Content-Encoding a download asks for and accepts: the bytes as they are
IDENTITY = "identity"

#: A uuid4's hex, as in the name of a download's temporary file
UUID_HEX_PATTERN = "[0-9a-f]{32}"

#: Largest body each resource may be ("max_bytes" below), far above the file served
#: (FASTA 17 KB, tree 16 MB, motifs 1.6 MB, CSV 0.8 MB) and checked while it streams in:
#: one limit of 1 GiB for all let a 500 MB FASTA through, and its format check, which
#: reads the whole body, took 1.76 GB of memory. A Content-Length above it
#: is refused before reading: http.client raised OverflowError for one too large for an
#: index. The tree's is twice the real file (at 64 MiB a dense tree
#: took 1.2 GB to check); its node count is capped too (``MAX_TREE_NODES``)
MAX_FASTA_BYTES = 1 * BYTES_PER_MB
MAX_TREE_JSON_BYTES = 32 * BYTES_PER_MB
MAX_MOTIFS_JSON_BYTES = 16 * BYTES_PER_MB
MAX_CSV_BYTES = 16 * BYTES_PER_MB

#: The mitoLeaf commit the tree is downloaded from, and the tree's sha256 there
MITOLEAF_TREE_COMMIT = "25b60760d4a58e6f13172d4cf1b01c9750104d01"
MITOLEAF_TREE_SHA256 = "bc881cedd59d16cd0fadfe2ab31f33d4b140c6a69f6a075fefb0e442376b0452"

# Download resources configuration
# Note: 'dest' is relative path within the download directory
DOWNLOAD_RESOURCES: Dict[str, Dict[str, Any]] = {
    # Reference sequences from phylotree.org
    "rsrs": {
        "url": "https://www.phylotree.org/resources/RSRS.fasta",
        "filename": "RSRS.fasta",
        "category": "reference",
        "description": "Reconstructed Sapiens Reference Sequence",
        "max_bytes": MAX_FASTA_BYTES,
    },
    "rcrs": {
        "url": "https://www.phylotree.org/resources/rCRS.fasta",
        "filename": "rCRS.fasta",
        "category": "reference",
        "description": "Revised Cambridge Reference Sequence",
        "max_bytes": MAX_FASTA_BYTES,
    },
    # mitoLeaf phylotree data from forensicgenomics.github.io. The tree is pinned to one
    # commit and its sha256 (TASKS.md A9): the file eveHap's mitoLeaf parser was written
    # and measured against (2026-08-19, 6,409 nodes; tests/fixtures/mitoleaf/README.md)
    "mitoleaf-tree": {
        "url": (
            "https://raw.githubusercontent.com/forensicgenomics/mitoLeaf/"
            f"{MITOLEAF_TREE_COMMIT}/docs/data/tree.json"
        ),
        "sha256": MITOLEAF_TREE_SHA256,
        "filename": "mitoleaf_tree.json",
        "category": "phylotree",
        "description": "Complete phylotree (JSON format, ~15MB)",
        "max_bytes": MAX_TREE_JSON_BYTES,
    },
    "mitoleaf-motifs": {
        "url": "https://forensicgenomics.github.io/mitoLeaf/data/hgmotifs.json",
        "filename": "mitoleaf_motifs.json",
        "category": "phylotree",
        "description": "Haplogroup defining mutations",
        "max_bytes": MAX_MOTIFS_JSON_BYTES,
    },
    "mitoleaf-representatives": {
        "url": "https://forensicgenomics.github.io/mitoLeaf/data/mito_representatives.csv",
        "filename": "mitoleaf_representatives.csv",
        "category": "phylotree",
        "description": "Representative sequences per haplogroup",
        "max_bytes": MAX_CSV_BYTES,
    },
}


def get_resource_path(resource_name: str, download_dir: Optional[Path] = None) -> Path:
    """Get the path for a downloadable resource.

    Args:
        resource_name: Name of the resource
        download_dir: Custom download directory (default: package data dir)

    Returns:
        Path to the resource file
    """
    if resource_name not in DOWNLOAD_RESOURCES:
        raise ValueError(f"Unknown resource: {resource_name}")

    info = DOWNLOAD_RESOURCES[resource_name]
    base_dir = download_dir or DATA_DIR

    return base_dir / str(info["filename"])


def check_for_updates(download_dir: Optional[Path] = None, quiet: bool = True) -> List[str]:
    """Check if any installed resources have updates available.

    Args:
        download_dir: Directory where resources are stored
        quiet: Suppress output

    Returns:
        List of resource names with updates available
    """
    updates = []
    for name, info in DOWNLOAD_RESOURCES.items():
        dest = get_resource_path(name, download_dir)
        if dest.exists():
            if _check_update_available(dest, info["url"]):
                updates.append(name)
                if not quiet:
                    click.echo(f"Update available: {name}", err=True)
    return updates


def _open_url(request: Any, deadline: Deadline, timeout: float = DOWNLOAD_TIMEOUT) -> Any:
    """The response to ``request``, its connections cut at ``deadline`` (the
    deadline covered the body only)."""
    return opener(deadline, request.full_url).open(request, timeout=timeout)


def _get_remote_metadata(url: str, deadline: Optional[Deadline] = None) -> dict:
    """Get remote file metadata (Last-Modified, Content-Length, ETag), within
    ``deadline`` (a download's), or METADATA_DEADLINE when there is none."""
    import urllib.request

    if deadline is None:
        with Deadline(METADATA_DEADLINE) as own:
            return _get_remote_metadata(url, own)
    try:
        req = urllib.request.Request(url, method="HEAD")
        with _open_url(req, deadline, METADATA_TIMEOUT) as response:
            return {
                "last_modified": response.headers.get("Last-Modified"),
                "content_length": response.headers.get("Content-Length"),
                "etag": response.headers.get("ETag"),
            }
    except DOWNLOAD_ERRORS:  # no metadata: the download itself reports the failure
        return {}


def _content_length(value: Any) -> Optional[int]:
    """A Content-Length header as a whole number; None if there is none or it is not
    ASCII digits (``"\u00b2".isdigit()`` is True, but ``int`` refuses it)."""
    text = "" if value is None else str(value).strip()
    return int(text) if text.isascii() and text.isdigit() else None


def _size_mb(metadata: dict) -> Optional[float]:
    """The size in MB from a HEAD reply's Content-Length; None if the server sent none
    or not a whole number (a download goes on without a size line)."""
    length = _content_length(metadata.get("content_length"))
    return None if length is None else length / BYTES_PER_MB


class BodySize(NamedTuple):
    """What a body may be: the length the server announced (None: none), and the most
    bytes the resource saved as ``filename`` can be (its "max_bytes")."""

    declared: Optional[int]
    most: int
    filename: str

    def limit_text(self) -> str:
        """The limit as a refusal names it."""
        return f"the {self.most} bytes {self.filename} can be ({self.most / BYTES_PER_MB:g} MiB)"


def _check_received(total: int, size: BodySize) -> None:
    """Raise DownloadFailed once ``total`` bytes are more than the server announced or
    than the resource can be (a body with no Content-Length had no limit)."""
    if size.declared is not None and total > size.declared:
        raise DownloadFailed(f"the server sent more than the {size.declared} bytes it announced")
    if total > size.most:
        raise DownloadFailed(f"the server sent more than {size.limit_text()}")


def _check_deadline(deadline: Deadline) -> None:
    """Raise DownloadFailed if ``deadline`` has passed: a body that ends then may have
    been cut short by it."""
    if deadline.expired:
        raise DownloadFailed(f"the download took longer than {deadline.seconds:g} seconds")


def _stream_body(response: Any, handle: BinaryIO, size: BodySize, deadline: Deadline) -> int:
    """Copy the body of ``response`` to ``handle`` a piece at a time; the bytes copied.
    Raise DownloadFailed past the limits of ``_check_received``, if the server stops
    partway through a chunked body, or once ``deadline`` has passed."""
    total = 0
    while True:
        try:
            piece = response.read1(READ_CHUNK_BYTES)
        except http.client.IncompleteRead as e:
            _check_deadline(deadline)
            raise DownloadFailed(f"the server stopped after sending {total} bytes") from e
        _check_deadline(deadline)
        if not piece:
            return total
        total += len(piece)
        _check_received(total, size)
        handle.write(piece)


def _save_body(
    dest: Path, response: Any, size: BodySize, deadline: Deadline, sha256: Optional[str] = None
) -> int:
    """Copy the body of ``response`` to a temporary file beside ``dest``, check it
    (``check_body``, and against ``sha256`` if given), then move it into place; the bytes
    saved. A failure never
    leaves a partial ``dest`` or replaces the one there. The temporary file's name is
    this download's own, so two downloads into one directory do not share it;
    it is created with the permissions any new file gets."""
    _remove_stale_parts(dest)
    part = dest.with_name(f".{dest.name}.{uuid.uuid4().hex}.part")
    try:
        with open(part, "xb") as handle:
            saved = _stream_body(response, handle, size, deadline)
        content = part.read_bytes()
        check_body(dest.name, content, size.declared)
        _check_sha256(content, sha256)
        os.replace(part, dest)
    finally:
        part.unlink(missing_ok=True)
    return saved


def file_sha256(path: Path) -> str:
    """The sha256 of the file at ``path``, read a piece at a time."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for piece in iter(lambda: handle.read(READ_CHUNK_BYTES), b""):
            digest.update(piece)
    return digest.hexdigest()


def pinned_mismatch(path: Path, expected: Optional[str]) -> Optional[str]:
    """Why the file at ``path`` is not the pinned one (``expected`` sha256), or None if it
    is, or nothing is pinned. A file that cannot be read is not the pinned one."""
    if expected is None:
        return None
    try:
        found = file_sha256(path)
    except OSError as e:
        return f"it cannot be read: {e.strerror or e}"
    return None if found == expected else f"sha256 {found}, not {expected}"


def _check_sha256(content: bytes, expected: Optional[str]) -> None:
    """Raise DownloadFailed if ``content``'s sha256 is not ``expected`` (when given)."""
    if expected is None:
        return
    found = hashlib.sha256(content).hexdigest()
    if found != expected:
        raise DownloadFailed(
            f"the file's sha256 is {found}, not {expected}, the one eveHap is pinned to"
        )


def _is_our_part(name: str, dest: Path) -> bool:
    """Whether ``name`` is one eveHap gives a temporary file of ``dest``: the body's
    ``.<dest>.<uuid hex>.part``, the metadata's ``.<dest>.meta.<uuid hex>.part``, or
    the single ``.<dest>.part`` of older versions (a glob also matched a
    user's ``.<dest>.counterpart``)."""
    own = rf"\.{re.escape(dest.name)}(?:\.(?:meta\.)?{UUID_HEX_PATTERN})?\.part"
    return re.fullmatch(own, name) is not None


def _remove_stale_parts(dest: Path) -> None:
    """Remove the temporary files of downloads of ``dest`` killed before they could
    finish: regular files eveHap names (``_is_our_part``) unchanged for longer than
    any download can run, so not one another download is still writing. One that
    cannot be removed is left."""
    oldest = time.time() - STALE_PART_SECONDS
    for part in dest.parent.glob(f".{glob.escape(dest.name)}.*"):
        try:
            status = part.lstat()
            if (
                _is_our_part(part.name, dest)
                and stat.S_ISREG(status.st_mode)
                and status.st_mtime < oldest
            ):
                part.unlink()
        except OSError:  # gone already, or not ours to remove: the download goes on
            pass


def _check_encoding(headers: Any) -> None:
    """Raise DownloadFailed if the body is sent with a Content-Encoding other than
    identity in any of its Content-Encoding headers: urllib does not decode it, so the
    compressed bytes would be saved (a gzipped CSV replaced a good one)."""
    for value in headers.get_all("Content-Encoding") or ():  # each header
        encoding = (value or IDENTITY).strip()
        if encoding.lower() != IDENTITY:
            raise DownloadFailed(
                f"the server sent the file with Content-Encoding {encoding!r}, not as it is"
            )


def _check_declared(size: BodySize) -> None:
    """Raise DownloadFailed if the server announced more than the resource can be."""
    if size.declared is not None and size.declared > size.most:
        raise DownloadFailed(
            f"the server announced {size.declared} bytes, more than {size.limit_text()}"
        )


def _check_update_available(dest: Path, url: str) -> bool:
    """Check if remote file is newer than local."""
    return _update_available(load_metadata(dest), url)


def _update_available(local_meta: Dict[str, Any], url: str) -> bool:
    """Whether the file at ``url`` differs from the one ``local_meta`` describes (saved
    metadata, read once); True if there is none."""
    if not local_meta:
        return True  # No metadata = needs download

    remote_meta = _get_remote_metadata(url)
    if not remote_meta:
        return False  # Can't check = assume up to date

    # Compare by ETag first
    if local_meta.get("etag") and remote_meta.get("etag"):
        return bool(local_meta["etag"] != remote_meta["etag"])

    # Compare by Last-Modified
    if local_meta.get("last_modified") and remote_meta.get("last_modified"):
        return bool(local_meta["last_modified"] != remote_meta["last_modified"])

    # Compare by Content-Length as fallback
    if local_meta.get("content_length") and remote_meta.get("content_length"):
        return bool(local_meta["content_length"] != remote_meta["content_length"])

    return False


@click.command()
@click.option(
    "--outdir",
    "-o",
    type=click.Path(),
    required=True,
    help="Directory to save the files in; created if missing",
)
@click.option(
    "--category",
    type=click.Choice(["all", "reference", "phylotree"]),
    default="all",
    show_default=True,
    help="Download only the resources of this category",
)
@click.option(
    "--resource",
    multiple=True,
    help="Download only this resource (repeat for more; --list names them)",
)
@click.option(
    "--force",
    is_flag=True,
    help="Download again a file that is already there",
)
@click.option(
    "--check-updates",
    is_flag=True,
    help="Say which files in --outdir are missing or have a newer version; download nothing",
)
@click.option(
    "--list",
    "list_resources",
    is_flag=True,
    help="List the resources, marking those already in --outdir",
)
def download(
    outdir: str,
    category: str,
    resource: tuple,
    force: bool,
    check_updates: bool,
    list_resources: bool,
) -> None:
    """Download reference sequences and phylotree resources.

    The reference sequences come from phylotree.org, the mitoLeaf tree from the
    mitoLeaf GitHub repository at the commit eveHap is pinned to (its sha256 is
    checked), and the other mitoLeaf files from forensicgenomics.github.io/mitoLeaf.
    Exits 1 if any resource fails; the others are still downloaded.

    \b
    Examples:
        evehap download --outdir ./evehap_data/
        evehap download --outdir ./data/ --resource mitoleaf-tree
        evehap download --outdir ./data/ --check-updates

    \b
    Then use with classify:
        evehap classify sample.bam --tree-type mitoleaf --tree ./evehap_data/mitoleaf_tree.json --reference ./evehap_data/rCRS.fasta
    """
    download_dir = Path(outdir)

    if list_resources:
        _list_resources(download_dir)
        return
    resources_to_download = _chosen_resources(resource, category, outdir)
    if check_updates:
        _check_updates(resources_to_download, download_dir, outdir)
        return

    # Ensure download directory exists
    download_dir.mkdir(parents=True, exist_ok=True)

    failed = _download_all(resources_to_download, download_dir, force)
    _print_summary(download_dir)
    if failed:
        click.echo(f"\nFailed: {', '.join(failed)}", err=True)
        sys.exit(1)


def _download_all(
    resources: Dict[str, Dict[str, Any]], download_dir: Path, force: bool
) -> List[str]:
    """Download each resource; one that fails does not stop the others. The names of
    those that failed. Ctrl-C exits EXIT_INTERRUPTED (click's "Aborted!" exited
    1); the resource being fetched keeps the file it had (unless only its metadata was
    still being saved: InterruptedAfterSaving), and no ``.part`` is left."""
    failed = []
    for name, info in resources.items():
        try:
            if not _download_one(name, info, download_dir / info["filename"], force):
                failed.append(name)
        except InterruptedAfterSaving:
            click.echo(
                f"\nInterrupted after downloading {name}: its new file is in place, but not "
                "its metadata, so --check-updates will report it as needing an update",
                err=True,
            )
            sys.exit(EXIT_INTERRUPTED)
        except KeyboardInterrupt:
            click.echo(
                f"\nInterrupted while downloading {name}; its file, if it had one, was kept",
                err=True,
            )
            sys.exit(EXIT_INTERRUPTED)
    return failed


def _list_resources(download_dir: Path) -> None:
    """``--list``: every resource by category, marked if it is in ``download_dir``."""
    click.echo("Available resources for download:\n")
    for cat in ["reference", "phylotree"]:
        click.echo(f"[{cat}]")
        for name, info in DOWNLOAD_RESOURCES.items():
            if info["category"] == cat:
                dest = download_dir / info["filename"]
                status = "✓" if dest.exists() else "✗"
                click.echo(f"  {status} {name}: {info['description']}")
                click.echo(f"      → {info['filename']}")
        click.echo()


def _chosen_resources(resource: tuple, category: str, outdir: str) -> Dict[str, Dict[str, Any]]:
    """The resources named with --resource, else those of --category; exit 1 naming any
    unknown name."""
    if not resource:
        return {
            name: info
            for name, info in DOWNLOAD_RESOURCES.items()
            if category == "all" or info["category"] == category
        }
    chosen = {name: info for name, info in DOWNLOAD_RESOURCES.items() if name in resource}
    missing = set(resource) - set(chosen.keys())
    if missing:
        unknown = as_typed_line(", ".join(sorted(missing)))
        click.echo(f"Error: Unknown resources: {unknown}", err=True)
        click.echo("", err=True)
        click.echo("Use --list to see available resources:", err=True)
        shown = as_typed_line(shlex.quote(outdir))
        click.echo(f"  evehap download --outdir {shown} --list", err=True)
        sys.exit(1)
    return chosen


def _check_updates(resources: Dict[str, Dict[str, Any]], download_dir: Path, outdir: str) -> None:
    """``--check-updates``: say which resources are missing or have a newer version, and
    the command that fetches them."""
    click.echo(f"Checking for updates in {as_typed_line(str(download_dir))}...\n")
    updates_available = []
    for name, info in resources.items():
        dest = download_dir / info["filename"]
        local_meta, unreadable = read_metadata(dest)
        if unreadable is not None:
            click.echo(
                f"  ! {name}: its saved metadata cannot be read ({unreadable}); taken as missing",
                err=True,
            )
        if not dest.exists():
            click.echo(f"  ✗ {name}: Not downloaded")
            updates_available.append(name)
        elif _update_available(local_meta, info["url"]):
            click.echo(f"  ↑ {name}: Update available")
            updates_available.append(name)
        else:
            click.echo(f"  ✓ {name}: Up to date")
    if updates_available:
        resources_arg = " --resource ".join(updates_available)
        click.echo("\nTo update, run:")
        click.echo(
            f"  evehap download --outdir {as_typed_line(shlex.quote(outdir))} "
            f"--resource {resources_arg} "
            "--force"
        )


def _download_one(name: str, info: Dict[str, Any], dest: Path, force: bool) -> bool:
    """Download one resource to ``dest`` (kept if it exists, unless ``force``), saying
    how it went; False if it failed, and then ``dest`` is as it was."""
    import urllib.error

    if dest.exists() and not force:
        stale = pinned_mismatch(dest, info.get("sha256"))
        if stale is None:
            click.echo(f"✓ {name}: Already exists at {as_typed_line(str(dest))}")
            return True
        # A file an older eveHap downloaded unpinned: fetched again, replaced only once
        # the new one has passed its checks
        click.echo(f"↻ {name}: {as_typed_line(str(dest))} is not the pinned file ({stale})")
    click.echo(f"↓ Downloading {name}...")
    click.echo(f"   {as_typed_line(info['url'])}")
    try:
        with Deadline(DOWNLOAD_DEADLINE) as deadline:
            size, remote_meta = _fetch(info, dest, deadline)
    except urllib.error.HTTPError as e:
        # "HTTP Error 404: Not Found": the reason is the server's; it was reached
        click.echo(f"  ✗ Failed: {as_typed_line(str(e))}", err=True)
        click.echo(
            f"     The server answered but did not send the file (HTTP {e.code}); "
            "try again later, and report it if it persists.",
            err=True,
        )
        return False
    except urllib.error.URLError as e:
        reason = as_typed_line(_reason(e.reason))
        click.echo(f"  ✗ Failed: cannot reach the server: {reason}", err=True)
        click.echo("     Check your network connection and try again.", err=True)
        return False
    except DownloadFailed as e:
        click.echo(f"  ✗ Failed: {as_typed_line(str(e))}; nothing was saved", err=True)
        return False
    except DOWNLOAD_ERRORS as e:
        click.echo(f"  ✗ Error: {as_typed_line(_error_text(e, dest))}", err=True)
        return False
    click.echo(f"  ✓ Downloaded ({size / 1024:.1f} KB)")
    record_metadata(name, dest, remote_meta)  # for update checking
    return True


def _fetch(info: Dict[str, Any], dest: Path, deadline: Deadline) -> Tuple[int, dict]:
    """Download ``info``'s URL to ``dest`` within ``deadline``: the bytes saved and the
    remote metadata. An error once the deadline has passed is DownloadFailed saying so:
    it cut the connection."""
    import urllib.request

    try:
        remote_meta = _get_remote_metadata(info["url"], deadline)
        size_mb = _size_mb(remote_meta)
        if size_mb is not None and size_mb > 1:
            click.echo(f"   Size: {size_mb:.1f} MB")
        request = urllib.request.Request(info["url"], headers={"Accept-Encoding": IDENTITY})
        with _open_url(request, deadline) as response:
            _check_encoding(response.headers)
            declared = _content_length(response.headers.get("Content-Length"))
            limits = BodySize(declared, info["max_bytes"], dest.name)
            _check_declared(limits)
            saved = _save_body(dest, response, limits, deadline, info.get("sha256"))
            return saved, remote_meta
    except DOWNLOAD_ERRORS:
        _check_deadline(deadline)
        raise


def _reason(reason: Any) -> str:
    """A URLError's reason in plain words: an OSError's text without its errno, so
    ``Connection refused``, not ``[Errno 61] Connection refused``."""
    if isinstance(reason, OSError):
        return reason.strerror or str(reason) or type(reason).__name__
    return str(reason)


def _error_text(error: Exception, dest: Path) -> str:
    """A failed download's error in plain words (Python's own text named the
    errno and the hidden temporary file). An error naming a file was met writing
    ``dest``; any other is said as it is, without its errno."""
    if isinstance(error, OSError) and error.filename is not None:
        return f"{dest} cannot be written: {_reason(error)}"
    return _reason(error) if isinstance(error, OSError) else str(error) or type(error).__name__


def _print_summary(download_dir: Path) -> None:
    """Where the files are, and the classify command that uses them (paths quoted)."""
    click.echo(f"\nDownloaded to: {as_typed_line(str(download_dir.absolute()))}")
    click.echo("\nUse with classify:")
    tree_file = as_typed_line(shlex.quote(str(download_dir / "mitoleaf_tree.json")))
    ref_file = as_typed_line(shlex.quote(str(download_dir / "rCRS.fasta")))
    if (download_dir / "mitoleaf_tree.json").exists() and (download_dir / "rCRS.fasta").exists():
        click.echo(
            f"  evehap classify sample.bam --tree-type mitoleaf --tree {tree_file} "
            f"--reference {ref_file}"
        )
    elif (download_dir / "mitoleaf_tree.json").exists():
        click.echo(f"  evehap classify sample.bam --tree-type mitoleaf --tree {tree_file}")
    else:
        click.echo("  evehap classify sample.bam  # bundled resources")
