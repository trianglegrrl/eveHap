"""``evehap download``: reference sequences and phylotree resources from the web.

Moved out of ``evehap.cli`` unchanged (TASKS.md I8); ``evehap.cli`` registers the command
and re-exports the names below.
"""

import glob
import http.client
import json
import os
import re
import shlex
import stat
import sys
import time
import uuid
from pathlib import Path
from typing import Any, BinaryIO, Callable, Dict, List, NamedTuple, Optional, Tuple

import click

from evehap.core.mitoleaf_json import tree_from_bytes
from evehap.download_http import Deadline, opener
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
#: download never holds more than this in memory before the format check (review-y)
READ_CHUNK_BYTES = 64 * 1024

#: Seconds one download may take in all. DOWNLOAD_TIMEOUT bounds each read only, so a
#: server sending a little at a time was never stopped (review-y); the mitoLeaf tree,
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
#: reads the whole body, took 1.76 GB of memory (review-aa). A Content-Length above it
#: is refused before reading: http.client raised OverflowError for one too large for an
#: index (review-w)
MAX_FASTA_BYTES = 1 * BYTES_PER_MB
MAX_TREE_JSON_BYTES = 64 * BYTES_PER_MB
MAX_MOTIFS_JSON_BYTES = 16 * BYTES_PER_MB
MAX_CSV_BYTES = 16 * BYTES_PER_MB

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
    # mitoLeaf phylotree data from forensicgenomics.github.io
    "mitoleaf-tree": {
        "url": "https://forensicgenomics.github.io/mitoLeaf/data/tree.json",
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
    """The response to ``request``, its connections cut at ``deadline`` (review-aa: the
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


class DownloadFailed(Exception):
    """A download that arrived but is not the resource: cut short, empty, or another
    format (an HTML error page served with 200)."""


def _text(content: bytes) -> str:
    """``content`` as text, past a UTF-8 BOM (review-w: a FASTA with one was refused)."""
    return content.decode("utf-8-sig", errors="replace")


def _is_fasta(content: bytes) -> bool:
    """A '>' header line first, then at least one line of sequence."""
    lines = _text(content).splitlines()
    return (
        bool(lines)
        and lines[0].startswith(">")
        and any(line.strip() and not line.startswith(">") for line in lines[1:])
    )


def _json(content: bytes) -> Any:
    """``content`` parsed as JSON (``json.loads`` reads a UTF-8 BOM too); None if it is
    not JSON, which no resource is either."""
    try:
        return json.loads(content)
    except ValueError:  # JSONDecodeError and UnicodeDecodeError both are
        return None
    except RecursionError:  # nested deeper than Python's reader goes (review-y)
        return None


def _is_json(content: bytes) -> bool:
    """Parses as a JSON object or list: no resource is a bare value (review-w)."""
    return isinstance(_json(content), (dict, list))


def _is_tree_json(content: bytes) -> bool:
    """A mitoLeaf tree, as ``--tree`` reads one (``tree_from_bytes``)."""
    return _tree_json_fault(content) is None


def _tree_json_fault(content: bytes) -> Optional[str]:
    """What ``--tree`` would say is wrong with ``content`` as a mitoLeaf tree; None if
    nothing is (review-y: a refused download did not say)."""
    try:
        tree_from_bytes(content)
    except ValueError as e:
        return str(e)
    return None


def _is_motifs_json(content: bytes) -> bool:
    """An object naming at least one haplogroup, each with its motif as text."""
    data = _json(content)
    return isinstance(data, dict) and bool(data) and all(isinstance(v, str) for v in data.values())


def _is_csv(content: bytes) -> bool:
    """UTF-8 text without NUL (review-aa: gzip bytes passed) whose first line has a
    comma and is not markup."""
    try:
        text = content.decode("utf-8-sig")
    except UnicodeDecodeError:
        return False
    first = text.lstrip().partition("\n")[0]
    return "\x00" not in text and "," in first and not first.startswith("<")


#: What a resource's body must be, by its file's suffix: the check and the description
#: the refusal gives. No resource is gzipped, so no gzip magic is checked.
FORMAT_CHECKS: Dict[str, Tuple[Callable[[bytes], bool], str]] = {
    ".fasta": (_is_fasta, "a FASTA file (a '>' line, then sequence)"),
    ".json": (_is_json, "a JSON file"),
    ".csv": (_is_csv, "a CSV file (a header line with commas)"),
}

#: What a resource's body must be, by its file name, where the suffix says too little:
#: checked instead of FORMAT_CHECKS (shapes of the files mitoLeaf serves)
RESOURCE_CHECKS: Dict[str, Tuple[Callable[[bytes], bool], str]] = {
    "mitoleaf_tree.json": (_is_tree_json, "a mitoLeaf tree (a JSON object: named nodes)"),
    "mitoleaf_motifs.json": (
        _is_motifs_json,
        "mitoLeaf motifs (a JSON object giving each haplogroup's motif as text)",
    ),
}


#: What is wrong with a refused body, by its file name, where more can be said than
#: RESOURCE_CHECKS' description: the fault ``--tree`` names
FAULT_DETAILS: Dict[str, Callable[[bytes], Optional[str]]] = {
    "mitoleaf_tree.json": _tree_json_fault,
}


def _check_body(filename: str, content: bytes, declared: Optional[int]) -> None:
    """Raise DownloadFailed if ``content`` is shorter than the ``declared`` length,
    empty, or not the format FORMAT_CHECKS gives for ``filename``."""
    if declared is not None and len(content) < declared:
        raise DownloadFailed(f"the server sent {len(content)} of the {declared} bytes it announced")
    if not content:
        raise DownloadFailed("the server returned an empty file")
    check = RESOURCE_CHECKS.get(filename) or FORMAT_CHECKS.get(Path(filename).suffix)
    if check is not None and not check[0](content):
        detail = FAULT_DETAILS.get(filename, lambda _: None)(content)
        raise DownloadFailed(
            "the server returned something that is not the expected format: "
            f"{filename} must be {check[1]}" + ("" if detail is None else f": {detail}")
        )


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
    than the resource can be (review-y: a body with no Content-Length had no limit)."""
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


def _save_body(dest: Path, response: Any, size: BodySize, deadline: Deadline) -> int:
    """Copy the body of ``response`` to a temporary file beside ``dest``, check it
    (``_check_body``), then move it into place; the bytes saved. A failure never
    leaves a partial ``dest`` or replaces the one there. The temporary file's name is
    this download's own, so two downloads into one directory do not share it
    (review-y); it is created with the permissions any new file gets."""
    _remove_stale_parts(dest)
    part = dest.with_name(f".{dest.name}.{uuid.uuid4().hex}.part")
    try:
        with open(part, "xb") as handle:
            saved = _stream_body(response, handle, size, deadline)
        _check_body(dest.name, part.read_bytes(), size.declared)
        os.replace(part, dest)
    finally:
        part.unlink(missing_ok=True)
    return saved


def _is_our_part(name: str, dest: Path) -> bool:
    """Whether ``name`` is one eveHap gives a temporary file of ``dest``: the body's
    ``.<dest>.<uuid hex>.part``, the metadata's ``.<dest>.meta.<uuid hex>.part``, or
    the single ``.<dest>.part`` of older versions (review-aa: a glob also matched a
    user's ``.<dest>.counterpart``)."""
    own = rf"\.{re.escape(dest.name)}(?:\.(?:meta\.)?{UUID_HEX_PATTERN})?\.part"
    return re.fullmatch(own, name) is not None


def _remove_stale_parts(dest: Path) -> None:
    """Remove the temporary files of downloads of ``dest`` killed before they could
    (review-y): regular files eveHap names (``_is_our_part``) unchanged for longer than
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
    compressed bytes would be saved (review-aa: a gzipped CSV replaced a good one)."""
    for value in headers.get_all("Content-Encoding") or ():  # each header (review-cc)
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


def _meta_path(dest: Path) -> Path:
    """Where the metadata of ``dest`` is kept."""
    return dest.parent / f".{dest.name}.meta"


def _save_metadata(dest: Path, metadata: dict) -> None:
    """Save download metadata alongside the file."""
    from datetime import datetime

    saved = {**metadata, "downloaded_at": datetime.now().isoformat()}
    meta = _meta_path(dest)
    part = meta.with_name(f"{meta.name}.{uuid.uuid4().hex}.part")
    try:  # whole or not at all, as the file it describes (review-y)
        with open(part, "x", encoding="utf-8") as f:
            json.dump(saved, f, indent=2)
        os.replace(part, meta)
    finally:
        part.unlink(missing_ok=True)


def _record_metadata(name: str, dest: Path, metadata: dict) -> None:
    """Save the metadata of ``dest``, just replaced; if that fails, the download still
    succeeded (review-w: it was reported as failed with the new file in place), so say
    so and remove the old metadata, which describes the file replaced."""
    try:
        _save_metadata(dest, metadata)
    except KeyboardInterrupt:
        _drop_metadata(dest)
        raise InterruptedAfterSaving from None
    except OSError as e:
        reason = e.strerror or str(e) or type(e).__name__
        click.echo(
            f"  ! {name}: downloaded, but its metadata could not be saved ({reason}); "
            "--check-updates will report it as needing an update",
            err=True,
        )
        _drop_metadata(dest)


def _drop_metadata(dest: Path) -> None:
    """Remove the metadata of ``dest``, which describes the file just replaced; if that
    fails, the caller's message already stands."""
    try:
        _meta_path(dest).unlink(missing_ok=True)
    except OSError:
        pass


class InterruptedAfterSaving(KeyboardInterrupt):
    """Ctrl-C after a download's new file was moved into place, while its metadata was
    saved: the old file is gone, unlike a Ctrl-C earlier (review-y)."""


def _load_metadata(dest: Path) -> Dict[str, Any]:
    """Load saved metadata for a file: empty if there is none or it cannot be read."""
    return _read_metadata(dest)[0]


def _read_metadata(dest: Path) -> Tuple[Dict[str, Any], Optional[str]]:
    """The saved metadata of ``dest`` (empty if there is none), and why it could not be
    read, if it could not: then it is empty too (review-y: a file cut short raised)."""
    meta_file = _meta_path(dest)
    if not meta_file.exists():
        return {}, None
    try:
        with open(meta_file, encoding="utf-8") as f:
            data = json.load(f)
    except OSError as e:
        return {}, e.strerror or type(e).__name__
    except (ValueError, RecursionError):  # JSONDecodeError and UnicodeDecodeError are
        return {}, "it is not JSON"
    if not isinstance(data, dict):
        return {}, "it is not a JSON object"
    return data, None


def _check_update_available(dest: Path, url: str) -> bool:
    """Check if remote file is newer than local."""
    return _update_available(_load_metadata(dest), url)


def _update_available(local_meta: Dict[str, Any], url: str) -> bool:
    """Whether the file at ``url`` differs from the one ``local_meta`` describes (saved
    metadata, read once: review-aa); True if there is none."""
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
    help="REQUIRED: Directory to save downloaded files",
)
@click.option(
    "--category",
    type=click.Choice(["all", "reference", "phylotree"]),
    default="all",
    help="Category of resources to download (default: all)",
)
@click.option(
    "--resource",
    multiple=True,
    help="Specific resource(s) to download (can be used multiple times)",
)
@click.option(
    "--force",
    is_flag=True,
    help="Overwrite existing files",
)
@click.option(
    "--check-updates",
    is_flag=True,
    help="Check for updates in --outdir without downloading",
)
@click.option(
    "--list",
    "list_resources",
    is_flag=True,
    help="List available resources",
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

    Downloads from phylotree.org and forensicgenomics.github.io/mitoLeaf
    to the specified output directory.

    Examples:
        evehap download --outdir ./evehap_data/
        evehap download --outdir ./data/ --resource mitoleaf-tree
        evehap download --outdir ./data/ --check-updates

    Then use with classify:
        evehap classify sample.bam --tree ./evehap_data/mitoleaf_tree.json
            --reference ./evehap_data/rCRS.fasta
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
    those that failed. Ctrl-C exits EXIT_INTERRUPTED (review-w: click's "Aborted!" exited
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
        local_meta, unreadable = _read_metadata(dest)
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
        click.echo(f"✓ {name}: Already exists at {as_typed_line(str(dest))}")
        return True
    click.echo(f"↓ Downloading {name}...")
    click.echo(f"   {as_typed_line(info['url'])}")
    try:
        with Deadline(DOWNLOAD_DEADLINE) as deadline:
            size, remote_meta = _fetch(info, dest, deadline)
    except urllib.error.HTTPError as e:
        # "HTTP Error 404: Not Found": the reason is the server's
        click.echo(f"  ✗ Failed: {as_typed_line(str(e))}", err=True)
        click.echo("     Check your network connection and try again.", err=True)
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
    _record_metadata(name, dest, remote_meta)  # for update checking
    return True


def _fetch(info: Dict[str, Any], dest: Path, deadline: Deadline) -> Tuple[int, dict]:
    """Download ``info``'s URL to ``dest`` within ``deadline``: the bytes saved and the
    remote metadata. An error once the deadline has passed is DownloadFailed saying so:
    it cut the connection (review-aa)."""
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
            return _save_body(dest, response, limits, deadline), remote_meta
    except DOWNLOAD_ERRORS:
        _check_deadline(deadline)
        raise


def _reason(reason: Any) -> str:
    """A URLError's reason in plain words: an OSError's text without its errno, so
    ``Connection refused``, not ``[Errno 61] Connection refused`` (review-y)."""
    if isinstance(reason, OSError):
        return reason.strerror or str(reason) or type(reason).__name__
    return str(reason)


def _error_text(error: Exception, dest: Path) -> str:
    """A failed download's error in plain words (review-y: Python's own text named the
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
        click.echo(f"  evehap classify sample.bam --tree {tree_file} --reference {ref_file}")
    elif (download_dir / "mitoleaf_tree.json").exists():
        click.echo(f"  evehap classify sample.bam --tree {tree_file}")
    else:
        click.echo("  evehap classify sample.bam  # bundled resources")
