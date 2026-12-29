"""``evehap download``: reference sequences and phylotree resources from the web.

Moved out of ``evehap.cli`` unchanged (TASKS.md I8); ``evehap.cli`` registers the command
and re-exports the names below.
"""

import glob
import hashlib
import http.client
import io
import os
import re
import shlex
import stat
import sys
import time
import uuid
from pathlib import Path
from typing import Any, BinaryIO, NamedTuple

import click

from evehap.cli_text import DOWNLOAD_HELP
from evehap.data_dir import NoDataDirectory, data_dir
from evehap.download_checks import DownloadFailed, check_body
from evehap.download_http import Deadline, opener
from evehap.download_pins import (  # noqa: F401 - re-exported, as before the move
    BYTES_PER_MB,
    DOWNLOAD_RESOURCES,
    MAX_CSV_BYTES,
    MAX_MOTIFS_JSON_BYTES,
    MAX_TREE_JSON_BYTES,
    MITOLEAF_AT_COMMIT,
    MITOLEAF_COMMIT,
    MITOLEAF_LIVE,
    MITOLEAF_TREE_SHA256,
    READ_CHUNK_BYTES,
    file_sha256,
    pinned_mismatch,
)
from evehap.exit_codes import EXIT_INTERRUPTED
from evehap.inputs import BUNDLED_REFERENCE, BUNDLED_RSRS
from evehap.output.result import as_typed_line
from evehap.resources import DATA_DIR  # where get_resource_path looks by default
from evehap.tree_store import stored_trees

#: What a download raises: no network, an HTTP error or a file not written (OSError,
#: URLError included), a broken response (HTTPException) or a bad URL or size header
#: (ValueError) (TASKS.md B10)
DOWNLOAD_ERRORS = (OSError, http.client.HTTPException, ValueError)

#: Seconds to wait for the server before a download fails
DOWNLOAD_TIMEOUT = 60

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

#: Where a pinned file that cannot be downloaded is reported
ISSUES_URL = "https://github.com/trianglegrrl/eveHap/issues"

#: The categories --category names: the mitoLeaf files are "phylotree"; "reference" names
#: the reference sequences, which are bundled (BUNDLED_REFERENCES) and never downloaded
CATEGORIES = ["all", "reference", "phylotree"]
REFERENCE_CATEGORY = "reference"

#: What the reference resources were called before they were bundled: asking for one
#: is refused with where the bundled files are
REFERENCE_NAMES = ("rcrs", "rsrs")
BUNDLED_REFERENCES = (BUNDLED_REFERENCE, BUNDLED_RSRS)


def get_resource_path(resource_name: str, download_dir: Path | None = None) -> Path:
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


def _open_url(request: Any, deadline: Deadline, timeout: float = DOWNLOAD_TIMEOUT) -> Any:
    """The response to ``request``, its connections cut at ``deadline`` (the
    deadline covered the body only)."""
    return opener(deadline, request.full_url).open(request, timeout=timeout)


def _content_length(value: Any) -> int | None:
    """A Content-Length header as a whole number; None if there is none or it is not
    ASCII digits (``"\u00b2".isdigit()`` is True, but ``int`` refuses it)."""
    text = "" if value is None else str(value).strip()
    return int(text) if text.isascii() and text.isdigit() else None


class BodySize(NamedTuple):
    """What a body may be: the length the server announced (None: none), and the most
    bytes the resource saved as ``filename`` can be (its "max_bytes")."""

    declared: int | None
    most: int
    filename: str

    def limit_text(self) -> str:
        """The limit as a refusal names it."""
        return f"the {self.most} bytes {self.filename} can be ({self.most / BYTES_PER_MB:g} MiB)"


class Pin(NamedTuple):
    """The file a resource is pinned to: its sha256 and size (None: not recorded)."""

    sha256: str
    size: int | None


def _pin_of(info: dict[str, Any]) -> Pin | None:
    """The pin of resource ``info``; None if it records no sha256."""
    return None if info.get("sha256") is None else Pin(info["sha256"], info.get("size"))


class NotPinnedFile(DownloadFailed):
    """A body that is not the file its resource is pinned to."""

    def __init__(self, found: str, received: int, pin: Pin) -> None:
        expected = pin.sha256 if pin.size is None else f"{pin.sha256} ({pin.size} bytes)"
        super().__init__(f"sha256 {found} ({received} bytes), expected {expected}")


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
    dest: Path, response: Any, size: BodySize, deadline: Deadline, pin: Pin | None = None
) -> int:
    """Copy the body of ``response`` to a temporary file beside ``dest``, check it
    (``check_body``, and against ``pin`` if given), then move it into place; the bytes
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
        _check_pinned(content, pin)
        os.replace(part, dest)
    finally:
        part.unlink(missing_ok=True)
    return saved


def _check_pinned(content: bytes, pin: Pin | None) -> None:
    """Raise NotPinnedFile if ``content``'s sha256 or size is not ``pin``'s (when given)."""
    if pin is None:
        return
    found = hashlib.sha256(content).hexdigest()
    if found != pin.sha256 or (pin.size is not None and len(content) != pin.size):
        raise NotPinnedFile(found, len(content), pin)


def _is_our_part(name: str, dest: Path) -> bool:
    """Whether ``name`` is one eveHap gives a temporary file of ``dest``: the body's
    ``.<dest>.<uuid hex>.part``, or the metadata's ``.<dest>.meta.<uuid hex>.part`` and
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


@click.command(help=DOWNLOAD_HELP)
@click.option(
    "--outdir",
    "-o",
    type=click.Path(),
    default=None,
    help="Directory to save the files in; created if missing  [default: the data "
    "directory, $EVEHAP_DATA_DIR or ~/.local/share/evehap]",
)
@click.option(
    "--category",
    type=click.Choice(CATEGORIES),
    default="all",
    show_default=True,
    help="Download only the resources of this category; reference is refused: the "
    "reference sequences are bundled. Refused with --resource or --list",
)
@click.option(
    "--resource",
    multiple=True,
    help="Download only this resource (repeat for more; --list names them)",
)
@click.option(
    "--tree-version",
    default="pinned",
    show_default=True,
    metavar="pinned|latest|COMMIT",
    help="The mitoLeaf tree to download: the pinned one, checked against its recorded "
    "sha256; or the tree at the latest or a named mitoLeaf commit, which is not verified, "
    "can move calls, and is saved under its own name with a manifest",
)
@click.option(
    "--url",
    metavar="URL",
    help="Download one tree file from this https URL in place of the mitoLeaf files: "
    "PhyloTree XML (.xml), mitoLeaf JSON (.json), or a .zip archive holding one",
)
@click.option(
    "--sha256",
    metavar="HEX",
    help="With --url: the sha256 the downloaded file must have; without it the file is not verified",
)
@click.option(
    "--name",
    metavar="NAME",
    help="With --url: the file name to save the tree under, ending .xml or .json  "
    "[default: from the URL]",
)
@click.option(
    "--member",
    metavar="NAME",
    help="With --url of a .zip archive: the tree's name in the archive  [default: its one "
    "tree.xml, .xml or .json file]",
)
@click.option(
    "--force",
    is_flag=True,
    help="Download again a file that is already there (refused with --list or --check-updates)",
)
@click.option(
    "--check-updates",
    is_flag=True,
    help=(
        "Say which files in --outdir are missing or not the pinned ones, and whether "
        "upstream serves a different file; download nothing. Exits 1 if upstream cannot be "
        "checked"
    ),
)
@click.option(
    "--list",
    "list_resources",
    is_flag=True,
    help="List the resources, marking those already in --outdir, and the trees there; "
    "refused with any option but --outdir",
)
def download(
    outdir: str | None,
    category: str,
    resource: tuple,
    tree_version: str,
    url: str | None,
    sha256: str | None,
    name: str | None,
    member: str | None,
    force: bool,
    check_updates: bool,
    list_resources: bool,
) -> None:
    """Download trees into a directory (help text: DOWNLOAD_HELP)."""
    from evehap import tree_commands  # it imports this module

    ctx = click.get_current_context()
    _refuse_ignored(ctx)
    request = tree_commands.tree_request(ctx)
    outdir = _outdir(outdir)
    download_dir = Path(outdir)
    if list_resources:
        _list_resources(download_dir)
        return
    if request is not None:
        tree_commands.run_request(request, download_dir, force)
        return
    _refuse_references(resource, category)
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


def _outdir(outdir: str | None) -> str:
    """--outdir as given, else the data directory (TASKS.md H11); a usage error (exit 2)
    when there is none to default to."""
    if outdir is not None:
        return outdir
    try:
        return str(data_dir())
    except NoDataDirectory as e:
        raise click.UsageError(f"{e}, or give --outdir DIR") from e


def _download_all(
    resources: dict[str, dict[str, Any]], download_dir: Path, force: bool
) -> list[str]:
    """Download each resource; one that fails does not stop the others. The names of
    those that failed. Ctrl-C exits EXIT_INTERRUPTED (click's "Aborted!" exited
    1); the resource being fetched keeps the file it had, and no ``.part`` is left."""
    failed = []
    for name, info in resources.items():
        try:
            dest = download_dir / info["filename"]
            if not _download_one(name, info, dest, force):
                failed.append(_failed_text(name, info, dest))
        except KeyboardInterrupt:
            click.echo(
                f"\nInterrupted while downloading {name}; its file, if it had one, was kept",
                err=True,
            )
            sys.exit(EXIT_INTERRUPTED)
    return failed


def _failed_text(name: str, info: dict[str, Any], dest: Path) -> str:
    """``name`` as the closing "Failed:" line gives it, saying when the file kept in its
    place is not the pinned one (a download to replace it failed)."""
    if dest.exists() and pinned_mismatch(dest, info.get("sha256")) is not None:
        return f"{name} (its file was kept, but is not the pinned one)"
    return name


def _list_resources(download_dir: Path) -> None:
    """``--list``: where the bundled references are, then every resource, marked if it is
    in ``download_dir``."""
    click.echo("Available resources for download:\n")
    click.echo(f"[{REFERENCE_CATEGORY}] bundled with eveHap, not downloaded: {_bundled_text()}\n")
    click.echo("[phylotree]")
    for name, info in DOWNLOAD_RESOURCES.items():
        dest = download_dir / info["filename"]
        status = "✓" if dest.exists() else "✗"
        click.echo(f"  {status} {name}: {info['description']}")
        click.echo(f"      → {info['filename']}")
    click.echo()
    trees = stored_trees(download_dir)
    shown = as_typed_line(str(download_dir))
    click.echo(f"Trees in {shown}:" if trees else f"Trees in {shown}: no downloaded tree")
    for tree in trees:
        click.echo(f"  {as_typed_line(tree.path.name)}: {as_typed_line(tree.source)}")
        click.echo(f"      sha256 {tree.sha256}")


def _bundled_text() -> str:
    """The bundled reference files, by path."""
    return " and ".join(as_typed_line(str(path)) for path in BUNDLED_REFERENCES)


#: What each option does that another can make do nothing (TASKS.md M6)
OPTION_DOES = {
    "category": ("--category", "chooses the resources to download"),
    "resource": ("--resource", "chooses the resources to download"),
    "force": ("--force", "downloads again a file that is already there"),
    "check_updates": ("--check-updates", "checks the files against upstream"),
    "tree_version": ("--tree-version", "chooses the mitoLeaf tree to download"),
    "url": ("--url", "names a tree file to download"),
    "sha256": ("--sha256", "checks the file --url downloads"),
    "name": ("--name", "names the file --url saves"),
    "member": ("--member", "names the tree in the archive --url downloads"),
}

#: The options that make others do nothing: the option, what it does, and the options
#: (by parameter name) it does not read
MODES = (
    ("list_resources", "--list", "lists the resources and downloads nothing", tuple(OPTION_DOES)),
    ("check_updates", "--check-updates", "downloads nothing", ("force",)),
    ("resource", "--resource", "names the resources itself", ("category",)),
)


def _refuse_ignored(ctx: click.Context) -> None:
    """Raise a usage error (exit 2) for an option given beside one that makes it do
    nothing (TASKS.md M6): --list reads no other choice, --check-updates downloads
    nothing to --force, --resource names what --category would choose. An option counts
    as given when it came from the command line or the environment, whatever its value.
    """
    given = {
        name
        for name in ctx.params
        if ctx.get_parameter_source(name)
        in (click.core.ParameterSource.COMMANDLINE, click.core.ParameterSource.ENVIRONMENT)
    }
    for mode, mode_option, mode_does, unread in MODES:
        ignored = sorted(set(unread) & given) if mode in given else []
        if ignored:
            option, does = OPTION_DOES[ignored[0]]
            raise click.UsageError(
                f"{option} {does}; {mode_option} {mode_does}, so {option} would do nothing. "
                f"Leave {option} out, or leave {mode_option} out"
            )


def _refuse_references(resource: tuple, category: str) -> None:
    """Raise a usage error (exit 2) if --category or --resource asks for a reference
    sequence: they are bundled, so there is nothing to download."""
    asked = sorted(set(resource) & set(REFERENCE_NAMES))
    if category == REFERENCE_CATEGORY or asked:
        what = f"--resource {', '.join(asked)}" if asked else f"--category {REFERENCE_CATEGORY}"
        raise click.UsageError(
            f"{what}: the reference sequences are bundled with eveHap, not downloaded: "
            f"{_bundled_text()}. Use those files, or drop {what}."
        )


def _chosen_resources(resource: tuple, category: str, outdir: str) -> dict[str, dict[str, Any]]:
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


def _check_updates(resources: dict[str, dict[str, Any]], download_dir: Path, outdir: str) -> None:
    """``--check-updates``: say whether each resource in ``download_dir`` is the pinned file,
    and whether upstream serves a different file than the pinned one, then the command that
    fetches the files missing or not pinned; download nothing. Exit 1 naming the resources
    whose upstream could not be checked; Ctrl-C exits EXIT_INTERRUPTED."""
    click.echo(f"Checking for updates in {as_typed_line(str(download_dir))}...\n")
    to_fetch, different, unchecked = [], [], {}
    for name, info in resources.items():
        try:
            if _check_local(name, info, download_dir / info["filename"]):
                to_fetch.append(name)
            upstream = _check_upstream(info)
        except KeyboardInterrupt:
            click.echo(f"\nInterrupted while checking {name}; nothing was changed", err=True)
            sys.exit(EXIT_INTERRUPTED)
        if isinstance(upstream, Exception):
            unchecked[name] = upstream
        elif upstream:
            different.append(name)
    if to_fetch:
        resources_arg = " --resource ".join(to_fetch)
        click.echo("\nTo download the pinned files, run:")
        shown = as_typed_line(shlex.quote(outdir))
        click.echo(f"  evehap download --outdir {shown} --resource {resources_arg}")
    if different:
        click.echo(
            f"\nUpstream serves a different version of: {', '.join(different)}. eveHap "
            "downloads the pinned files; a later eveHap release may pin the new ones."
        )
    if unchecked:
        click.echo(f"\n{_unchecked_text(unchecked)}", err=True)
        sys.exit(1)


def _unchecked_text(unchecked: dict[str, Exception]) -> str:
    """Which resources' upstream could not be checked, and what to do: check the network
    only when every failure was not reaching a server (not an HTTP error or a refused
    body)."""
    import urllib.error

    names = ", ".join(unchecked)
    unreached = all(
        isinstance(e, urllib.error.URLError) and not isinstance(e, urllib.error.HTTPError)
        for e in unchecked.values()
    )
    if unreached:
        return (
            f"Could not check upstream for: {names}. Check your network connection and try again."
        )
    return f"Could not check upstream for: {names}; see the reasons above."


def _check_local(name: str, info: dict[str, Any], dest: Path) -> bool:
    """Say whether ``dest`` is resource ``name``'s pinned file; True if it is missing or
    not the pinned file, so must be downloaded."""
    if not dest.exists():
        click.echo(f"  ✗ {name}: Not downloaded")
        return True
    stale = pinned_mismatch(dest, info.get("sha256"))
    if stale is not None:
        click.echo(f"  ↑ {name}: not the pinned file ({as_typed_line(stale)})")
        return True
    click.echo(f"  ✓ {name}: the pinned file")
    return False


def _check_upstream(info: dict[str, Any]) -> bool | Exception:
    """Say whether upstream serves another file than the pinned one; whether it does,
    or why it could not be checked."""
    try:
        found = _upstream_sha256(info)
    except (DownloadFailed, *DOWNLOAD_ERRORS) as e:
        click.echo(f"      upstream: could not check ({as_typed_line(_failure_text(e))})")
        return e
    if found == info.get("sha256"):
        click.echo("      upstream: the same file")
        return False
    click.echo(
        f"      upstream: a different file (sha256 {found}); eveHap downloads the pinned one"
    )
    return True


def _upstream_sha256(info: dict[str, Any]) -> str:
    """The sha256 of the file resource ``info``'s upstream serves now, read whole within
    DOWNLOAD_DEADLINE and its limits (``max_bytes``, the format check)."""
    import urllib.request

    with Deadline(DOWNLOAD_DEADLINE) as deadline:
        try:
            request = urllib.request.Request(
                info["upstream"], headers={"Accept-Encoding": IDENTITY}
            )
            with _open_url(request, deadline) as response:
                _check_encoding(response.headers)
                declared = _content_length(response.headers.get("Content-Length"))
                size = BodySize(declared, info["max_bytes"], info["filename"])
                _check_declared(size)
                body = io.BytesIO()
                _stream_body(response, body, size, deadline)
        except DOWNLOAD_ERRORS:
            _check_deadline(deadline)
            raise
    content = body.getvalue()
    check_body(info["filename"], content, declared)
    return hashlib.sha256(content).hexdigest()


def _failure_text(error: Exception) -> str:
    """Why a request failed, in plain words."""
    import urllib.error

    if isinstance(error, urllib.error.HTTPError):
        return f"the server answered HTTP {error.code}"
    if isinstance(error, urllib.error.URLError):
        return f"cannot reach the server: {_reason(error.reason)}"
    return _reason(error) if isinstance(error, OSError) else str(error) or type(error).__name__


def _download_one(name: str, info: dict[str, Any], dest: Path, force: bool) -> bool:
    """Download one resource to ``dest`` (kept if it exists, unless ``force``), saying
    how it went; False if it failed, and then ``dest`` is as it was."""
    import urllib.error

    if dest.exists() and not force and _kept(name, info, dest):
        return True
    click.echo(f"↓ Downloading {name}...")
    click.echo(f"   {as_typed_line(info['url'])}")
    try:
        with Deadline(DOWNLOAD_DEADLINE) as deadline:
            size = _fetch(info, dest, deadline)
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
    except NotPinnedFile as e:
        click.echo(
            f"  ✗ Failed: {name} is not the file eveHap is pinned to: {e}; nothing was saved",
            err=True,
        )
        click.echo(
            "     The server sent another file than the one this eveHap is pinned to. Try "
            f"again later; if it persists, report it at {ISSUES_URL}.",
            err=True,
        )
        return False
    except DownloadFailed as e:
        click.echo(f"  ✗ Failed: {as_typed_line(str(e))}; nothing was saved", err=True)
        return False
    except DOWNLOAD_ERRORS as e:
        click.echo(f"  ✗ Error: {as_typed_line(_error_text(e, dest))}", err=True)
        return False
    click.echo(f"  ✓ Downloaded ({size / 1024:.1f} KB)")
    return True


def _kept(name: str, info: dict[str, Any], dest: Path) -> bool:
    """Whether the file at ``dest`` is the pinned one and is kept, saying so; else say it
    is fetched again."""
    stale = pinned_mismatch(dest, info.get("sha256"))
    if stale is None:
        click.echo(f"✓ {name}: Already exists at {as_typed_line(str(dest))}")
        return True
    # A file an older eveHap downloaded unpinned: fetched again, replaced only once
    # the new one has passed its checks
    click.echo(f"↻ {name}: {as_typed_line(str(dest))} is not the pinned file ({stale})")
    return False


def _fetch(info: dict[str, Any], dest: Path, deadline: Deadline) -> int:
    """Download ``info``'s URL to ``dest`` within ``deadline`` with one GET: the bytes
    saved. Its Content-Length, when over 1 MB, is printed as the size. An error once the
    deadline has passed is DownloadFailed saying so: it cut the connection."""
    import urllib.request

    try:
        request = urllib.request.Request(info["url"], headers={"Accept-Encoding": IDENTITY})
        with _open_url(request, deadline) as response:
            _check_encoding(response.headers)
            declared = _content_length(response.headers.get("Content-Length"))
            limits = BodySize(declared, info["max_bytes"], dest.name)
            _check_declared(limits)
            if declared is not None and declared > BYTES_PER_MB:
                click.echo(f"   Size: {declared / BYTES_PER_MB:.1f} MB")
            return _save_body(dest, response, limits, deadline, _pin_of(info))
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
    if (download_dir / "mitoleaf_tree.json").exists():
        click.echo(f"  evehap classify sample.bam --tree-type mitoleaf --tree {tree_file}")
        if _is_data_dir(download_dir):
            click.echo("or, as this is the data directory, without the path:")
            click.echo("  evehap classify sample.bam --tree-type mitoleaf")
    else:
        click.echo("  evehap classify sample.bam  # bundled resources")


def _is_data_dir(directory: Path) -> bool:
    """Whether ``directory`` is the data directory, where classify finds a tree by name."""
    try:
        return directory.resolve() == data_dir().resolve()
    except (NoDataDirectory, OSError):
        return False
