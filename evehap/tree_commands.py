"""What ``evehap download`` does with ``--tree-version`` and ``--url`` (TASKS.md H11): the
options checked against each other, the download, and what is said of it.

``evehap.downloads`` holds the command and calls ``tree_request`` and ``run_request``;
the fetching and its checks are in ``evehap.tree_fetch``.
"""

import hashlib
import shlex
import sys
import urllib.error
from pathlib import Path
from typing import Any, NamedTuple

import click

from evehap import downloads, tree_fetch
from evehap.data_dir import NoDataDirectory, data_dir
from evehap.download_checks import DownloadFailed
from evehap.download_pins import MITOLEAF_COMMIT, MITOLEAF_TREE_SHA256, file_sha256
from evehap.exit_codes import EXIT_INTERRUPTED
from evehap.output.result import as_typed_line
from evehap.tree_fetch import LATEST, PINNED, BadRequest, Fetched
from evehap.tree_store import SHORT_COMMIT, read_manifest, source_text, versioned_tree_name
from evehap.tree_weights import MANIFEST_SHA256, weights_name

#: What each of these options does, for the refusal of one given beside another that
#: makes it do nothing
URL_ONLY = {"sha256": "--sha256", "name": "--name", "member": "--member"}
MITOLEAF_CHOICES = {
    "category": "--category",
    "resource": "--resource",
    "check_updates": "--check-updates",
}

#: Said on stderr of a mitoLeaf version eveHap is not pinned to
VERSION_NOT_VERIFIED = (
    f"{tree_fetch.NOT_VERIFIED}: eveHap records no checksum for this mitoLeaf version. It is "
    f"not the tree eveHap is pinned to (commit {MITOLEAF_COMMIT[:SHORT_COMMIT]}), which its "
    "reader was measured on: calls can differ from the pinned tree's"
)

#: Said on stderr of a URL's tree fetched without --sha256
URL_NOT_VERIFIED = (
    f"{tree_fetch.NOT_VERIFIED}: no --sha256 was given, so the file is whatever the server "
    "sent. Compare the sha256 above with the publisher's"
)


class TreeRequest(NamedTuple):
    """A tree to download that is not a pinned resource: a mitoLeaf ``version`` (a
    commit, or ``latest``), or a ``url`` saved as ``name`` (its parts already checked)."""

    version: str | None = None
    url: str | None = None
    shown_url: str = ""
    name: str = ""
    sha256: str | None = None
    member: str | None = None


def _given(ctx: click.Context) -> set[str]:
    """The options given on the command line or in the environment, whatever their value."""
    sources = (click.core.ParameterSource.COMMANDLINE, click.core.ParameterSource.ENVIRONMENT)
    return {name for name in ctx.params if ctx.get_parameter_source(name) in sources}


def tree_request(ctx: click.Context) -> TreeRequest | None:
    """The tree --tree-version or --url asks for; None for the pinned resources.

    Raises:
        click.UsageError: For a value that cannot be used, or options that do not go
            together (exit 2)
    """
    given, params = _given(ctx), ctx.params
    try:
        version = tree_fetch.checked_version(params["tree_version"])
        if params["url"] is None:
            for name in sorted(set(URL_ONLY) & given):
                raise BadRequest(f"{URL_ONLY[name]} goes with --url; give --url, or leave it out")
            if version == PINNED:
                return None
            _refuse_beside("--tree-version", "fetches the tree of one mitoLeaf version", given)
            return TreeRequest(version=version)
        if "tree_version" in given:
            raise BadRequest("--url fetches a tree file; --tree-version a mitoLeaf tree: give one")
        _refuse_beside("--url", "fetches one tree file", given)
        parts = tree_fetch.checked_url(params["url"])
        return TreeRequest(
            url=params["url"].strip(),
            shown_url=tree_fetch.recorded_url(parts),
            name=tree_fetch.tree_file_name(params["name"], parts),
            sha256=tree_fetch.checked_sha256(params["sha256"]),
            member=params["member"],
        )
    except BadRequest as e:
        raise click.UsageError(str(e)) from e


def _refuse_beside(option: str, does: str, given: set[str]) -> None:
    """Raise BadRequest if an option that chooses pinned mitoLeaf resources is given
    beside ``option``, which reads none of them."""
    for name in sorted(set(MITOLEAF_CHOICES) & given):
        other = MITOLEAF_CHOICES[name]
        raise BadRequest(
            f"{option} {does}; {other} is for the pinned mitoLeaf files, so it would do "
            f"nothing. Leave {other} out, or leave {option} out"
        )


def run_request(request: TreeRequest, download_dir: Path, force: bool) -> None:
    """Download what ``request`` asks for into ``download_dir``; exit 1 if it fails, 130
    if interrupted. Nothing is left of a download that fails."""
    try:
        ok = _run(request, download_dir, force)
    except KeyboardInterrupt:
        click.echo("\nInterrupted; the file there, if any, was kept", err=True)
        sys.exit(EXIT_INTERRUPTED)
    if not ok:
        sys.exit(1)


def _run(request: TreeRequest, download_dir: Path, force: bool) -> bool:
    """``run_request``'s download, its failure said on stderr; whether it succeeded."""
    try:
        if request.url is not None:
            return _url_tree(request, download_dir, force)
        assert request.version is not None
        return _mitoleaf_version(request.version, download_dir, force)
    except urllib.error.HTTPError as e:
        click.echo(f"  ✗ Failed: the server answered HTTP {e.code}: {_reason(e)}", err=True)
    except urllib.error.URLError as e:
        reason = as_typed_line(downloads._reason(e.reason))
        click.echo(f"  ✗ Failed: cannot reach the server: {reason}", err=True)
    except DownloadFailed as e:
        click.echo(f"  ✗ Failed: {as_typed_line(str(e))}; nothing was saved", err=True)
    except downloads.DOWNLOAD_ERRORS as e:
        click.echo(f"  ✗ Error: {as_typed_line(_write_error(e))}", err=True)
    return False


def _reason(error: urllib.error.HTTPError) -> str:
    """An HTTP error's reason on one line: a refused redirect says where it led, without
    a query string, which may hold a token."""
    return as_typed_line(str(error.reason).partition("?")[0])


def _write_error(error: Exception) -> str:
    """An error that is not the server's, in plain words: a file that cannot be written
    is named."""
    if isinstance(error, OSError) and error.filename is not None:
        return f"{error.filename} cannot be written: {downloads._reason(error)}"
    return downloads._reason(error) if isinstance(error, OSError) else str(error)


def _mitoleaf_version(version: str, download_dir: Path, force: bool) -> bool:
    """Fetch the mitoLeaf tree at ``version``: the pinned file, checked as such, when it
    is the pinned commit; else under its own name, with a manifest."""
    if version == LATEST or len(version) < len(MITOLEAF_COMMIT):
        click.echo(f"Resolving mitoLeaf {version} to a commit...")
    commit = tree_fetch.resolve_commit(version)
    click.echo(f"mitoLeaf commit {commit}")
    download_dir.mkdir(parents=True, exist_ok=True)
    if commit == MITOLEAF_COMMIT:
        click.echo("This is the commit eveHap is pinned to: the tree is checked as the pinned file")
        info = downloads.DOWNLOAD_RESOURCES["mitoleaf-tree"]
        failed = downloads._download_all({"mitoleaf-tree": info}, download_dir, force)
        return not failed
    dest = download_dir / versioned_tree_name(commit)
    if not force and tree_fetch.kept_as_recorded(dest, {"commit": commit}):
        click.echo(f"✓ Already exists at {as_typed_line(str(dest))}")
        _say_how_to_use(dest, download_dir)
        return True
    url = tree_fetch.MITOLEAF_TREE_AT.format(commit=commit)
    click.echo(f"↓ Downloading the mitoLeaf tree at commit {commit}...\n   {url}")
    fetched = tree_fetch.fetch_mitoleaf_tree(commit)
    record = {
        "source": "mitoleaf",
        "url": url,
        "commit": commit,
        "requested": version,
        "verified": "none",
    }
    manifest = tree_fetch.save_tree(dest, fetched, record)
    _say_saved(dest, fetched, manifest)
    if manifest["sha256"] == MITOLEAF_TREE_SHA256:
        click.echo("     It is byte for byte the pinned tree.")
    else:
        click.echo(VERSION_NOT_VERIFIED, err=True)
    _say_how_to_use(dest, download_dir)
    return True


def _url_tree(request: TreeRequest, download_dir: Path, force: bool) -> bool:
    """Fetch the tree at ``request``'s URL to its name in ``download_dir``, with a
    manifest. A name already taken by another source is kept unless ``force``."""
    assert request.url is not None
    dest = download_dir / request.name
    is_archive = request.shown_url.lower().endswith(tree_fetch.ARCHIVE_SUFFIX)
    checked = "archive_sha256" if is_archive else "sha256"
    asked = {
        "url": request.shown_url,
        "url_sha256": hashlib.sha256(request.url.encode()).hexdigest(),
        "member_requested": request.member or "",
    }
    if not force and tree_fetch.kept_as_recorded(dest, {**asked, checked: request.sha256}):
        click.echo(f"✓ Already exists at {as_typed_line(str(dest))}")
        _say_how_to_use(dest, download_dir)
        return True
    if (dest.exists() or dest.with_name(weights_name(dest.name)).exists()) and not force:
        click.echo(f"  ✗ Failed: {_taken_text(dest)}", err=True)
        return False
    click.echo(f"↓ Downloading {as_typed_line(request.name)}...")
    click.echo(f"   {as_typed_line(request.shown_url)}")
    fetched = tree_fetch.fetch_url_tree(request.url, request.name, request.sha256, request.member)
    download_dir.mkdir(parents=True, exist_ok=True)
    verified = "none" if request.sha256 is None else "sha256"
    record = {**asked, "source": "url", "verified": verified}
    manifest = tree_fetch.save_tree(dest, fetched, record)
    _say_saved(dest, fetched, manifest)
    if request.sha256 is None:
        click.echo(URL_NOT_VERIFIED, err=True)
    else:
        click.echo("     The file downloaded has the --sha256 given.")
    _say_how_to_use(dest, download_dir)
    return True


def _taken_text(dest: Path) -> str:
    """Why the file at ``dest`` is not the one a --url request asks for, what it is, and
    how to replace it: it is never reported as the tree asked for."""
    if not dest.exists():  # only a weights file of the tree's name is there
        dest = dest.with_name(weights_name(dest.name))
    try:
        there = source_text(dest, file_sha256(dest))
    except OSError:
        there = "it cannot be read"
    manifest = read_manifest(dest) or {}
    member = f", archive member {manifest['member']!r}" if "member" in manifest else ""
    return (
        f"{as_typed_line(str(dest))} is already there, and is not what this command asks "
        f"for (another URL or query string, --member or --sha256, or a file changed or "
        f"removed since): "
        f"it is {as_typed_line(there + member)}. Give --force to replace it, or another --name"
    )


def _say_saved(dest: Path, fetched: Fetched, manifest: dict[str, Any]) -> None:
    """Say where the tree was saved, its sha256 and its manifest."""
    click.echo(f"  ✓ Downloaded ({len(fetched.downloaded) / 1024:.1f} KB)")
    click.echo(f"     saved as {as_typed_line(str(dest))}")
    if fetched.member is not None:
        click.echo(f"     read from {as_typed_line(fetched.member)} in the archive")
        click.echo(f"     archive sha256 {manifest['archive_sha256']}")
    click.echo(f"     sha256 {manifest['sha256']}")
    if fetched.weights_member is not None:
        weights = as_typed_line(str(dest.with_name(weights_name(dest.name))))
        click.echo(f"     its weights, {as_typed_line(fetched.weights_member)}, saved as {weights}")
        click.echo(f"     weights sha256 {manifest[MANIFEST_SHA256]}")
    click.echo(f"     manifest {as_typed_line(str(dest))}.manifest.json")


def _say_how_to_use(dest: Path, download_dir: Path) -> None:
    """The classify command that reads the tree: by name when it is in the data
    directory, else by path. An XML tree is scored with the weights saved with it, else
    with a --tree-type's."""
    try:
        by_name = download_dir.resolve() == data_dir().resolve()
    except (NoDataDirectory, OSError):
        by_name = False
    tree = as_typed_line(shlex.quote(dest.name if by_name else str(dest)))
    click.echo("\nUse with classify:")
    if dest.name.lower().endswith(".json"):
        click.echo(f"  evehap classify sample.bam --tree {tree}")
        return
    if MANIFEST_SHA256 in (read_manifest(dest) or {}):
        click.echo(f"  evehap classify sample.bam --tree {tree}")
        click.echo(
            "The tree is scored with the weights saved with it (--weights gives another "
            "file, or none); give --root rsrs for a tree rooted at RSRS."
        )
        return
    click.echo(f"  evehap classify sample.bam --tree {tree} --tree-type rcrs")
    click.echo(
        "An XML tree is scored with the weights of --tree-type (rcrs, rsrs or rcrs17), not "
        "its own: give its weights file with --weights. Give --root rsrs for a tree rooted "
        "at RSRS."
    )
