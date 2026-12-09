"""What ``evehap download`` says and leaves when it fails: a refused tree names
its fault as ``--tree`` would; a JSON body nested too deeply is refused, not a traceback;
two downloads of one file at once do not share a temporary file; metadata that cannot be
read is taken as missing; Ctrl-C while metadata is saved says the new file is in place;
errors are plain words, not Python's. A local HTTP server only (127.0.0.1)."""

from __future__ import annotations

import io
import json
import os
import socket
import time
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap import download_metadata, downloads
from evehap.cli import main
from evehap.download_http import Deadline
from tests.test_download_bodies import serve  # noqa: F401  (a fixture)
from tests.test_download_failures import FASTA, _download, _unpinned

#: Another rCRS body, saved by a second download of the same file
OTHER_FASTA = b">other\nACGT\n"
#: A tree whose first child has no name
UNNAMED_CHILD = json.dumps({"name": "mt-MRCA", "children": [{"HG": "263G"}]}).encode()
#: Deeper than Python's JSON reader can go
TOO_DEEP = b"[" * 1_000_000  # deeper than json reads on every Python (3.14 reads 100,000)
#: What an rCRS body may be, announced with no length
_SIZE = downloads.BodySize(None, downloads.MAX_FASTA_BYTES, "rCRS.fasta")
#: A deadline these tests never reach (not started: nothing is cut)
_NO_DEADLINE = Deadline(3600)


def test_a_refused_tree_names_its_fault(serve, tmp_path: Path) -> None:  # noqa: F811
    serve({"mitoleaf_tree.json": (200, UNNAMED_CHILD, None)})
    result = _download(tmp_path, "mitoleaf-tree")
    assert result.exit_code == 1, result.output
    assert "node children[0] has no 'name'" in result.stderr
    assert not (tmp_path / "mitoleaf_tree.json").exists()


@pytest.mark.parametrize(
    ("resource", "filename"),
    [("mitoleaf-tree", "mitoleaf_tree.json"), ("mitoleaf-motifs", "mitoleaf_motifs.json")],
)
def test_a_json_body_nested_too_deeply_is_refused(
    serve, tmp_path: Path, resource: str, filename: str  # noqa: F811
) -> None:
    serve({filename: (200, TOO_DEEP, None)})
    result = _download(tmp_path, resource)
    assert not isinstance(result.exception, RecursionError)
    assert result.exit_code == 1, result.output
    assert "not the expected format" in result.stderr
    assert not (tmp_path / filename).exists()


class _SavesAnotherFirst:
    """A response that, before its own body, lets a second download of the same file
    run to the end: two downloads into one directory at once."""

    def __init__(self, dest: Path) -> None:
        self._dest = dest
        self._pieces = [FASTA]

    def read1(self, size: int) -> bytes:
        if self._pieces and not self._dest.exists():
            downloads._save_body(self._dest, _Body(OTHER_FASTA), _SIZE, _NO_DEADLINE)
        return self._pieces.pop(0) if self._pieces else b""


class _Body:
    def __init__(self, body: bytes) -> None:
        self._pieces = [body]

    def read1(self, size: int) -> bytes:
        return self._pieces.pop(0) if self._pieces else b""


def test_two_downloads_of_one_file_at_once_both_succeed(tmp_path: Path) -> None:
    """They shared one ``.part`` name: the second moved it into place under the first,
    which then failed (4 of 8 parallel runs)."""
    dest = tmp_path / "rCRS.fasta"
    assert downloads._save_body(dest, _SavesAnotherFirst(dest), _SIZE, _NO_DEADLINE) == len(FASTA)
    assert dest.read_bytes() == FASTA
    assert sorted(p.name for p in tmp_path.iterdir()) == ["rCRS.fasta"]


def test_the_temporary_file_is_removed_when_the_check_fails(tmp_path: Path) -> None:
    dest = tmp_path / "rCRS.fasta"
    with pytest.raises(downloads.DownloadFailed):
        downloads._save_body(dest, _Body(b"<html>"), _SIZE, _NO_DEADLINE)
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize(
    ("meta", "reason"),
    [('{"etag": "abc', "it is not JSON"), ("[1, 2]", "it is not a JSON object")],
    ids=["cut-short", "a-list"],
)
def test_metadata_that_cannot_be_read_is_treated_as_missing(
    tmp_path: Path, meta: str, reason: str
) -> None:
    (tmp_path / "rCRS.fasta").write_bytes(FASTA)
    (tmp_path / ".rCRS.fasta.meta").write_text(meta)
    args = ["download", "--outdir", str(tmp_path), "--resource", "rcrs", "--check-updates"]
    result = CliRunner().invoke(main, args)
    assert result.exception is None or isinstance(result.exception, SystemExit)
    assert result.exit_code == 0, result.output
    assert "↑ rcrs: Update available" in result.stdout
    assert f"rcrs: its saved metadata cannot be read ({reason}); taken as missing" in (
        result.stderr
    )


def test_ctrl_c_while_saving_the_metadata_says_the_file_was_replaced(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch  # noqa: F811
) -> None:
    """It said the old file was kept, though the new one was in place."""
    (tmp_path / "rCRS.fasta").write_bytes(OTHER_FASTA)
    (tmp_path / ".rCRS.fasta.meta").write_text('{"etag": "old"}')
    serve({"rCRS.fasta": (200, FASTA, None)})

    def interrupted(dest: Path, metadata: dict) -> None:
        raise KeyboardInterrupt

    monkeypatch.setattr(download_metadata, "save_metadata", interrupted)
    args = ["download", "--outdir", str(tmp_path), "--resource", "rcrs", "--force"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 130, result.output
    assert (tmp_path / "rCRS.fasta").read_bytes() == FASTA
    assert "was kept" not in result.stderr
    assert "Interrupted after downloading rcrs: its new file is in place" in result.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == ["rCRS.fasta"]


def test_metadata_is_saved_whole_or_not_at_all(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A write that fails partway leaves the old metadata whole, no temporary file."""
    dest = tmp_path / "rCRS.fasta"
    (tmp_path / ".rCRS.fasta.meta").write_text('{"etag": "old"}')

    def half_then_full(data: object, handle: io.TextIOBase, **kwargs: object) -> None:
        handle.write('{"etag": "ne')
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(download_metadata.json, "dump", half_then_full)
    with pytest.raises(OSError):
        download_metadata.save_metadata(dest, {"etag": "new"})
    assert (tmp_path / ".rCRS.fasta.meta").read_text() == '{"etag": "old"}'
    assert sorted(p.name for p in tmp_path.iterdir()) == [".rCRS.fasta.meta"]


def _closed_port() -> int:
    """A local port nothing listens on."""
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        return int(probe.getsockname()[1])


def test_a_server_that_cannot_be_reached_is_said_in_plain_words(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    info = downloads.DOWNLOAD_RESOURCES["rcrs"]
    url = f"http://127.0.0.1:{_closed_port()}/rCRS.fasta"
    monkeypatch.setattr(downloads, "DOWNLOAD_RESOURCES", {"rcrs": {**_unpinned(info), "url": url}})
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 1, result.output
    assert "✗ Failed: cannot reach the server: Connection refused" in result.stderr
    assert "<urlopen error" not in result.stderr and "[Errno" not in result.stderr


def test_a_directory_that_cannot_be_written_is_said_in_plain_words(
    serve, tmp_path: Path  # noqa: F811
) -> None:
    serve({"rCRS.fasta": (200, FASTA, None)})
    outdir = tmp_path / "read-only"
    outdir.mkdir()
    outdir.chmod(0o500)
    try:
        result = _download(outdir, "rcrs")
    finally:
        outdir.chmod(0o700)
    assert result.exit_code == 1, result.output
    assert f"✗ Error: {outdir / 'rCRS.fasta'} cannot be written: Permission denied" in (
        result.stderr
    )
    assert "[Errno" not in result.stderr and ".part" not in result.stderr


def test_a_temporary_file_left_by_a_killed_download_is_removed(
    serve, tmp_path: Path  # noqa: F811
) -> None:
    """One left by SIGKILL stayed; with a name per download it would stay for
    good. Only one older than any download can run is removed: a newer one may be
    another download's, still running."""
    stale = tmp_path / f".rCRS.fasta.{'0123abcd' * 4}.part"
    old_name = tmp_path / ".rCRS.fasta.part"
    running = tmp_path / f".rCRS.fasta.{'89abcdef' * 4}.part"
    for path in (stale, old_name, running):
        path.write_bytes(b">half")
    recent = time.time() - downloads.STALE_PART_SECONDS + 60
    os.utime(running, (recent, recent))
    long_ago = time.time() - downloads.STALE_PART_SECONDS - 1
    for path in (stale, old_name):
        os.utime(path, (long_ago, long_ago))
    serve({"rCRS.fasta": (200, FASTA, None)})
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 0, result.output
    names = sorted(p.name for p in tmp_path.iterdir())
    assert names == [running.name, ".rCRS.fasta.meta", "rCRS.fasta"]


def test_a_tree_nested_too_deeply_is_said_as_tree_says_it(
    serve, tmp_path: Path  # noqa: F811
) -> None:
    """The download said "it is not JSON", --tree "nested too deeply"."""
    serve({"mitoleaf_tree.json": (200, TOO_DEEP + b"]" * 100_000, None)})
    result = _download(tmp_path, "mitoleaf-tree")
    assert result.exit_code == 1, result.output
    assert "mitoLeaf tree" in result.stderr
    assert ": the JSON is nested too deeply to read" in result.stderr


def test_check_updates_reads_each_saved_metadata_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A 300 MB ``.meta`` was read twice (651 MB of memory)."""
    (tmp_path / "rCRS.fasta").write_bytes(FASTA)
    (tmp_path / ".rCRS.fasta.meta").write_text('{"etag": "a"}')
    read = []
    real = downloads.read_metadata

    def counted(dest: Path) -> tuple:
        read.append(dest.name)
        return real(dest)

    monkeypatch.setattr(downloads, "read_metadata", counted)
    monkeypatch.setattr(downloads, "_get_remote_metadata", lambda *a: {"etag": "a"})
    args = ["download", "--outdir", str(tmp_path), "--resource", "rcrs", "--check-updates"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    assert "✓ rcrs: Up to date" in result.output
    assert read == ["rCRS.fasta"]


def test_a_tree_with_a_name_spaced_around_is_refused(serve, tmp_path: Path) -> None:  # noqa: F811
    """' L0' was taken as a node apart from 'L0'."""
    tree = {"name": "mt-MRCA", "children": [{"name": "L0"}, {"name": " L0"}]}
    serve({"mitoleaf_tree.json": (200, json.dumps(tree).encode(), None)})
    result = _download(tmp_path, "mitoleaf-tree")
    assert result.exit_code == 1, result.output
    assert "node children[1] is named ' L0': a name must not start or end" in result.stderr
    assert not (tmp_path / "mitoleaf_tree.json").exists()
