"""What ``evehap download`` accepts and how it ends: a size header too large
for any resource is a failure, not a traceback; a FASTA with a UTF-8 BOM is accepted;
a JSON body must be the resource's shape (the tree a mitoLeaf node, the motifs an
object of text); a file in place is reported as downloaded even when its metadata
cannot be saved; Ctrl-C exits 130, keeping the file there and leaving no ``.part``."""

from __future__ import annotations

import http.server
import json
import threading
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import BinaryIO

import pytest
from click.testing import CliRunner

from evehap import download_metadata, downloads
from evehap.cli import main
from tests.test_download_failures import FASTA, JSON, Reply, _download, _handler, _unpinned

MOTIFS = json.dumps({"mt-MRCA": "73G 263G", "L0": "73G 1048T"}).encode()


@pytest.fixture
def serve(monkeypatch: pytest.MonkeyPatch) -> Iterator[Callable[[dict[str, Reply]], None]]:
    """Serve ``replies`` by file name, as test_download_failures' fixture of that name."""
    servers = []

    def start(replies: dict[str, Reply]) -> None:
        server = http.server.HTTPServer(("127.0.0.1", 0), _handler(replies))
        threading.Thread(target=server.serve_forever, daemon=True).start()
        servers.append(server)
        resources = {
            name: {
                **_unpinned(info),
                "url": f"http://127.0.0.1:{server.server_port}/{info['filename']}",
            }
            for name, info in downloads.DOWNLOAD_RESOURCES.items()
            if info["filename"] in replies
        }
        monkeypatch.setattr(downloads, "DOWNLOAD_RESOURCES", resources)

    yield start
    for server in servers:
        server.shutdown()
        server.server_close()


def test_a_size_header_too_large_for_any_resource_is_a_failure(serve, tmp_path: Path) -> None:
    serve({"rCRS.fasta": (200, FASTA, "99999999999999999999")})
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 1, result.output
    assert not isinstance(result.exception, OverflowError)
    assert "99999999999999999999 bytes" in result.stderr
    assert "Failed: rcrs" in result.stderr
    assert not (tmp_path / "rCRS.fasta").exists()


def test_a_fasta_that_starts_with_a_utf8_bom_is_accepted(serve, tmp_path: Path) -> None:
    body = b"\xef\xbb\xbf" + FASTA
    serve({"rCRS.fasta": (200, body, None)})
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 0, result.output
    assert (tmp_path / "rCRS.fasta").read_bytes() == body


@pytest.mark.parametrize(
    ("resource", "filename", "body"),
    [
        ("mitoleaf-tree", "mitoleaf_tree.json", b"null"),
        ("mitoleaf-tree", "mitoleaf_tree.json", b'"oops"'),
        ("mitoleaf-tree", "mitoleaf_tree.json", b"[]"),
        ("mitoleaf-tree", "mitoleaf_tree.json", b'{"children": "x"}'),
        ("mitoleaf-tree", "mitoleaf_tree.json", b"{}"),
        ("mitoleaf-motifs", "mitoleaf_motifs.json", b"null"),
        ("mitoleaf-motifs", "mitoleaf_motifs.json", b"[1, 2]"),
        ("mitoleaf-motifs", "mitoleaf_motifs.json", b'{"H": 5}'),
        ("mitoleaf-motifs", "mitoleaf_motifs.json", b"{}"),
    ],
)
def test_a_json_body_that_is_not_the_resource_is_refused(
    serve, tmp_path: Path, resource: str, filename: str, body: bytes
) -> None:
    serve({filename: (200, body, None)})
    result = _download(tmp_path, resource)
    assert result.exit_code == 1, result.output
    assert "not the expected format" in result.stderr
    assert not (tmp_path / filename).exists()


@pytest.mark.parametrize(
    ("resource", "filename", "body"),
    [
        ("mitoleaf-tree", "mitoleaf_tree.json", JSON),
        ("mitoleaf-tree", "mitoleaf_tree.json", b"\xef\xbb\xbf" + JSON),
        ("mitoleaf-motifs", "mitoleaf_motifs.json", MOTIFS),
    ],
)
def test_a_json_body_of_the_resource_s_shape_is_saved(
    serve, tmp_path: Path, resource: str, filename: str, body: bytes
) -> None:
    serve({filename: (200, body, None)})
    result = _download(tmp_path, resource)
    assert result.exit_code == 0, result.output
    assert (tmp_path / filename).read_bytes() == body


def _fail_metadata(dest: Path, metadata: dict) -> None:
    raise PermissionError(13, "Permission denied")


def test_a_file_in_place_whose_metadata_cannot_be_saved_is_downloaded(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    stale = tmp_path / ".rCRS.fasta.meta"
    stale.write_text('{"etag": "old"}')
    serve({"rCRS.fasta": (200, FASTA, None)})
    monkeypatch.setattr(download_metadata, "save_metadata", _fail_metadata)
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 0, result.output
    assert (tmp_path / "rCRS.fasta").read_bytes() == FASTA
    assert "Failed" not in result.output
    assert "Downloaded" in result.output
    assert "Permission denied" in result.stderr
    assert "--check-updates" in result.stderr
    assert not stale.exists()  # it described the file replaced


def _interrupt(*args: object, **kwargs: object) -> None:
    raise KeyboardInterrupt


@pytest.mark.parametrize("where", ["urlopen", "replace"])
def test_ctrl_c_exits_130_keeping_the_file_and_leaving_no_part(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, where: str
) -> None:
    old = b">old\nACGT\n"
    (tmp_path / "rCRS.fasta").write_bytes(old)
    serve({"rCRS.fasta": (200, FASTA, None)})
    if where == "urlopen":
        monkeypatch.setattr(downloads, "_open_url", _interrupt)
    else:
        monkeypatch.setattr(downloads.os, "replace", _interrupt)
    args = ["download", "--outdir", str(tmp_path), "--resource", "rcrs", "--force"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 130, result.output
    assert "Interrupted" in result.stderr
    assert "rcrs" in result.stderr
    assert (tmp_path / "rCRS.fasta").read_bytes() == old
    assert sorted(p.name for p in tmp_path.iterdir()) == ["rCRS.fasta"]


def test_a_body_one_byte_short_of_its_content_length_is_refused(serve, tmp_path: Path) -> None:
    serve({"rCRS.fasta": (200, FASTA, str(len(FASTA) + 1))})
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 1, result.output
    assert f"the server sent {len(FASTA)} of the {len(FASTA) + 1} bytes" in result.stderr
    assert not (tmp_path / "rCRS.fasta").exists()


def test_a_write_that_fails_partway_leaves_the_old_file_whole(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The body goes to a ``.part`` file moved into place: a disk filling up partway
    through never leaves half a file where the old one was, as writing straight
    to the destination would."""
    old = b">old\nACGTACGT\n"
    (tmp_path / "rCRS.fasta").write_bytes(old)
    serve({"rCRS.fasta": (200, FASTA, None)})

    def half_then_full(response: object, handle: BinaryIO, *limits: object) -> int:
        handle.write(FASTA[: len(FASTA) // 2])
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(downloads, "_stream_body", half_then_full)
    args = ["download", "--outdir", str(tmp_path), "--resource", "rcrs", "--force"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 1, result.output
    assert "No space left on device" in result.stderr
    assert (tmp_path / "rCRS.fasta").read_bytes() == old
    assert sorted(p.name for p in tmp_path.iterdir()) == ["rCRS.fasta"]
