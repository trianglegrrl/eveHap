"""``evehap download --check-updates`` once every resource is pinned (TASKS.md E2): it says
whether each file in ``--outdir`` is the pinned one, and whether upstream now serves another
version than the pinned one, downloading nothing. When upstream cannot be reached it says it
could not check and exits 1; it never says a resource is up to date it did not check. A
local HTTP server only (127.0.0.1)."""

from __future__ import annotations

import hashlib
import http.server
import re
import socket
import threading
from collections.abc import Callable, Iterator
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap import downloads
from evehap.cli import main
from tests.test_download_failures import FASTA, Reply, _handler

#: Another rCRS body: what upstream serves once it has changed
NEWER = b">rCRS\nGATCACAGGTCTATCAC\n"

Serve = Callable[[Reply], None]


def _pinned(body: bytes) -> dict:
    return {"sha256": hashlib.sha256(body).hexdigest(), "size": len(body)}


@pytest.fixture
def upstream(monkeypatch: pytest.MonkeyPatch) -> Iterator[Serve]:
    """Serve ``reply`` as rCRS's upstream; rcrs is pinned to FASTA."""
    servers = []

    def start(reply: Reply) -> None:
        server = http.server.HTTPServer(("127.0.0.1", 0), _handler({"rCRS.fasta": reply}))
        threading.Thread(target=server.serve_forever, daemon=True).start()
        servers.append(server)
        _point_upstream(monkeypatch, f"http://127.0.0.1:{server.server_port}/rCRS.fasta")

    yield start
    for server in servers:
        server.shutdown()
        server.server_close()


def _point_upstream(monkeypatch: pytest.MonkeyPatch, url: str) -> None:
    info = {**downloads.DOWNLOAD_RESOURCES["rcrs"], **_pinned(FASTA), "upstream": url}
    monkeypatch.setattr(downloads, "DOWNLOAD_RESOURCES", {"rcrs": info})


def _closed_port() -> int:
    """A local port nothing listens on."""
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        return int(probe.getsockname()[1])


def _check(outdir: Path) -> Result:
    args = ["download", "--outdir", str(outdir), "--resource", "rcrs", "--check-updates"]
    return CliRunner().invoke(main, args)


@pytest.mark.parametrize("name", sorted(downloads.DOWNLOAD_RESOURCES))
def test_every_resource_records_where_upstream_serves_it_now(name: str) -> None:
    info = downloads.DOWNLOAD_RESOURCES[name]
    assert re.fullmatch(r"https://[^/]+/.+", info["upstream"]), info["upstream"]


@pytest.mark.parametrize("name", sorted(downloads.DOWNLOAD_RESOURCES))
def test_upstream_is_not_the_pinned_url(name: str) -> None:
    info = downloads.DOWNLOAD_RESOURCES[name]
    assert info["upstream"] != info["url"]


def test_unreachable_upstream_is_not_called_up_to_date(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    (tmp_path / "rCRS.fasta").write_bytes(FASTA)
    _point_upstream(monkeypatch, f"http://127.0.0.1:{_closed_port()}/rCRS.fasta")
    result = _check(tmp_path)
    assert "up to date" not in result.output.lower()


def test_unreachable_upstream_exits_1(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    (tmp_path / "rCRS.fasta").write_bytes(FASTA)
    _point_upstream(monkeypatch, f"http://127.0.0.1:{_closed_port()}/rCRS.fasta")
    result = _check(tmp_path)
    assert result.exit_code == 1, result.output


def test_unreachable_upstream_says_it_could_not_check_and_what_to_do(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    (tmp_path / "rCRS.fasta").write_bytes(FASTA)
    _point_upstream(monkeypatch, f"http://127.0.0.1:{_closed_port()}/rCRS.fasta")
    result = _check(tmp_path)
    assert (
        "upstream: could not check (cannot reach the server: Connection refused)" in result.stdout
    )
    assert (
        "Could not check upstream for: rcrs. Check your network connection and try again."
        in result.stderr
    )


def test_an_upstream_error_is_a_failure_to_check(upstream: Serve, tmp_path: Path) -> None:
    upstream((404, b"", None))
    (tmp_path / "rCRS.fasta").write_bytes(FASTA)
    result = _check(tmp_path)
    assert result.exit_code == 1, result.output
    assert "upstream: could not check (the server answered HTTP 404)" in result.stdout


def test_the_pinned_file_with_upstream_unchanged(upstream: Serve, tmp_path: Path) -> None:
    upstream((200, FASTA, None))
    (tmp_path / "rCRS.fasta").write_bytes(FASTA)
    result = _check(tmp_path)
    assert result.exit_code == 0, result.output
    assert "✓ rcrs: the pinned file\n      upstream: the same file\n" in result.stdout


def test_a_newer_upstream_version_is_reported(upstream: Serve, tmp_path: Path) -> None:
    upstream((200, NEWER, None))
    (tmp_path / "rCRS.fasta").write_bytes(FASTA)
    result = _check(tmp_path)
    assert result.exit_code == 0, result.output
    found = hashlib.sha256(NEWER).hexdigest()
    assert (
        f"upstream: a newer version (sha256 {found}); eveHap downloads the pinned one"
        in result.stdout
    )


def test_a_newer_upstream_version_changes_nothing_in_outdir(
    upstream: Serve, tmp_path: Path
) -> None:
    upstream((200, NEWER, None))
    (tmp_path / "rCRS.fasta").write_bytes(FASTA)
    _check(tmp_path)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["rCRS.fasta"]
    assert (tmp_path / "rCRS.fasta").read_bytes() == FASTA


def test_a_missing_file_is_named_with_the_command_that_fetches_it(
    upstream: Serve, tmp_path: Path
) -> None:
    upstream((200, FASTA, None))
    result = _check(tmp_path)
    assert result.exit_code == 0, result.output
    assert "✗ rcrs: Not downloaded" in result.stdout
    assert f"evehap download --outdir {tmp_path} --resource rcrs\n" in result.stdout


def test_a_file_that_is_not_the_pinned_one_is_named(upstream: Serve, tmp_path: Path) -> None:
    upstream((200, FASTA, None))
    (tmp_path / "rCRS.fasta").write_bytes(NEWER)
    result = _check(tmp_path)
    assert result.exit_code == 0, result.output
    assert "↑ rcrs: not the pinned file (sha256 " in result.stdout


def test_an_upstream_body_that_is_not_the_resource_is_a_failure_to_check(
    upstream: Serve, tmp_path: Path
) -> None:
    upstream((200, b"<html><body>Rate limited</body></html>", None))
    (tmp_path / "rCRS.fasta").write_bytes(FASTA)
    result = _check(tmp_path)
    assert result.exit_code == 1, result.output
    assert "upstream: could not check (the server returned something that is not" in result.stdout
