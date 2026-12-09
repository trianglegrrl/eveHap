"""``evehap download --check-updates`` once every resource is pinned (TASKS.md E2): it says
whether each file in ``--outdir`` is the pinned one, and whether upstream now serves another
version than the pinned one, downloading nothing. When upstream cannot be reached it says it
could not check and exits 1; it never says a resource is up to date it did not check. A
local HTTP server only (127.0.0.1)."""

from __future__ import annotations

import gzip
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
from tests.test_download_bodies import MOTIFS
from tests.test_download_failures import CSV, Reply, _handler

#: Another representatives body: what upstream serves once it has changed
NEWER = b"haplogroup,accession\nH,X3\n"

Serve = Callable[[Reply], None]

#: How often a test server looks for its shutdown: shuts down in 0.05 s, not 0.5 s
POLL = 0.05


def _pinned(body: bytes) -> dict:
    return {"sha256": hashlib.sha256(body).hexdigest(), "size": len(body)}


@pytest.fixture
def upstream(monkeypatch: pytest.MonkeyPatch) -> Iterator[Serve]:
    """Serve ``reply`` as the representatives' upstream; they are pinned to CSV."""
    servers = []

    def start(reply: Reply) -> None:
        server = http.server.HTTPServer(
            ("127.0.0.1", 0), _handler({"mitoleaf_representatives.csv": reply})
        )
        threading.Thread(target=server.serve_forever, args=(POLL,), daemon=True).start()
        servers.append(server)
        _point_upstream(
            monkeypatch, f"http://127.0.0.1:{server.server_port}/mitoleaf_representatives.csv"
        )

    yield start
    for server in servers:
        server.shutdown()
        server.server_close()


def _point_upstream(monkeypatch: pytest.MonkeyPatch, url: str) -> None:
    info = {
        **downloads.DOWNLOAD_RESOURCES["mitoleaf-representatives"],
        **_pinned(CSV),
        "upstream": url,
    }
    monkeypatch.setattr(downloads, "DOWNLOAD_RESOURCES", {"mitoleaf-representatives": info})


def _closed_port() -> int:
    """A local port nothing listens on."""
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        return int(probe.getsockname()[1])


def _check(outdir: Path) -> Result:
    args = [
        "download",
        "--outdir",
        str(outdir),
        "--resource",
        "mitoleaf-representatives",
        "--check-updates",
    ]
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
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    _point_upstream(monkeypatch, f"http://127.0.0.1:{_closed_port()}/mitoleaf_representatives.csv")
    result = _check(tmp_path)
    assert "up to date" not in result.output.lower()


def test_unreachable_upstream_exits_1(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    _point_upstream(monkeypatch, f"http://127.0.0.1:{_closed_port()}/mitoleaf_representatives.csv")
    result = _check(tmp_path)
    assert result.exit_code == 1, result.output


def test_unreachable_upstream_says_it_could_not_check_and_what_to_do(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    _point_upstream(monkeypatch, f"http://127.0.0.1:{_closed_port()}/mitoleaf_representatives.csv")
    result = _check(tmp_path)
    assert (
        "upstream: could not check (cannot reach the server: Connection refused)" in result.stdout
    )
    assert (
        "Could not check upstream for: mitoleaf-representatives. Check your network connection and try again."
        in result.stderr
    )


def test_an_upstream_error_is_a_failure_to_check(upstream: Serve, tmp_path: Path) -> None:
    upstream((404, b"", None))
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    result = _check(tmp_path)
    assert result.exit_code == 1, result.output
    assert "upstream: could not check (the server answered HTTP 404)" in result.stdout


def test_an_upstream_error_is_not_blamed_on_the_network(upstream: Serve, tmp_path: Path) -> None:
    upstream((404, b"", None))
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    result = _check(tmp_path)
    assert (
        "Could not check upstream for: mitoleaf-representatives; see the reasons above."
        in result.stderr
    )
    assert "network" not in result.stderr


def test_the_pinned_file_with_upstream_unchanged(upstream: Serve, tmp_path: Path) -> None:
    upstream((200, CSV, None))
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    result = _check(tmp_path)
    assert result.exit_code == 0, result.output
    assert (
        "✓ mitoleaf-representatives: the pinned file\n      upstream: the same file\n"
        in result.stdout
    )


def test_a_different_upstream_file_is_reported(upstream: Serve, tmp_path: Path) -> None:
    upstream((200, NEWER, None))
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    result = _check(tmp_path)
    assert result.exit_code == 0, result.output
    found = hashlib.sha256(NEWER).hexdigest()
    assert (
        f"upstream: a different file (sha256 {found}); eveHap downloads the pinned one"
        in result.stdout
    )


def test_a_different_upstream_file_is_summed_up(upstream: Serve, tmp_path: Path) -> None:
    upstream((200, NEWER, None))
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    result = _check(tmp_path)
    assert "Upstream serves a different version of: mitoleaf-representatives." in result.stdout


def test_a_different_upstream_file_changes_nothing_in_outdir(
    upstream: Serve, tmp_path: Path
) -> None:
    upstream((200, NEWER, None))
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    _check(tmp_path)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["mitoleaf_representatives.csv"]
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == CSV


def test_a_missing_file_is_named_with_the_command_that_fetches_it(
    upstream: Serve, tmp_path: Path
) -> None:
    upstream((200, CSV, None))
    result = _check(tmp_path)
    assert result.exit_code == 0, result.output
    assert "✗ mitoleaf-representatives: Not downloaded" in result.stdout
    assert (
        f"evehap download --outdir {tmp_path} --resource mitoleaf-representatives\n"
        in result.stdout
    )


def test_a_file_that_is_not_the_pinned_one_is_named(upstream: Serve, tmp_path: Path) -> None:
    upstream((200, CSV, None))
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(NEWER)
    result = _check(tmp_path)
    assert result.exit_code == 0, result.output
    assert "↑ mitoleaf-representatives: not the pinned file (sha256 " in result.stdout


def test_an_upstream_body_that_is_not_the_resource_is_a_failure_to_check(
    upstream: Serve, tmp_path: Path
) -> None:
    upstream((200, b"<html><body>Rate limited</body></html>", None))
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    result = _check(tmp_path)
    assert result.exit_code == 1, result.output
    assert "upstream: could not check (the server returned something that is not" in result.stdout


def test_a_refused_upstream_body_is_not_blamed_on_the_network(
    upstream: Serve, tmp_path: Path
) -> None:
    upstream((200, b"<html><body>Rate limited</body></html>", None))
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    result = _check(tmp_path)
    assert "network" not in result.stderr


def test_an_upstream_announced_past_its_limit_is_not_read(
    upstream: Serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    upstream((200, CSV, "1000"))
    monkeypatch.setitem(downloads.DOWNLOAD_RESOURCES["mitoleaf-representatives"], "max_bytes", 100)
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    result = _check(tmp_path)
    assert result.exit_code == 1, result.output
    assert "upstream: could not check (the server announced 1000 bytes, more than" in result.stdout


def _gzip_handler(body: bytes) -> type:
    """Answer every GET with ``body`` sent as Content-Encoding gzip."""

    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def do_GET(self) -> None:
            self.send_response(200)
            self.send_header("Content-Encoding", "gzip")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *args: object) -> None:
            pass

    return Handler


def test_a_compressed_upstream_is_not_hashed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    server = http.server.HTTPServer(("127.0.0.1", 0), _gzip_handler(gzip.compress(CSV)))
    threading.Thread(target=server.serve_forever, args=(POLL,), daemon=True).start()
    try:
        _point_upstream(monkeypatch, f"http://127.0.0.1:{server.server_port}/r.csv")
        (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
        result = _check(tmp_path)
    finally:
        server.shutdown()
        server.server_close()
    assert result.exit_code == 1, result.output
    assert "upstream: could not check (the server sent the file with Content-Encoding 'gzip'" in (
        result.stdout
    )


def _two_resources(monkeypatch: pytest.MonkeyPatch, reachable: str) -> None:
    """The representatives with an upstream nothing answers; the motifs pinned to what
    ``reachable`` serves."""
    resources = downloads.DOWNLOAD_RESOURCES
    representatives = {
        **resources["mitoleaf-representatives"],
        "upstream": f"http://127.0.0.1:{_closed_port()}/mitoleaf_representatives.csv",
    }
    motifs = {**resources["mitoleaf-motifs"], **_pinned(MOTIFS), "upstream": reachable}
    monkeypatch.setattr(
        downloads,
        "DOWNLOAD_RESOURCES",
        {"mitoleaf-motifs": motifs, "mitoleaf-representatives": representatives},
    )


def test_one_upstream_reachable_and_one_not_exits_1(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    server = http.server.HTTPServer(
        ("127.0.0.1", 0), _handler({"mitoleaf_motifs.json": (200, MOTIFS, None)})
    )
    threading.Thread(target=server.serve_forever, args=(POLL,), daemon=True).start()
    try:
        _two_resources(monkeypatch, f"http://127.0.0.1:{server.server_port}/mitoleaf_motifs.json")
        args = ["download", "--outdir", str(tmp_path), "--check-updates"]
        result = CliRunner().invoke(main, args)
    finally:
        server.shutdown()
        server.server_close()
    assert result.exit_code == 1, result.output
    assert "✗ mitoleaf-motifs: Not downloaded\n      upstream: the same file\n" in result.stdout
    assert "Could not check upstream for: mitoleaf-representatives." in result.stderr


def test_ctrl_c_while_checking_exits_130(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    def interrupted(info: dict) -> str:
        raise KeyboardInterrupt

    monkeypatch.setattr(downloads, "_upstream_sha256", interrupted)
    result = _check(tmp_path)
    assert result.exit_code == 130, result.output
    assert "Interrupted while checking mitoleaf-representatives" in result.stderr


def test_check_updates_does_not_download_a_missing_file(upstream: Serve, tmp_path: Path) -> None:
    upstream((200, CSV, None))
    outdir = tmp_path / "out"
    _check(outdir)
    assert not outdir.exists()
