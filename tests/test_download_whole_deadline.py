"""DOWNLOAD_DEADLINE bounds a whole download, not only its body: a server
sending its response headers one line at a time, each well within DOWNLOAD_TIMEOUT, ran
181 s with the deadline at 5 s, whether it trickled the HEAD request's reply or the
GET's. A local HTTP server only (127.0.0.1)."""

from __future__ import annotations

import http.server
import threading
import time
from collections.abc import Iterator
from pathlib import Path

import pytest

from evehap import downloads
from tests.test_download_failures import POLL, _download, _unpinned

#: Seconds between header lines, and how many: 40 s in all
HEADER_GAP = 0.2
HEADER_LINES = 200
#: The deadline the tests set, and how long a stopped download may take at most
DEADLINE = 1.0
STOPPED_WITHIN = 6.0


def _trickle_headers(handler: http.server.BaseHTTPRequestHandler) -> None:
    handler.send_response_only(200)
    handler.flush_headers()
    for index in range(HEADER_LINES):
        handler.wfile.write(f"X-Slow-{index}: x\r\n".encode())
        handler.wfile.flush()
        time.sleep(HEADER_GAP)


def _handler(slow_head: bool) -> type:
    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def do_HEAD(self) -> None:
            try:
                if slow_head:
                    _trickle_headers(self)
                else:
                    self.send_response(405)
                    self.end_headers()
            except OSError:  # the client hung up: what the test wants
                pass

        def do_GET(self) -> None:
            try:
                _trickle_headers(self)
            except OSError:
                pass

        def log_message(self, *args: object) -> None:
            pass

    return Handler


@pytest.fixture
def slow_server(monkeypatch: pytest.MonkeyPatch) -> Iterator[object]:
    servers = []

    def start(slow_head: bool) -> None:
        server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _handler(slow_head))
        server.daemon_threads = True
        threading.Thread(target=server.serve_forever, args=(POLL,), daemon=True).start()
        servers.append(server)
        info = downloads.DOWNLOAD_RESOURCES["mitoleaf-representatives"]
        url = f"http://127.0.0.1:{server.server_port}/mitoleaf_representatives.csv"
        monkeypatch.setattr(
            downloads,
            "DOWNLOAD_RESOURCES",
            {"mitoleaf-representatives": {**_unpinned(info), "url": url}},
        )
        monkeypatch.setattr(downloads, "DOWNLOAD_DEADLINE", DEADLINE)

    yield start
    for server in servers:
        server.shutdown()
        server.server_close()


@pytest.mark.parametrize("slow_head", [False, True], ids=["get", "head"])
def test_headers_trickled_past_the_deadline_stop_the_download(
    slow_server, tmp_path: Path, slow_head: bool
) -> None:
    slow_server(slow_head)
    started = time.monotonic()
    result = _download(tmp_path, "mitoleaf-representatives")
    assert time.monotonic() - started < STOPPED_WITHIN
    assert result.exit_code == 1, result.output
    assert f"took longer than {DEADLINE:g} seconds" in result.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == []
