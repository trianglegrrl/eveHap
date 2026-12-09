"""`evehap download` against a local HTTP server (127.0.0.1, no real network): it sends
one GET and no HEAD, and takes the size it prints from the GET's Content-Length; a size
header that is missing or not a number, a truncated body and a reply that is not HTTP are
reported, never a traceback (TASKS.md B10)."""

from __future__ import annotations

import http.server
import threading
from collections.abc import Callable, Iterator
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap import downloads
from evehap.cli import main
from tests.test_download_failures import _unpinned

BODY = b"haplogroup,accession\nH,X1\n"
#: A CSV body over 1 MB, so the size line is printed: 1.5 MB
LARGE_BODY = b"h,a\n" + b"A" * (3 * 512 * 1024 - 4)
#: How often a test server looks for its shutdown
POLL = 0.05


def _handler(body: bytes, length: str, methods: list[str] | None = None) -> type:
    """A request handler answering GET with ``body``, sent with the Content-Length
    ``length`` (empty: none), recording each request's method in ``methods``."""
    seen = [] if methods is None else methods

    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def do_HEAD(self) -> None:
            seen.append("HEAD")
            self.send_response(200)
            self.end_headers()

        def do_GET(self) -> None:
            seen.append("GET")
            self.send_response(200)
            if length:
                self.send_header("Content-Length", length)
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *args: object) -> None:
            pass

    return Handler


class _NotHttp(http.server.BaseHTTPRequestHandler):
    """Answers GET with a line that is not an HTTP status line."""

    def do_GET(self) -> None:
        self.wfile.write(b"NOT AN HTTP REPLY\r\n\r\n")

    def log_message(self, *args: object) -> None:
        pass


@pytest.fixture
def serve(monkeypatch) -> Iterator[Callable[[type], None]]:
    """Serve with a handler class; the only download resource (mitoleaf-representatives)
    points at it."""
    servers = []

    def start(handler: type) -> None:
        server = http.server.HTTPServer(("127.0.0.1", 0), handler)
        threading.Thread(target=server.serve_forever, args=(POLL,), daemon=True).start()
        servers.append(server)
        resource = {
            **_unpinned(downloads.DOWNLOAD_RESOURCES["mitoleaf-representatives"]),
            "url": f"http://127.0.0.1:{server.server_port}/mitoleaf_representatives.csv",
        }
        monkeypatch.setattr(downloads, "DOWNLOAD_RESOURCES", {"mitoleaf-representatives": resource})

    yield start
    for server in servers:
        server.shutdown()
        server.server_close()


def _download(outdir: Path):
    args = ["download", "--outdir", str(outdir), "--resource", "mitoleaf-representatives"]
    return CliRunner().invoke(main, args)


def test_a_download_sends_one_get_and_no_head(serve, tmp_path: Path) -> None:
    methods: list[str] = []
    serve(_handler(BODY, str(len(BODY)), methods))
    _download(tmp_path)
    assert methods == ["GET"]


@pytest.mark.parametrize("length", ["", "many"], ids=["no-length", "not-a-number"])
def test_a_size_header_missing_or_not_a_number_still_downloads(
    serve, tmp_path: Path, length: str
) -> None:
    serve(_handler(BODY, length))
    result = _download(tmp_path)
    assert result.exception is None or isinstance(result.exception, SystemExit)
    assert result.exit_code == 0, result.output
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == BODY
    assert "Size:" not in result.output


def test_a_size_header_under_1_mb_is_not_printed(serve, tmp_path: Path) -> None:
    serve(_handler(BODY, str(len(BODY))))
    result = _download(tmp_path)
    assert result.exit_code == 0
    assert "Size:" not in result.output


def test_a_size_header_over_1_mb_is_printed(serve, tmp_path: Path) -> None:
    serve(_handler(LARGE_BODY, str(len(LARGE_BODY))))
    result = _download(tmp_path)
    assert result.exit_code == 0
    assert "   Size: 1.5 MB" in result.output
    assert (tmp_path / "mitoleaf_representatives.csv").stat().st_size == len(LARGE_BODY)


def test_a_truncated_body_is_reported_and_nothing_written(serve, tmp_path: Path) -> None:
    # Content-Length promises more than is sent: http.client raises IncompleteRead,
    # an HTTPException that is not an OSError
    serve(_handler(BODY, str(len(BODY) + 100)))
    result = _download(tmp_path)
    assert result.exit_code == 1  # a failed download exits 1
    assert f"the server sent {len(BODY)} of the {len(BODY) + 100} bytes" in result.stderr
    assert not (tmp_path / "mitoleaf_representatives.csv").exists()


def test_a_reply_that_is_not_http_is_a_failure_not_a_traceback(serve, tmp_path: Path) -> None:
    # http.client raises BadStatusLine, an HTTPException that is not an OSError
    serve(_NotHttp)
    result = _download(tmp_path)
    assert result.exit_code == 1, result.output
    assert isinstance(result.exception, SystemExit)
    assert not (tmp_path / "mitoleaf_representatives.csv").exists()
