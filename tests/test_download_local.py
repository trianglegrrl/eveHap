"""`evehap download` against a local HTTP server (127.0.0.1, no real network): a size
header that is missing or not a number, a truncated body and a reply that is not HTTP
are reported, never a traceback (TASKS.md B10)."""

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


def _handler(
    head: Callable[[http.server.BaseHTTPRequestHandler], None], body: bytes, length: str
) -> type:
    """A request handler answering HEAD with ``head`` and GET with ``body``, sent with
    the Content-Length ``length`` (empty: none)."""

    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def do_HEAD(self) -> None:
            head(self)

        def do_GET(self) -> None:
            self.send_response(200)
            if length:
                self.send_header("Content-Length", length)
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *args: object) -> None:
            pass

    return Handler


def _head_with(length: str) -> Callable[[http.server.BaseHTTPRequestHandler], None]:
    def head(handler: http.server.BaseHTTPRequestHandler) -> None:
        handler.send_response(200)
        if length:
            handler.send_header("Content-Length", length)
        handler.end_headers()

    return head


def _head_not_http(handler: http.server.BaseHTTPRequestHandler) -> None:
    handler.wfile.write(b"NOT AN HTTP REPLY\r\n\r\n")


@pytest.fixture
def serve(monkeypatch) -> Iterator[Callable[[type], None]]:
    """Serve with a handler class; the only download resource (mitoleaf-representatives) points at it."""
    servers = []

    def start(handler: type) -> None:
        server = http.server.HTTPServer(("127.0.0.1", 0), handler)
        threading.Thread(target=server.serve_forever, daemon=True).start()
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


@pytest.mark.parametrize("head_length", ["", "many"], ids=["no-length", "not-a-number"])
def test_a_size_header_missing_or_not_a_number_still_downloads(
    serve, tmp_path: Path, head_length: str
) -> None:
    serve(_handler(_head_with(head_length), BODY, str(len(BODY))))
    result = _download(tmp_path)
    assert result.exception is None or isinstance(result.exception, SystemExit)
    assert result.exit_code == 0
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == BODY
    assert "Size:" not in result.output
    assert "Error" not in result.output


def test_a_size_header_under_1_mb_is_not_printed(serve, tmp_path: Path) -> None:
    serve(_handler(_head_with(str(len(BODY))), BODY, str(len(BODY))))
    result = _download(tmp_path)
    assert result.exit_code == 0
    assert "Size:" not in result.output
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == BODY


def test_a_size_header_over_1_mb_is_printed(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    length = str(len(LARGE_BODY))
    serve(_handler(_head_with(length), LARGE_BODY, length))
    result = _download(tmp_path)
    assert result.exit_code == 0
    assert "   Size: 1.5 MB" in result.output
    assert (tmp_path / "mitoleaf_representatives.csv").stat().st_size == len(LARGE_BODY)


def test_a_truncated_body_is_reported_and_nothing_written(serve, tmp_path: Path) -> None:
    # Content-Length promises more than is sent: http.client raises IncompleteRead,
    # an HTTPException that is not an OSError
    serve(_handler(_head_with(""), BODY, str(len(BODY) + 100)))
    result = _download(tmp_path)
    assert result.exit_code == 1  # a failed download exits 1
    assert f"the server sent {len(BODY)} of the {len(BODY) + 100} bytes" in result.stderr
    assert not (tmp_path / "mitoleaf_representatives.csv").exists()


def test_remote_metadata_of_a_reply_that_is_not_http_is_empty(serve) -> None:
    # http.client raises BadStatusLine, an HTTPException that is not an OSError
    serve(_handler(_head_not_http, BODY, str(len(BODY))))
    url = downloads.DOWNLOAD_RESOURCES["mitoleaf-representatives"]["url"]
    assert downloads._get_remote_metadata(url) == {}


def test_a_reply_that_is_not_http_is_reported(serve, tmp_path: Path) -> None:
    serve(_handler(_head_not_http, BODY, str(len(BODY))))
    result = _download(tmp_path)
    assert result.exit_code == 0
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == BODY
