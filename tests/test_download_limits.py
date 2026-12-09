"""How much ``evehap download`` reads: the size limit holds for a body sent
without a Content-Length (chunked, or read until the server closes), and a download that
takes longer in all than DOWNLOAD_DEADLINE stops, however steadily the server trickles.
A local HTTP server only (127.0.0.1)."""

from __future__ import annotations

import http.client
import http.server
import threading
import time
from collections.abc import Callable, Iterator
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap import downloads
from evehap.cli import main
from tests.test_download_failures import _unpinned

#: A CSV body in pieces: a header line, then rows
HEADER = b"haplogroup,accession\n"
ROW = b"H2a2a1,NC_012920\n"
#: The size limit the tests set, so a body past it is small to serve
SMALL_LIMIT = 4096


def _send_chunked(handler: http.server.BaseHTTPRequestHandler, pieces: list[bytes]) -> None:
    handler.send_response(200)
    handler.send_header("Transfer-Encoding", "chunked")
    handler.end_headers()
    for piece in pieces:
        handler.wfile.write(b"%x\r\n%s\r\n" % (len(piece), piece))
    handler.wfile.write(b"0\r\n\r\n")


def _send_until_close(handler: http.server.BaseHTTPRequestHandler, pieces: list[bytes]) -> None:
    handler.send_response(200)
    handler.end_headers()
    for piece in pieces:
        handler.wfile.write(piece)


def _send_trickle(handler: http.server.BaseHTTPRequestHandler, pieces: list[bytes]) -> None:
    handler.send_response(200)
    handler.end_headers()
    for piece in pieces:
        handler.wfile.write(piece)
        handler.wfile.flush()
        time.sleep(0.05)


SENDERS = {"chunked": _send_chunked, "until-close": _send_until_close}


def _handler(send: Callable[..., None], pieces: list[bytes]) -> type:
    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def do_HEAD(self) -> None:
            self.send_response(405)
            self.send_header("Content-Length", "0")
            self.end_headers()

        def do_GET(self) -> None:
            self.close_connection = True
            try:
                send(self, pieces)
            except OSError:  # the client stopped reading: what the tests want
                pass

        def log_message(self, *args: object) -> None:
            pass

    return Handler


@pytest.fixture
def serve(monkeypatch: pytest.MonkeyPatch) -> Iterator[Callable[[type], None]]:
    """Serve with a handler class; the only resource (representatives) points at it."""
    servers = []

    def start(handler: type) -> None:
        server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
        server.daemon_threads = True
        threading.Thread(target=server.serve_forever, daemon=True).start()
        servers.append(server)
        info = downloads.DOWNLOAD_RESOURCES["mitoleaf-representatives"]
        url = f"http://127.0.0.1:{server.server_port}/{info['filename']}"
        resources = {"mitoleaf-representatives": {**_unpinned(info), "url": url}}
        monkeypatch.setattr(downloads, "DOWNLOAD_RESOURCES", resources)

    yield start
    for server in servers:
        server.shutdown()
        server.server_close()


def _limit(monkeypatch: pytest.MonkeyPatch, most: int) -> None:
    """Set the representatives CSV's size limit to ``most`` bytes."""
    info = downloads.DOWNLOAD_RESOURCES["mitoleaf-representatives"]
    monkeypatch.setitem(info, "max_bytes", most)


def _download(outdir: Path) -> Result:
    args = ["download", "--outdir", str(outdir), "--resource", "mitoleaf-representatives"]
    return CliRunner().invoke(main, args)


def _rows(size: int) -> list[bytes]:
    """A CSV of at least ``size`` bytes, in pieces of 64 rows."""
    rows = size // len(ROW) + 1
    return [HEADER] + [ROW * 64] * (rows // 64 + 1)


@pytest.mark.parametrize("how", sorted(SENDERS))
def test_a_body_without_a_length_past_the_limit_is_refused(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, how: str
) -> None:
    _limit(monkeypatch, SMALL_LIMIT)
    serve(_handler(SENDERS[how], _rows(4 * SMALL_LIMIT)))
    result = _download(tmp_path)
    assert result.exit_code == 1, result.output
    assert f"more than the {SMALL_LIMIT} bytes" in result.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == []


@pytest.mark.parametrize("how", sorted(SENDERS))
def test_a_body_without_a_length_within_the_limit_is_saved(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, how: str
) -> None:
    _limit(monkeypatch, SMALL_LIMIT)
    pieces = [HEADER, ROW * 10]
    serve(_handler(SENDERS[how], pieces))
    result = _download(tmp_path)
    assert result.exit_code == 0, result.output
    saved = tmp_path / "mitoleaf_representatives.csv"
    assert saved.read_bytes() == b"".join(pieces)


def test_a_body_exactly_at_the_limit_is_saved(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    body = HEADER + b"x" * (SMALL_LIMIT - len(HEADER) - 1) + b"\n"
    _limit(monkeypatch, len(body))
    serve(_handler(_send_chunked, [body]))
    result = _download(tmp_path)
    assert result.exit_code == 0, result.output
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == body


def test_a_download_still_trickling_at_the_deadline_stops(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Each read arrives well within DOWNLOAD_TIMEOUT, so only the overall limit
    stops it: 200 rows at 0.05 s apart would take 10 s."""
    monkeypatch.setattr(downloads, "DOWNLOAD_DEADLINE", 0.5)
    serve(_handler(_send_trickle, [HEADER] + [ROW] * 200))
    started = time.monotonic()
    result = _download(tmp_path)
    assert time.monotonic() - started < 5
    assert result.exit_code == 1, result.output
    assert "took longer than 0.5 seconds" in result.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == []


def _headers(fields: dict[str, str]) -> http.client.HTTPMessage:
    """Response headers as http.client gives them (``get_all`` reads every one)."""
    message = http.client.HTTPMessage()
    for name, value in fields.items():
        message[name] = value
    return message


class _LongerThanDeclared:
    """A response whose body runs past its Content-Length (http.client stops at the
    length, so only a stand-in can send it)."""

    headers = _headers({"Content-Length": str(len(HEADER))})

    def __init__(self) -> None:
        self._pieces = [HEADER, ROW]

    def read1(self, size: int) -> bytes:
        return self._pieces.pop(0) if self._pieces else b""

    def __enter__(self) -> _LongerThanDeclared:
        return self

    def __exit__(self, *args: object) -> None:
        pass


def test_a_body_longer_than_its_content_length_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(downloads, "_get_remote_metadata", lambda *a: {})
    monkeypatch.setattr(downloads, "_open_url", lambda *a, **k: _LongerThanDeclared())
    result = _download(tmp_path)
    assert result.exit_code == 1, result.output
    assert f"more than the {len(HEADER)} bytes it announced" in result.stderr
    assert not (tmp_path / "mitoleaf_representatives.csv").exists()


def test_a_declared_length_one_byte_past_the_limit_is_refused_before_reading(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The limit is the resource's own, not twice it."""

    class Announced(_LongerThanDeclared):
        headers = _headers({"Content-Length": str(SMALL_LIMIT + 1)})

        def read1(self, size: int) -> bytes:
            raise AssertionError("the body was read")

    _limit(monkeypatch, SMALL_LIMIT)
    monkeypatch.setattr(downloads, "_get_remote_metadata", lambda *a: {})
    monkeypatch.setattr(downloads, "_open_url", lambda *a, **k: Announced())
    result = _download(tmp_path)
    assert result.exit_code == 1, result.output
    assert f"the server announced {SMALL_LIMIT + 1} bytes" in result.stderr


def test_a_body_without_a_length_one_byte_past_the_limit_is_refused(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    body = HEADER + b"x" * (SMALL_LIMIT - len(HEADER)) + b"\n"
    _limit(monkeypatch, SMALL_LIMIT)
    serve(_handler(_send_chunked, [body]))
    result = _download(tmp_path)
    assert result.exit_code == 1, result.output
    assert f"more than the {SMALL_LIMIT} bytes" in result.stderr
