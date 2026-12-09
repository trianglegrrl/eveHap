"""``evehap download`` and compressed bodies: a body sent with a
Content-Encoding other than identity is refused (it was saved compressed as
``mitoleaf_representatives.csv``, replacing a good one), the request asks for identity,
and the CSV check refuses bytes that are not text. A local HTTP server only."""

from __future__ import annotations

import gzip
import http.server
import threading
from collections.abc import Callable, Iterator
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap import downloads
from evehap.cli import main
from tests.test_download_failures import CSV, POLL, _unpinned

#: The good file a refused download must leave in place
OLD = b"haplogroup,accession\nOLD,KEEP\n"


def _handler(body: bytes, encoding: str | tuple[str, ...] | None, seen: list[str | None]) -> type:
    """Answer GET with ``body``, sent with ``encoding`` as its Content-Encoding (None:
    no header; a tuple: one header each); record each request's Accept-Encoding in
    ``seen``."""
    encodings = (encoding,) if isinstance(encoding, str) else encoding or ()

    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def do_HEAD(self) -> None:
            self.send_response(405)
            self.end_headers()

        def do_GET(self) -> None:
            seen.append(self.headers.get("Accept-Encoding"))
            self.send_response(200)
            self.send_header("Content-Length", str(len(body)))
            for value in encodings:
                self.send_header("Content-Encoding", value)
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *args: object) -> None:
            pass

    return Handler


@pytest.fixture
def serve(monkeypatch: pytest.MonkeyPatch) -> Iterator[Callable[..., list[str | None]]]:
    """Serve one body for the representatives CSV; the Accept-Encoding headers seen."""
    servers = []

    def start(body: bytes, encoding: str | tuple[str, ...] | None = None) -> list[str | None]:
        seen: list[str | None] = []
        server = http.server.HTTPServer(("127.0.0.1", 0), _handler(body, encoding, seen))
        threading.Thread(target=server.serve_forever, args=(POLL,), daemon=True).start()
        servers.append(server)
        info = downloads.DOWNLOAD_RESOURCES["mitoleaf-representatives"]
        url = f"http://127.0.0.1:{server.server_port}/{info['filename']}"
        resources = {"mitoleaf-representatives": {**_unpinned(info), "url": url}}
        monkeypatch.setattr(downloads, "DOWNLOAD_RESOURCES", resources)
        return seen

    yield start
    for server in servers:
        server.shutdown()
        server.server_close()


def _download_csv(outdir: Path) -> tuple[int, str]:
    (outdir / "mitoleaf_representatives.csv").write_bytes(OLD)
    args = ["download", "--outdir", str(outdir), "--resource", "mitoleaf-representatives"]
    result = CliRunner().invoke(main, [*args, "--force"])
    return result.exit_code, result.stderr


@pytest.mark.parametrize("encoding", ["gzip", "br", "deflate", "x-gzip"])
def test_a_compressed_body_is_refused_and_the_old_file_kept(
    serve, tmp_path: Path, encoding: str
) -> None:
    serve(gzip.compress(CSV), encoding)
    code, stderr = _download_csv(tmp_path)
    assert code == 1
    assert f"Content-Encoding {encoding!r}" in stderr
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == OLD
    assert sorted(p.name for p in tmp_path.iterdir()) == ["mitoleaf_representatives.csv"]


@pytest.mark.parametrize("encodings", [("identity", "gzip"), ("identity", "identity", "br")])
def test_every_content_encoding_header_is_checked(
    serve, tmp_path: Path, encodings: tuple[str, ...]
) -> None:
    """Only the first header was read: identity then gzip passed."""
    serve(CSV, encodings)
    code, stderr = _download_csv(tmp_path)
    assert code == 1
    assert f"Content-Encoding {encodings[-1]!r}" in stderr
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == OLD


@pytest.mark.parametrize("encoding", [None, "identity", "Identity", ("identity", "identity")])
def test_an_uncompressed_body_is_saved_and_identity_asked_for(
    serve, tmp_path: Path, encoding: str | tuple[str, ...] | None
) -> None:
    seen = serve(CSV, encoding)
    code, stderr = _download_csv(tmp_path)
    assert code == 0, stderr
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == CSV
    assert seen == ["identity"]


@pytest.mark.parametrize(
    "body",
    [
        gzip.compress(CSV),
        b"haplogroup,accession\nH\x00,X\n",
        b"haplogroup,accession\nH\xff\xfe,X\n",
    ],
    ids=["gzip-bytes", "nul", "not-utf8"],
)
def test_a_csv_body_that_is_not_text_is_refused(serve, tmp_path: Path, body: bytes) -> None:
    serve(body)
    code, stderr = _download_csv(tmp_path)
    assert code == 1
    assert "not the expected format" in stderr
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == OLD
