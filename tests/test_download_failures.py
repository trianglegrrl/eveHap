"""`evehap download` fails loudly: exit 1 when any requested resource fails,
the others still attempted, each failure named; a body shorter than its Content-Length,
an empty body, or a body that is not the resource's format (an HTML error page served
with 200) is a failure and leaves no file. A local HTTP server only (127.0.0.1)."""

from __future__ import annotations

import http.server
import shlex
import threading
from collections.abc import Callable, Iterator
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap import downloads
from evehap.cli import main

JSON = b'{"name": "mtMRCA", "children": []}'
CSV = b"haplogroup,accession\nH2a2a1,NC_012920\n"
HTML = b"<html><body>Rate limited</body></html>"
#: What each served path answers: status, body, Content-Length (None: the body's own)
Reply = tuple[int, bytes, "str | None"]


def _handler(replies: dict[str, Reply]) -> type:
    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def do_HEAD(self) -> None:
            self.send_response(405)
            self.end_headers()

        def do_GET(self) -> None:
            status, body, length = replies[self.path.lstrip("/")]
            self.send_response(status)
            self.send_header("Content-Length", str(len(body)) if length is None else length)
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *args: object) -> None:
            pass

    return Handler


def _unpinned(info: dict) -> dict:
    """A resource without its sha256 and size pin: the bodies served here stand in for the
    real files (the pins are tested in test_download_pins.py)."""
    return {key: value for key, value in info.items() if key not in ("sha256", "size")}


@pytest.fixture
def serve(monkeypatch: pytest.MonkeyPatch) -> Iterator[Callable[[dict[str, Reply]], None]]:
    """Serve ``replies`` by file name; every resource named in them points at it."""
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


def _download(outdir: Path, *resources: str) -> Result:
    args = ["download", "--outdir", str(outdir)]
    for name in resources:
        args += ["--resource", name]
    return CliRunner().invoke(main, args)


@pytest.mark.parametrize(
    ("resource", "filename", "body"),
    [
        ("mitoleaf-representatives", "mitoleaf_representatives.csv", CSV),
        ("mitoleaf-tree", "mitoleaf_tree.json", JSON),
        ("mitoleaf-representatives", "mitoleaf_representatives.csv", CSV),
    ],
)
def test_a_good_body_is_saved_and_exits_0(
    serve, tmp_path: Path, resource: str, filename: str, body: bytes
) -> None:
    serve({filename: (200, body, None)})
    result = _download(tmp_path, resource)
    assert result.exit_code == 0, result.output
    assert (tmp_path / filename).read_bytes() == body
    assert not [p.name for p in tmp_path.iterdir() if p.name.endswith(".part")]


@pytest.mark.parametrize(
    ("resource", "filename"),
    [
        ("mitoleaf-representatives", "mitoleaf_representatives.csv"),
        ("mitoleaf-tree", "mitoleaf_tree.json"),
        ("mitoleaf-representatives", "mitoleaf_representatives.csv"),
    ],
)
def test_an_html_page_served_with_200_is_refused(
    serve, tmp_path: Path, resource: str, filename: str
) -> None:
    serve({filename: (200, HTML, None)})
    result = _download(tmp_path, resource)
    assert result.exit_code == 1
    assert "not the expected format" in result.stderr
    assert not (tmp_path / filename).exists()
    assert f"Failed: {resource}" in result.stderr


@pytest.mark.parametrize(
    ("reply", "said"),
    [
        ((404, b"", None), "HTTP Error 404"),
        ((500, b"", None), "HTTP Error 500"),
        ((200, b"", None), "empty"),
        ((200, CSV, str(len(CSV) + 100)), ""),
        ((200, b"haplogroup accession\n", None), "not the expected format"),
    ],
    ids=["404", "500", "empty", "truncated", "csv-without-a-comma"],
)
def test_a_failed_download_exits_1_and_writes_nothing(
    serve, tmp_path: Path, reply: Reply, said: str
) -> None:
    serve({"mitoleaf_representatives.csv": reply})
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 1
    assert said in result.stderr
    assert "Failed: mitoleaf-representatives" in result.stderr
    assert not (tmp_path / "mitoleaf_representatives.csv").exists()


def test_an_http_error_does_not_blame_the_network(serve, tmp_path: Path) -> None:
    """The server answered, so the connection was not the fault."""
    serve({"mitoleaf_representatives.csv": (404, b"", None)})
    result = _download(tmp_path, "mitoleaf-representatives")
    assert "Check your network connection" not in result.stderr


def test_an_http_error_says_what_to_do(serve, tmp_path: Path) -> None:
    serve({"mitoleaf_representatives.csv": (404, b"", None)})
    result = _download(tmp_path, "mitoleaf-representatives")
    hint = (
        "The server answered but did not send the file (HTTP 404); try again later, "
        "and report it if it persists."
    )
    assert hint in [line.strip() for line in result.stderr.splitlines()]


def test_one_failure_does_not_stop_the_others(serve, tmp_path: Path) -> None:
    serve(
        {"mitoleaf_representatives.csv": (404, b"", None), "mitoleaf_tree.json": (200, JSON, None)}
    )
    result = _download(tmp_path, "mitoleaf-representatives", "mitoleaf-tree")
    assert result.exit_code == 1
    assert (tmp_path / "mitoleaf_tree.json").read_bytes() == JSON
    assert not (tmp_path / "mitoleaf_representatives.csv").exists()
    assert "Failed: mitoleaf-representatives" in result.stderr
    assert "mitoleaf-tree" not in result.stderr.split("Failed:")[-1]


def test_a_failed_download_keeps_the_file_already_there(serve, tmp_path: Path) -> None:
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(CSV)
    serve({"mitoleaf_representatives.csv": (200, HTML, None)})
    result = CliRunner().invoke(
        main,
        [
            "download",
            "--outdir",
            str(tmp_path),
            "--resource",
            "mitoleaf-representatives",
            "--force",
        ],
    )
    assert result.exit_code == 1
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == CSV


def test_a_size_header_that_is_not_ascii_digits_does_not_abort(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """``"²".isdigit()`` is True but ``int("²")`` raises."""
    serve({"mitoleaf_representatives.csv": (200, CSV, None)})
    monkeypatch.setattr(downloads, "_get_remote_metadata", lambda *a: {"content_length": "²"})
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 0, result.output
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == CSV


def test_the_suggested_command_quotes_a_path_with_a_space(serve, tmp_path: Path) -> None:
    outdir = tmp_path / "my data"
    serve({"mitoleaf_tree.json": (200, JSON, None)})
    result = _download(outdir, "mitoleaf-tree")
    assert result.exit_code == 0, result.output
    tree = shlex.quote(str(outdir / "mitoleaf_tree.json"))
    assert f"--tree-type mitoleaf --tree {tree}" in result.output


def test_a_download_leaves_only_the_file(serve, tmp_path: Path) -> None:
    """Nothing reads a metadata file beside it: --check-updates compares sha256s."""
    serve({"mitoleaf_representatives.csv": (200, CSV, None)})
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 0, result.output
    assert sorted(p.name for p in tmp_path.iterdir()) == ["mitoleaf_representatives.csv"]
