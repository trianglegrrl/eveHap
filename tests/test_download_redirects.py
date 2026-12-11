"""Where ``evehap download`` follows a redirect: only to https, or to http
when the resource's own URL is http. urllib refused ``file:`` but followed ``ftp:``.
A local HTTP server only (127.0.0.1)."""

from __future__ import annotations

import http.client
import http.server
import io
import threading
import urllib.error
import urllib.request
from collections.abc import Callable, Iterator
from pathlib import Path

import pytest

from evehap import downloads
from evehap.download_http import Deadline, opener
from tests.test_download_failures import CSV, POLL, _download, _unpinned


def _handler(location: str) -> type:
    """``/mitoleaf_representatives.csv`` redirects to ``location`` (a path is on this server); ``/real``
    serves the CSV."""

    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def do_HEAD(self) -> None:
            self.send_response(405)
            self.end_headers()

        def do_GET(self) -> None:
            if self.path == "/real":
                self.send_response(200)
                self.send_header("Content-Length", str(len(CSV)))
                self.end_headers()
                self.wfile.write(CSV)
                return
            self.send_response(302)
            self.send_header("Location", location)
            self.send_header("Content-Length", "0")
            self.end_headers()

        def log_message(self, *args: object) -> None:
            pass

    return Handler


@pytest.fixture
def redirect_to(monkeypatch: pytest.MonkeyPatch) -> Iterator[Callable[[str], None]]:
    servers = []

    def start(location: str) -> None:
        server = http.server.HTTPServer(("127.0.0.1", 0), _handler(location))
        threading.Thread(target=server.serve_forever, args=(POLL,), daemon=True).start()
        servers.append(server)
        info = downloads.DOWNLOAD_RESOURCES["mitoleaf-representatives"]
        url = f"http://127.0.0.1:{server.server_port}/mitoleaf_representatives.csv"
        monkeypatch.setattr(
            downloads,
            "DOWNLOAD_RESOURCES",
            {"mitoleaf-representatives": {**_unpinned(info), "url": url}},
        )

    yield start
    for server in servers:
        server.shutdown()
        server.server_close()


@pytest.mark.parametrize("location", ["ftp://127.0.0.1:1/x", "file:///etc/hosts"])
def test_a_redirect_to_another_scheme_is_refused(
    redirect_to, tmp_path: Path, location: str
) -> None:
    redirect_to(location)
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 1, result.output
    assert f"Redirection to url '{location}' is not allowed" in result.stderr
    assert "Connection refused" not in result.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == []


def test_a_redirect_within_http_is_followed_for_an_http_url(redirect_to, tmp_path: Path) -> None:
    redirect_to("/real")
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 0, result.output
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == CSV


def _redirect(opened: str, location: str) -> urllib.request.Request | None:
    """What the opener for ``opened`` makes of a 302 to ``location``."""
    # typeshed leaves out OpenerDirector.handlers, which build_opener fills
    handlers: list[urllib.request.BaseHandler] = vars(opener(Deadline(60), opened))["handlers"]
    handler = next(h for h in handlers if isinstance(h, urllib.request.HTTPRedirectHandler))
    request = urllib.request.Request(opened)
    headers = http.client.HTTPMessage()
    return handler.redirect_request(request, io.BytesIO(), 302, "Found", headers, location)


def test_an_https_url_is_not_redirected_to_http() -> None:
    with pytest.raises(urllib.error.HTTPError, match="is not allowed"):
        _redirect("https://example.org/a", "http://example.org/b")


def test_an_https_url_is_redirected_to_https() -> None:
    followed = _redirect("https://example.org/a", "https://example.org/b")
    assert followed is not None
    assert followed.full_url == "https://example.org/b"


def test_a_redirect_to_another_host_is_refused(redirect_to, tmp_path: Path) -> None:
    """Only the scheme was checked, so a server could send a download to any
    host. The real resources are not redirected at all (checked 2026-12-06)."""
    redirect_to("http://localhost:1/real")
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 1, result.output
    assert "Redirection to url 'http://localhost:1/real' is not allowed" in result.stderr
    assert "only to 127.0.0.1" in result.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == []


@pytest.mark.parametrize("location", ["https://example.org.evil.test/b", "https://evil.test/b"])
def test_an_https_url_is_not_redirected_to_another_host(location: str) -> None:
    with pytest.raises(urllib.error.HTTPError, match="only to example.org"):
        _redirect("https://example.org/a", location)


def test_a_redirect_to_the_same_host_in_another_case_is_followed() -> None:
    followed = _redirect("https://example.org/a", "https://EXAMPLE.org:443/b")
    assert followed is not None
    assert followed.full_url == "https://EXAMPLE.org:443/b"


@pytest.mark.parametrize(
    "location",
    ["https://example.org:8443/b", "https://example.org:80/b", "https://example.org:99999/b"],
)
def test_an_https_url_is_not_redirected_to_another_port(location: str) -> None:
    """The port was not checked, so a redirect to the same host on another
    port (another service) was followed."""
    with pytest.raises(urllib.error.HTTPError, match="only to example.org:443"):
        _redirect("https://example.org/a", location)


def test_an_http_url_is_not_redirected_to_https() -> None:
    """Same scheme, host and port: an http resource stays on http (default port 80)."""
    with pytest.raises(urllib.error.HTTPError, match="is not allowed"):
        _redirect("http://example.org/a", "https://example.org/b")


def test_a_redirect_to_another_port_on_the_same_host_is_refused(
    redirect_to, tmp_path: Path
) -> None:
    redirect_to("http://127.0.0.1:1/real")
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 1, result.output
    assert "Redirection to url 'http://127.0.0.1:1/real' is not allowed" in result.stderr
    assert "only to 127.0.0.1:" in result.stderr
    assert "Connection refused" not in result.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == []


def test_an_https_url_is_not_redirected_to_http_on_the_same_explicit_port() -> None:
    """With the port checked, https to http was refused only because the
    default ports differ; on one explicit port only the scheme check refuses it."""
    with pytest.raises(urllib.error.HTTPError, match="is not allowed"):
        _redirect("https://example.org:8443/a", "http://example.org:8443/b")


@pytest.mark.parametrize(
    "location",
    [
        "https://user@example.org/b",
        "https://user:pw@example.org/b",
        "https://:@example.org/b",
        "https://evil.test@example.org/b",
    ],
)
def test_a_redirect_carrying_userinfo_is_refused(location: str) -> None:
    """A redirect to ``user@host`` on the same host and port was followed."""
    with pytest.raises(urllib.error.HTTPError, match="is not allowed"):
        _redirect("https://example.org/a", location)
