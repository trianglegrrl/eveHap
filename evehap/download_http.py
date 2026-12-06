"""The HTTP requests of ``evehap download``: a deadline over the whole of each.

urllib's timeout bounds each socket read only, so a server sending its response headers
one line at a time ran on for minutes past DOWNLOAD_DEADLINE (review-aa), which only the
body's reads checked. A ``Deadline`` shuts down the socket of every connection opened
under it once its time is up, so a read waiting on a slow server returns at once, and
says it ran out (``expired``) for the caller to report.
"""

import http.client
import socket
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from types import TracebackType
from typing import Any, FrozenSet, List, Optional, Type

#: The schemes a download may be redirected to (``redirect_schemes``)
HTTPS = "https"
HTTP = "http"


class Deadline:
    """A time, ``seconds`` from entering it, by which every connection opened under it
    (``opener``) is cut. A context manager: leaving it stops the clock."""

    def __init__(self, seconds: float) -> None:
        self.seconds = seconds
        self._ends = time.monotonic() + seconds
        self._lock = threading.Lock()
        self._connections: List[http.client.HTTPConnection] = []
        self._cut = False
        self._timer = threading.Timer(seconds, self._expire)
        self._timer.daemon = True

    def __enter__(self) -> "Deadline":
        self._timer.start()
        return self

    def __exit__(
        self,
        kind: Optional[Type[BaseException]],
        error: Optional[BaseException],
        trace: Optional[TracebackType],
    ) -> None:
        self._timer.cancel()

    @property
    def expired(self) -> bool:
        """Whether the time is up (a connection may have been cut)."""
        return self._cut or time.monotonic() > self._ends

    def connected(self, connection: http.client.HTTPConnection) -> None:
        """Keep ``connection``, just connected, to cut at the deadline: at once if the
        time is already up."""
        with self._lock:
            if not self._cut:
                self._connections = [*self._connections, connection]
                return
        _shut(connection)

    def _expire(self) -> None:
        with self._lock:
            self._cut = True
            connections = self._connections
        for connection in connections:
            _shut(connection)


def _shut(connection: http.client.HTTPConnection) -> None:
    """Shut down ``connection``'s socket, so a read waiting on it returns."""
    sock = connection.sock
    if sock is None:
        return
    try:
        sock.shutdown(socket.SHUT_RDWR)
    except OSError:  # closed already: nothing is waiting on it
        pass


def _tracked(deadline: Deadline, http_class: Any) -> Any:
    """``http_class`` (HTTPConnection or HTTPSConnection), telling ``deadline`` of each
    connection it makes."""

    class Tracked(http_class):  # type: ignore[misc, valid-type]
        def connect(self) -> None:
            super().connect()
            deadline.connected(self)

    return Tracked


class _DeadlineHTTPHandler(urllib.request.HTTPHandler):
    def __init__(self, deadline: Deadline) -> None:
        super().__init__()
        self._deadline = deadline

    def do_open(self, http_class: Any, req: Any, **kwargs: Any) -> Any:
        return super().do_open(_tracked(self._deadline, http_class), req, **kwargs)


class _DeadlineHTTPSHandler(urllib.request.HTTPSHandler):
    def __init__(self, deadline: Deadline) -> None:
        super().__init__()
        self._deadline = deadline

    def do_open(self, http_class: Any, req: Any, **kwargs: Any) -> Any:
        return super().do_open(_tracked(self._deadline, http_class), req, **kwargs)


class _SchemeRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Follows a redirect only to a URL of one of ``schemes`` (review-aa: urllib
    refuses ``file:`` but follows ``ftp:``)."""

    def __init__(self, schemes: FrozenSet[str]) -> None:
        super().__init__()
        self._schemes = schemes

    def redirect_request(
        self, req: Any, fp: Any, code: int, msg: str, headers: Any, newurl: str
    ) -> Optional[urllib.request.Request]:
        if urllib.parse.urlsplit(newurl).scheme.lower() not in self._schemes:
            raise urllib.error.HTTPError(
                newurl, code, f"{msg} - Redirection to url {newurl!r} is not allowed", headers, fp
            )
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def redirect_schemes(url: str) -> FrozenSet[str]:
    """The schemes a request for ``url`` may be redirected to: https, and http too if
    ``url`` is http."""
    scheme = urllib.parse.urlsplit(url).scheme.lower()
    return frozenset({HTTPS, HTTP}) if scheme == HTTP else frozenset({HTTPS})


def opener(deadline: Deadline, url: str) -> urllib.request.OpenerDirector:
    """An opener for ``url`` whose HTTP and HTTPS connections are cut at ``deadline``
    and whose redirects stay within ``redirect_schemes``."""
    return urllib.request.build_opener(
        _DeadlineHTTPHandler(deadline),
        _DeadlineHTTPSHandler(deadline),
        _SchemeRedirectHandler(redirect_schemes(url)),
    )
