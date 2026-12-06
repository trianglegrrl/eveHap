"""The HTTP requests of ``evehap download``: a deadline over the whole of each.

urllib's timeout bounds each socket read only, so a server sending its response headers
one line at a time ran on for minutes past DOWNLOAD_DEADLINE (review-aa), which only the
body's reads checked. A ``Deadline`` shuts down the socket of every connection opened
under it once its time is up, so a read waiting on a slow server returns at once, and
says it ran out (``expired``) for the caller to report.

Connecting is under the deadline too (review-cc: a TLS handshake ran before the connection
was kept, so a server that accepted and sent nothing held a download 70 s with the deadline
at 2 s): the TCP connect waits at most the time left, and the socket is kept the moment it
is made, before the handshake. A name lookup (DNS) is not bounded: ``getaddrinfo`` cannot
be interrupted, and only a thread left running could wait on it.
"""

import socket
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from types import TracebackType
from typing import Any, Callable, List, Optional, Tuple, Type

#: The port of a URL that names none, by scheme (``origin``)
DEFAULT_PORTS = {"http": 80, "https": 443}


class Deadline:
    """A time, ``seconds`` from entering it, by which every connection opened under it
    (``opener``) is cut. A context manager: leaving it stops the clock."""

    def __init__(self, seconds: float) -> None:
        self.seconds = seconds
        self._ends = time.monotonic() + seconds
        self._lock = threading.Lock()
        self._sockets: List[socket.socket] = []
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
        with self._lock:
            kept, self._sockets = self._sockets, []
        for kept_socket in kept:
            kept_socket.close()

    @property
    def expired(self) -> bool:
        """Whether the time is up (a connection may have been cut)."""
        return self._cut or time.monotonic() > self._ends

    def remaining(self) -> float:
        """The seconds left, 0 once the time is up."""
        return 0.0 if self._cut else max(0.0, self._ends - time.monotonic())

    def connected(self, sock: socket.socket) -> None:
        """Keep ``sock``, just connected, to cut at the deadline: at once if the time is
        already up. A copy is kept (``dup``): a TLS socket takes over the descriptor of
        the one it wraps, and shutting down either copy cuts the connection."""
        kept = sock.dup()
        with self._lock:
            if not self._cut:
                self._sockets = [*self._sockets, kept]
                return
        _shut(kept)
        kept.close()

    def _expire(self) -> None:
        with self._lock:
            self._cut = True
            kept = self._sockets
        for kept_socket in kept:
            _shut(kept_socket)


def _shut(sock: socket.socket) -> None:
    """Shut down ``sock``, so a read or handshake waiting on it returns."""
    try:
        sock.shutdown(socket.SHUT_RDWR)
    except OSError:  # closed already: nothing is waiting on it
        pass


def _bounded(deadline: Deadline, timeout: Any) -> float:
    """``timeout`` (a number, or urllib's default object) cut to the time left; raise
    TimeoutError if there is none."""
    left = deadline.remaining()
    if left <= 0:
        raise TimeoutError(f"the download took longer than {deadline.seconds:g} seconds")
    return min(timeout, left) if isinstance(timeout, (int, float)) else left


def _connector(deadline: Deadline, create: Callable[..., socket.socket]) -> Any:
    """``create`` (``socket.create_connection``), waiting at most the time left and
    telling ``deadline`` of each socket it makes, before any TLS handshake on it."""

    def create_connection(address: Any, timeout: Any = None, *args: Any) -> socket.socket:
        sock = create(address, _bounded(deadline, timeout), *args)
        try:
            deadline.connected(sock)
        except OSError:
            sock.close()
            raise
        return sock

    return create_connection


def _tracked(deadline: Deadline, http_class: Any) -> Any:
    """``http_class`` (HTTPConnection or HTTPSConnection), connecting within ``deadline``
    and telling it of each connection it makes."""

    class Tracked(http_class):  # type: ignore[misc, valid-type]
        _create_connection: Callable[..., socket.socket]

        def __init__(self, *args: Any, **kwargs: Any) -> None:
            super().__init__(*args, **kwargs)
            self._create_connection = _connector(deadline, self._create_connection)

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


def origin(url: str) -> Tuple[str, Optional[str], Optional[int]]:
    """(scheme, host, port) of ``url``: lower case, the port its scheme's default if not
    written; None for a port that cannot be read (out of range, not a number)."""
    parts = urllib.parse.urlsplit(url)
    scheme = parts.scheme.lower()
    try:
        port = parts.port
    except ValueError:
        return scheme, parts.hostname, None
    return scheme, parts.hostname, port if port is not None else DEFAULT_PORTS.get(scheme)


class _SameOriginRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Follows a redirect only to the resource's own scheme, host and port, with no
    user name or password in it (review-aa: urllib refuses ``file:`` but follows
    ``ftp:``; review-cc: any host was followed; review-ee: any port on the host was;
    review-ff: ``user@host`` was). The real resources are not redirected at all."""

    def __init__(self, url: str) -> None:
        super().__init__()
        self._scheme, self._host, self._port = origin(url)

    def redirect_request(
        self, req: Any, fp: Any, code: int, msg: str, headers: Any, newurl: str
    ) -> Optional[urllib.request.Request]:
        scheme, host, port = origin(newurl)
        refused = f"{msg} - Redirection to url {newurl!r} is not allowed"
        if scheme != self._scheme or "@" in urllib.parse.urlsplit(newurl).netloc:
            # another scheme, or user names or passwords (review-ff): not the resource
            raise urllib.error.HTTPError(newurl, code, refused, headers, fp)
        if (host, port) != (self._host, self._port):
            reason = f"{refused}: a download is redirected only to {self._host}:{self._port}"
            raise urllib.error.HTTPError(newurl, code, reason, headers, fp)
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def opener(deadline: Deadline, url: str) -> urllib.request.OpenerDirector:
    """An opener for ``url`` whose HTTP and HTTPS connections are cut at ``deadline``
    and whose redirects stay on ``url``'s scheme, host and port."""
    return urllib.request.build_opener(
        _DeadlineHTTPHandler(deadline),
        _DeadlineHTTPSHandler(deadline),
        _SameOriginRedirectHandler(url),
    )
