"""DOWNLOAD_DEADLINE bounds connecting too, not only the reads after it: a
server that accepted and sent nothing held an https download 70 s with the deadline at
2 s, as the TLS handshake ran before the connection was cut at the deadline; one that
sent the handshake a byte at a time was not stopped at all. Local sockets only
(127.0.0.1)."""

from __future__ import annotations

import socket
import threading
import time
import urllib.error
from collections.abc import Callable, Iterator
from pathlib import Path

import pytest

from evehap import downloads
from evehap.download_http import Deadline, opener
from tests.test_download_failures import _download, _unpinned

#: The deadline the tests set, and how long a stopped download may take at most
DEADLINE = 1.0
STOPPED_WITHIN = 6.0
#: A TLS record header announcing a handshake record of 16 KiB, then its bytes, one at
#: a time, each well within DOWNLOAD_TIMEOUT: 80 s in all
TLS_RECORD_HEADER = b"\x16\x03\x03\x40\x00"
DRIP_GAP = 0.2
DRIP_BYTES = 400


def _silent(connection: socket.socket) -> None:
    """Accept and send nothing until the client hangs up."""
    while connection.recv(4096):
        pass


def _drip(connection: socket.socket) -> None:
    """Send a TLS handshake record one byte at a time."""
    connection.sendall(TLS_RECORD_HEADER)
    for _ in range(DRIP_BYTES):
        connection.sendall(b"\x00")
        time.sleep(DRIP_GAP)


def _serve(listener: socket.socket, answer: Callable[[socket.socket], None]) -> None:
    while True:
        try:
            connection, _ = listener.accept()
        except OSError:  # the test closed the listener
            return
        threading.Thread(target=_answer, args=(connection, answer), daemon=True).start()


def _answer(connection: socket.socket, answer: Callable[[socket.socket], None]) -> None:
    with connection:
        try:
            answer(connection)
        except OSError:  # the client hung up: what the test wants
            pass


@pytest.fixture
def stalling_server(monkeypatch: pytest.MonkeyPatch) -> Iterator[object]:
    listeners = []

    def start(answer: Callable[[socket.socket], None]) -> None:
        listener = socket.create_server(("127.0.0.1", 0))
        listeners.append(listener)
        threading.Thread(target=_serve, args=(listener, answer), daemon=True).start()
        info = downloads.DOWNLOAD_RESOURCES["mitoleaf-representatives"]
        url = f"https://127.0.0.1:{listener.getsockname()[1]}/mitoleaf_representatives.csv"
        monkeypatch.setattr(
            downloads,
            "DOWNLOAD_RESOURCES",
            {"mitoleaf-representatives": {**_unpinned(info), "url": url}},
        )
        monkeypatch.setattr(downloads, "DOWNLOAD_DEADLINE", DEADLINE)

    yield start
    for listener in listeners:
        listener.close()


@pytest.mark.parametrize("answer", [_silent, _drip], ids=["silent", "drip"])
def test_a_tls_handshake_past_the_deadline_stops_the_download(
    stalling_server, tmp_path: Path, answer: Callable[[socket.socket], None]
) -> None:
    stalling_server(answer)
    started = time.monotonic()
    result = _download(tmp_path, "mitoleaf-representatives")
    assert time.monotonic() - started < STOPPED_WITHIN
    assert result.exit_code == 1, result.output
    assert f"took longer than {DEADLINE:g} seconds" in result.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == []


@pytest.mark.parametrize("scheme", ["http", "https"])
def test_connecting_waits_no_longer_than_the_time_left(
    monkeypatch: pytest.MonkeyPatch, scheme: str
) -> None:
    """Connecting with the per-read timeout, not the time
    left, was not caught, as no local server is slow to accept. Connecting is stood in
    for, recording how long it was allowed to wait, then refused."""
    allowed: list[float] = []

    def connect(address: object, timeout: float, *args: object) -> socket.socket:
        allowed.append(timeout)
        raise ConnectionRefusedError("stood in for")

    monkeypatch.setattr(socket, "create_connection", connect)
    url = f"{scheme}://192.0.2.1/mitoleaf_representatives.csv"  # TEST-NET-1: never reached
    with Deadline(DEADLINE) as deadline:
        with pytest.raises(urllib.error.URLError):
            opener(deadline, url).open(url, timeout=downloads.DOWNLOAD_TIMEOUT)
    assert len(allowed) == 1
    assert 0 < allowed[0] <= DEADLINE
