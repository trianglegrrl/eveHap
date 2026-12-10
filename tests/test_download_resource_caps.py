"""Each resource ``evehap download`` fetches has its own size limit (one
limit of 1 GiB for all let a 500 MB FASTA through, and its format check took 1.76 GB of
memory). The limit is checked while the body streams in, and before reading when the
server announces a length; the refusal names the file and its limit. A local HTTP
server only (127.0.0.1)."""

from __future__ import annotations

import http.client
from pathlib import Path

import pytest

from evehap import downloads
from tests.test_download_bodies import serve  # noqa: F401  (a fixture)
from tests.test_download_failures import _download

MIB = 1024 * 1024
FILE = "mitoleaf_representatives.csv"

#: Each resource's limit: far above the real file, far below 1 GiB
LIMITS = {
    "mitoleaf-tree": 32 * MIB,
    "mitoleaf-motifs": 16 * MIB,
    "mitoleaf-representatives": 16 * MIB,
    "phylotree17-rcrs-tree": 4 * MIB,
    "phylotree17-rcrs-weights": 1 * MIB,
}


def test_each_resource_has_its_own_limit() -> None:
    assert {
        name: info["max_bytes"] for name, info in downloads.DOWNLOAD_RESOURCES.items()
    } == LIMITS


class _Endless:
    """A response with no Content-Length whose body never ends: it counts what is read."""

    headers = http.client.HTTPMessage()  # none, as http.client gives them

    def __init__(self) -> None:
        self.read = 0

    def read1(self, size: int) -> bytes:
        self.read += size
        return b">" + b"A" * (size - 1)

    def __enter__(self) -> _Endless:
        return self

    def __exit__(self, *args: object) -> None:
        pass


def _limit_to_one_mib(monkeypatch: pytest.MonkeyPatch) -> None:
    """The representatives CSV limited to 1 MiB, so the tests stream little."""
    info = downloads.DOWNLOAD_RESOURCES["mitoleaf-representatives"]
    monkeypatch.setitem(info, "max_bytes", MIB)


def test_a_body_past_its_limit_stops_streaming_and_names_the_limit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    endless = _Endless()
    _limit_to_one_mib(monkeypatch)
    monkeypatch.setattr(downloads, "_open_url", lambda *a, **k: endless)
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 1, result.output
    assert endless.read <= MIB + downloads.READ_CHUNK_BYTES
    assert f"more than the {MIB} bytes {FILE} can be (1 MiB)" in result.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == []


def test_a_body_announced_past_its_limit_is_refused_before_reading(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch  # noqa: F811
) -> None:
    serve({FILE: (200, b"haplogroup,accession\nH,X1\n", str(MIB + 1))})
    _limit_to_one_mib(monkeypatch)
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 1, result.output
    assert f"announced {MIB + 1} bytes, more than the {MIB} bytes {FILE} can be" in result.stderr


def test_a_body_at_its_limit_is_saved(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch  # noqa: F811
) -> None:
    body = b"h,a\n" + b"A" * (MIB - 5) + b"\n"
    serve({FILE: (200, body, None)})
    _limit_to_one_mib(monkeypatch)
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 0, result.output
    assert (tmp_path / FILE).read_bytes() == body
