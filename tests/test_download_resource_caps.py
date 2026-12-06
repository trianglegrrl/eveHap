"""Each resource ``evehap download`` fetches has its own size limit (review-aa: one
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

#: Each resource's limit, as the review asked: far above the real file, far below 1 GiB
LIMITS = {
    "rsrs": 1 * MIB,
    "rcrs": 1 * MIB,
    "mitoleaf-tree": 64 * MIB,
    "mitoleaf-motifs": 16 * MIB,
    "mitoleaf-representatives": 16 * MIB,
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


def test_a_fasta_past_its_limit_stops_streaming_and_names_the_limit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    endless = _Endless()
    monkeypatch.setattr(downloads, "_get_remote_metadata", lambda *a: {})
    monkeypatch.setattr(downloads, "_open_url", lambda *a, **k: endless)
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 1, result.output
    assert endless.read <= MIB + downloads.READ_CHUNK_BYTES
    assert f"more than the {MIB} bytes rCRS.fasta can be (1 MiB)" in result.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == []


def test_a_fasta_announced_past_its_limit_is_refused_before_reading(
    serve, tmp_path: Path  # noqa: F811
) -> None:
    serve({"rCRS.fasta": (200, b">rCRS\nACGT\n", str(MIB + 1))})
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 1, result.output
    assert f"announced {MIB + 1} bytes, more than the {MIB} bytes rCRS.fasta can be" in (
        result.stderr
    )


def test_a_fasta_at_its_limit_is_saved(serve, tmp_path: Path) -> None:  # noqa: F811
    body = b">big\n" + b"A" * (MIB - 6) + b"\n"
    serve({"rCRS.fasta": (200, body, None)})
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 0, result.output
    assert (tmp_path / "rCRS.fasta").read_bytes() == body
