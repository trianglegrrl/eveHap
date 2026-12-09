"""Every resource ``evehap download`` fetches comes from an immutable URL, with the sha256
and size of the file there recorded (TASKS.md E2); a body that is not that file is refused
and nothing is kept. A local HTTP server only (127.0.0.1)."""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

import pytest

from evehap import downloads
from tests.test_download_bodies import serve  # noqa: F401 (a fixture)
from tests.test_download_failures import CSV, FASTA, _download

#: A file at one commit of a GitHub repository (a 40-hex commit, not a branch)
GITHUB_COMMIT_URL = r"https://raw\.githubusercontent\.com/[^/]+/[^/]+/[0-9a-f]{40}/.+"
#: A Wayback Machine capture as it was archived (``id_``, a 14-digit timestamp)
WAYBACK_CAPTURE_URL = r"https://web\.archive\.org/web/[0-9]{14}id_/.+"

#: What each resource is pinned to: the sha256 and size of the file at its URL, read from
#: a download of each on 2026-12-09
PINNED = {
    "rsrs": ("56402d7344cc3986cb415edcbca86f9f44e5824939e1b49a3fb4a2140cc8f1eb", 17128),
    "rcrs": ("56272590b334e9ae7ff46c5f5501568fdfba302c4f989d5e845da091aa2d01d5", 17128),
    "mitoleaf-tree": (
        "bc881cedd59d16cd0fadfe2ab31f33d4b140c6a69f6a075fefb0e442376b0452",
        16030855,
    ),
    "mitoleaf-motifs": (
        "9796a4832f5185b08da7a33438956c63136437f95b97e0362a20aeca028ffa6a",
        1605285,
    ),
    "mitoleaf-representatives": (
        "fecf024d2e41a57266d8c734dcbe0b5b1cc80032615cb333ae44073eff66307f",
        830331,
    ),
}


def test_every_resource_is_pinned() -> None:
    assert sorted(downloads.DOWNLOAD_RESOURCES) == sorted(PINNED)


@pytest.mark.parametrize("name", sorted(PINNED))
def test_a_resource_s_url_is_immutable(name: str) -> None:
    url = downloads.DOWNLOAD_RESOURCES[name]["url"]
    assert re.fullmatch(f"{GITHUB_COMMIT_URL}|{WAYBACK_CAPTURE_URL}", url), url


@pytest.mark.parametrize("name", sorted(PINNED))
def test_a_resource_s_sha256_and_size_are_recorded(name: str) -> None:
    info = downloads.DOWNLOAD_RESOURCES[name]
    assert (info["sha256"], info["size"]) == PINNED[name]


@pytest.mark.parametrize("name", sorted(PINNED))
def test_a_resource_s_pinned_size_is_within_its_limit(name: str) -> None:
    info = downloads.DOWNLOAD_RESOURCES[name]
    assert info["size"] <= info["max_bytes"]


def test_the_mitoleaf_files_come_from_one_commit() -> None:
    commits = {
        re.sub(r".*/mitoLeaf/([0-9a-f]{40})/.*", r"\1", info["url"])
        for name, info in downloads.DOWNLOAD_RESOURCES.items()
        if name.startswith("mitoleaf-")
    }
    assert commits == {downloads.MITOLEAF_COMMIT}


def _pin(monkeypatch: pytest.MonkeyPatch, name: str, body: bytes, size: int) -> None:
    info = downloads.DOWNLOAD_RESOURCES[name]
    monkeypatch.setitem(info, "sha256", hashlib.sha256(body).hexdigest())
    monkeypatch.setitem(info, "size", size)


def test_a_file_that_is_not_the_pinned_one_is_refused(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch  # noqa: F811
) -> None:
    serve({"rCRS.fasta": (200, FASTA, None)})
    pinned = b">rCRS\nGATCACAGGTCT\n"
    _pin(monkeypatch, "rcrs", pinned, len(pinned))
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 1, result.output
    assert not (tmp_path / "rCRS.fasta").exists()
    assert not list(tmp_path.iterdir())


def test_the_refusal_names_the_resource_and_both_sha256s_and_says_what_to_do(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch  # noqa: F811
) -> None:
    serve({"rCRS.fasta": (200, FASTA, None)})
    pinned = b">rCRS\nGATCACAGGTCT\n"
    _pin(monkeypatch, "rcrs", pinned, len(pinned))
    result = _download(tmp_path, "rcrs")
    expected = hashlib.sha256(pinned).hexdigest()
    found = hashlib.sha256(FASTA).hexdigest()
    assert (
        f"✗ Failed: rcrs is not the file eveHap is pinned to: sha256 {found} "
        f"({len(FASTA)} bytes), expected {expected} ({len(pinned)} bytes); nothing was saved"
    ) in result.stderr
    assert "Try again later" in result.stderr
    assert downloads.ISSUES_URL in result.stderr


def test_a_file_of_the_pinned_sha256_but_another_size_is_refused(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch  # noqa: F811
) -> None:
    serve({"mitoleaf_representatives.csv": (200, CSV, None)})
    _pin(monkeypatch, "mitoleaf-representatives", CSV, len(CSV) + 1)
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 1, result.output
    assert f"({len(CSV) + 1} bytes)" in result.stderr
    assert not (tmp_path / "mitoleaf_representatives.csv").exists()


def test_the_pinned_file_is_saved(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch  # noqa: F811
) -> None:
    serve({"rCRS.fasta": (200, FASTA, None)})
    _pin(monkeypatch, "rcrs", FASTA, len(FASTA))
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 0, result.output
    assert (tmp_path / "rCRS.fasta").read_bytes() == FASTA


def test_an_existing_file_that_is_not_the_pinned_one_is_fetched_again(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch  # noqa: F811
) -> None:
    """An rCRS an older eveHap downloaded unpinned is not kept as if it were pinned."""
    serve({"rCRS.fasta": (200, FASTA, None)})
    _pin(monkeypatch, "rcrs", FASTA, len(FASTA))
    (tmp_path / "rCRS.fasta").write_bytes(b">old\nACGT\n")
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 0, result.output
    assert (tmp_path / "rCRS.fasta").read_bytes() == FASTA
