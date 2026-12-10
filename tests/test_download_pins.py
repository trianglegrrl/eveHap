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
from tests.test_download_failures import CSV, _download

#: A file at one commit of a GitHub repository (a 40-hex commit, not a branch)
GITHUB_COMMIT_URL = r"https://raw\.githubusercontent\.com/[^/]+/[^/]+/[0-9a-f]{40}/.+"

#: What each resource is pinned to: the sha256 and size of the file at its URL, read from
#: a download of each on 2026-12-09
PINNED = {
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
    # genepi/phylotree-rcrs-17 at its 17.3 release (TASKS.md E6), read from a download on
    # 2026-12-10
    "phylotree17-rcrs-tree": (
        "5490d3756503654001d07ed3a733bcfa8ee9ee225c50cd07c8c4260d239d85b1",
        1949319,
    ),
    "phylotree17-rcrs-weights": (
        "d0962699365c7fe6f0b41f7c1793513fa950597c971c859beeb7dc0e3f8ab92a",
        130364,
    ),
}


def test_every_resource_is_pinned() -> None:
    assert sorted(downloads.DOWNLOAD_RESOURCES) == sorted(PINNED)


@pytest.mark.parametrize("name", sorted(PINNED))
def test_a_resource_s_url_is_immutable(name: str) -> None:
    url = downloads.DOWNLOAD_RESOURCES[name]["url"]
    assert re.fullmatch(GITHUB_COMMIT_URL, url), url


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
    serve({"mitoleaf_representatives.csv": (200, CSV, None)})
    pinned = b"haplogroup,accession\nH,X2\n"
    _pin(monkeypatch, "mitoleaf-representatives", pinned, len(pinned))
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 1, result.output
    assert not (tmp_path / "mitoleaf_representatives.csv").exists()
    assert not list(tmp_path.iterdir())


def test_the_refusal_names_the_resource_and_both_sha256s_and_says_what_to_do(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch  # noqa: F811
) -> None:
    serve({"mitoleaf_representatives.csv": (200, CSV, None)})
    pinned = b"haplogroup,accession\nH,X2\n"
    _pin(monkeypatch, "mitoleaf-representatives", pinned, len(pinned))
    result = _download(tmp_path, "mitoleaf-representatives")
    expected = hashlib.sha256(pinned).hexdigest()
    found = hashlib.sha256(CSV).hexdigest()
    assert (
        f"✗ Failed: mitoleaf-representatives is not the file eveHap is pinned to: sha256 {found} "
        f"({len(CSV)} bytes), expected {expected} ({len(pinned)} bytes); nothing was saved"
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
    serve({"mitoleaf_representatives.csv": (200, CSV, None)})
    _pin(monkeypatch, "mitoleaf-representatives", CSV, len(CSV))
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 0, result.output
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == CSV


def test_an_existing_file_that_is_not_the_pinned_one_is_fetched_again(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch  # noqa: F811
) -> None:
    """A file an older eveHap downloaded unpinned is not kept as if it were pinned."""
    serve({"mitoleaf_representatives.csv": (200, CSV, None)})
    _pin(monkeypatch, "mitoleaf-representatives", CSV, len(CSV))
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(b"haplogroup,accession\nold,X4\n")
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 0, result.output
    assert (tmp_path / "mitoleaf_representatives.csv").read_bytes() == CSV


def test_a_failed_refetch_says_the_file_kept_is_not_the_pinned_one(
    serve, tmp_path: Path, monkeypatch: pytest.MonkeyPatch  # noqa: F811
) -> None:
    serve({"mitoleaf_representatives.csv": (404, b"", None)})
    _pin(monkeypatch, "mitoleaf-representatives", CSV, len(CSV))
    (tmp_path / "mitoleaf_representatives.csv").write_bytes(b"haplogroup,accession\nold,X4\n")
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 1, result.output
    assert (
        "Failed: mitoleaf-representatives (its file was kept, but is not the pinned one)"
        in result.stderr
    )


def test_the_build_17_rcrs_files_come_from_one_release_commit() -> None:
    commits = {
        re.sub(r".*/phylotree-rcrs-17/([0-9a-f]{40})/.*", r"\1", info["url"])
        for name, info in downloads.DOWNLOAD_RESOURCES.items()
        if name.startswith("phylotree17-rcrs-")
    }
    assert commits == {downloads.PHYLOTREE17_RCRS_COMMIT}
