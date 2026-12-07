"""The mitoLeaf tree is downloaded from one commit and checked against its sha256
(TASKS.md A9): the file the parser was written and measured against, not whatever the
site serves today."""

from __future__ import annotations

import hashlib
from pathlib import Path

from evehap import downloads
from tests.test_download_bodies import serve  # noqa: F401 (a fixture)
from tests.test_download_failures import JSON, _download

#: mitoLeaf commit 25b6076 (2026-08-19), the tree tests/fixtures/mitoleaf/README.md records
MITOLEAF_COMMIT = "25b60760d4a58e6f13172d4cf1b01c9750104d01"
MITOLEAF_SHA256 = "bc881cedd59d16cd0fadfe2ab31f33d4b140c6a69f6a075fefb0e442376b0452"


def test_the_tree_url_names_one_commit_and_its_sha256_is_recorded() -> None:
    info = downloads.DOWNLOAD_RESOURCES["mitoleaf-tree"]
    assert MITOLEAF_COMMIT in info["url"]
    assert info["sha256"] == MITOLEAF_SHA256


def test_a_tree_that_is_not_the_pinned_one_is_refused(
    serve, tmp_path: Path, monkeypatch  # noqa: F811
) -> None:
    serve({"mitoleaf_tree.json": (200, JSON, None)})
    info = downloads.DOWNLOAD_RESOURCES["mitoleaf-tree"]
    monkeypatch.setitem(info, "sha256", MITOLEAF_SHA256)  # the fixture serves it unpinned
    result = _download(tmp_path, "mitoleaf-tree")
    assert result.exit_code == 1, result.output
    assert "sha256" in result.stderr
    assert MITOLEAF_SHA256 in result.stderr
    assert not (tmp_path / "mitoleaf_tree.json").exists()


def test_the_pinned_tree_is_saved(serve, tmp_path: Path, monkeypatch) -> None:  # noqa: F811
    serve({"mitoleaf_tree.json": (200, JSON, None)})
    info = downloads.DOWNLOAD_RESOURCES["mitoleaf-tree"]
    monkeypatch.setitem(info, "sha256", hashlib.sha256(JSON).hexdigest())
    result = _download(tmp_path, "mitoleaf-tree")
    assert result.exit_code == 0, result.output
    assert (tmp_path / "mitoleaf_tree.json").read_bytes() == JSON
