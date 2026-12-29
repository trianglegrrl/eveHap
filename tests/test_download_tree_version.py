"""``evehap download --tree-version``: the mitoLeaf tree at a named or the latest commit
(TASKS.md H11). The pinned tree stays the default. Another version is saved under its own
name with a manifest, said to be unverified, and never called the pinned one.

A local HTTP server stands in for GitHub (127.0.0.1); the tree is the 56-node public
mitoLeaf fragment.
"""

from __future__ import annotations

import hashlib
import http.server
import json
import threading
from collections.abc import Iterator
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap import downloads, tree_fetch
from evehap.cli import main
from tests.test_download_failures import JSON, POLL
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta

FRAGMENT = Path(__file__).resolve().parent / "fixtures" / "mitoleaf" / "tree-fragment.json"
TREE = FRAGMENT.read_bytes()
TREE_SHA256 = hashlib.sha256(TREE).hexdigest()
COMMIT = "0a1b2c3d4e5f60718293a4b5c6d7e8f901234567"
SAVED_NAME = "mitoleaf_tree.0a1b2c3d4e5f.json"


class Upstream:
    """What the stand-in for GitHub answers: ``replies`` by path (status, body), and the
    paths asked for."""

    def __init__(self) -> None:
        self.replies: dict[str, tuple[int, bytes]] = {}
        self.asked: list[str] = []


@pytest.fixture
def upstream(monkeypatch: pytest.MonkeyPatch) -> Iterator[Upstream]:
    state = Upstream()

    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def do_GET(self) -> None:
            state.asked.append(self.path)
            status, body = state.replies.get(self.path, (404, b"Not Found"))
            self.send_response(status)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *args: object) -> None:
            pass

    server = http.server.HTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, args=(POLL,), daemon=True).start()
    base = f"http://127.0.0.1:{server.server_port}"
    monkeypatch.setattr(tree_fetch, "ALLOWED_SCHEMES", ("https", "http"))
    monkeypatch.setattr(tree_fetch, "MITOLEAF_COMMITS_API", f"{base}/commits")
    monkeypatch.setattr(tree_fetch, "MITOLEAF_TREE_AT", base + "/raw/{commit}/tree.json")
    state.replies[f"/raw/{COMMIT}/tree.json"] = (200, TREE)
    state.replies["/commits/HEAD"] = (200, COMMIT.encode())
    state.replies["/commits/0a1b2c3"] = (200, COMMIT.encode() + b"\n")
    yield state
    server.shutdown()
    server.server_close()


def _download(outdir: Path, *args: str) -> Result:
    return CliRunner().invoke(main, ["download", "--outdir", str(outdir), *args])


def test_a_full_commit_is_fetched_without_asking_the_api(upstream, tmp_path: Path) -> None:
    result = _download(tmp_path, "--tree-version", COMMIT)
    assert result.exit_code == 0, result.output
    assert upstream.asked == [f"/raw/{COMMIT}/tree.json"]


def test_the_tree_is_saved_under_a_name_holding_its_commit(upstream, tmp_path: Path) -> None:
    _download(tmp_path, "--tree-version", COMMIT)
    assert (tmp_path / SAVED_NAME).read_bytes() == TREE


def test_another_version_is_never_saved_as_the_pinned_file(upstream, tmp_path: Path) -> None:
    _download(tmp_path, "--tree-version", COMMIT)
    assert not (tmp_path / "mitoleaf_tree.json").exists()


def test_latest_is_resolved_to_a_commit(upstream, tmp_path: Path) -> None:
    result = _download(tmp_path, "--tree-version", "latest")
    assert result.exit_code == 0, result.output
    assert upstream.asked[0] == "/commits/HEAD"
    assert f"commit {COMMIT}" in result.stdout


def test_a_short_commit_is_resolved_to_the_full_one(upstream, tmp_path: Path) -> None:
    result = _download(tmp_path, "--tree-version", "0A1B2C3")
    assert result.exit_code == 0, result.output
    assert (tmp_path / SAVED_NAME).exists()


def test_stderr_says_the_version_is_not_verified_and_can_move_calls(
    upstream, tmp_path: Path
) -> None:
    result = _download(tmp_path, "--tree-version", COMMIT)
    assert "Not verified" in result.stderr
    assert "calls can differ" in result.stderr


def test_the_sha256_of_what_was_fetched_is_printed(upstream, tmp_path: Path) -> None:
    result = _download(tmp_path, "--tree-version", COMMIT)
    assert f"sha256 {TREE_SHA256}" in result.stdout


def test_a_manifest_beside_the_file_records_commit_and_sha256(upstream, tmp_path: Path) -> None:
    _download(tmp_path, "--tree-version", "latest")
    manifest = json.loads((tmp_path / f"{SAVED_NAME}.manifest.json").read_text())
    assert manifest["commit"] == COMMIT
    assert manifest["sha256"] == TREE_SHA256
    assert manifest["requested"] == "latest"
    assert manifest["verified"] == "none"
    assert manifest["source"] == "mitoleaf"


def test_only_the_tree_and_its_manifest_are_written(upstream, tmp_path: Path) -> None:
    _download(tmp_path, "--tree-version", COMMIT)
    assert sorted(p.name for p in tmp_path.iterdir()) == [SAVED_NAME, f"{SAVED_NAME}.manifest.json"]


def test_a_version_evehap_cannot_read_is_refused_and_nothing_saved(
    upstream, tmp_path: Path
) -> None:
    upstream.replies[f"/raw/{COMMIT}/tree.json"] = (200, JSON)  # a node with no poly
    result = _download(tmp_path, "--tree-version", COMMIT)
    assert result.exit_code == 1, result.output
    assert "cannot read it as a mitoLeaf tree" in result.stderr
    assert list(tmp_path.iterdir()) == []


def test_an_unknown_commit_exits_1(upstream, tmp_path: Path) -> None:
    result = _download(tmp_path, "--tree-version", "deadbeef")
    assert result.exit_code == 1, result.output
    assert "HTTP 404" in result.stderr


def test_an_api_reply_that_is_not_a_commit_is_refused(upstream, tmp_path: Path) -> None:
    upstream.replies["/commits/HEAD"] = (200, b"../../etc/passwd")
    result = _download(tmp_path, "--tree-version", "latest")
    assert result.exit_code == 1, result.output
    assert "did not answer with a commit" in result.stderr
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("value", ["v1", "abc", "main", "0a1b2c3/..", ""])
def test_a_version_that_is_not_a_commit_is_a_usage_error(tmp_path: Path, value: str) -> None:
    result = _download(tmp_path, "--tree-version", value)
    assert result.exit_code == 2, result.output
    assert "--tree-version" in result.output


@pytest.mark.parametrize("other", [("--resource", "mitoleaf-tree"), ("--check-updates",)])
def test_another_version_with_a_resource_choice_is_a_usage_error(
    tmp_path: Path, other: tuple[str, ...]
) -> None:
    result = _download(tmp_path, "--tree-version", COMMIT, *other)
    assert result.exit_code == 2, result.output
    assert other[0] in result.output


def test_the_pinned_commit_by_name_is_checked_as_the_pinned_file(
    upstream, tmp_path: Path, monkeypatch
) -> None:
    pinned = downloads.MITOLEAF_COMMIT
    info = {
        **downloads.DOWNLOAD_RESOURCES["mitoleaf-tree"],
        "url": tree_fetch.MITOLEAF_TREE_AT.format(commit=COMMIT),
    }
    monkeypatch.setattr(downloads, "DOWNLOAD_RESOURCES", {"mitoleaf-tree": info})
    result = _download(tmp_path, "--tree-version", pinned)
    assert result.exit_code == 1, result.output  # the fragment is not the pinned file
    assert "not the file eveHap is pinned to" in result.stderr


def test_pinned_is_the_default_and_goes_the_pinned_route(upstream, tmp_path: Path) -> None:
    result = _download(tmp_path, "--tree-version", "pinned", "--list")
    assert result.exit_code == 2, result.output  # --list reads no other choice


def test_a_tree_already_there_is_kept(upstream, tmp_path: Path) -> None:
    _download(tmp_path, "--tree-version", COMMIT)
    upstream.asked.clear()
    result = _download(tmp_path, "--tree-version", COMMIT)
    assert result.exit_code == 0, result.output
    assert upstream.asked == []
    assert "Already exists" in result.stdout


def test_a_tree_changed_since_its_download_is_fetched_again(upstream, tmp_path: Path) -> None:
    _download(tmp_path, "--tree-version", COMMIT)
    (tmp_path / SAVED_NAME).write_bytes(JSON)
    _download(tmp_path, "--tree-version", COMMIT)
    assert (tmp_path / SAVED_NAME).read_bytes() == TREE


def test_force_fetches_again(upstream, tmp_path: Path) -> None:
    _download(tmp_path, "--tree-version", COMMIT)
    upstream.asked.clear()
    _download(tmp_path, "--tree-version", COMMIT, "--force")
    assert upstream.asked == [f"/raw/{COMMIT}/tree.json"]


def test_list_says_which_commit_a_downloaded_tree_is(upstream, tmp_path: Path) -> None:
    _download(tmp_path, "--tree-version", COMMIT)
    result = _download(tmp_path, "--list")
    assert f"mitoLeaf commit {COMMIT}, not the pinned tree" in result.output


def _classify(tmp_path: Path, monkeypatch, *args: str) -> Result:
    monkeypatch.setenv("EVEHAP_DATA_DIR", str(tmp_path))
    fasta = write_fasta(tmp_path / "hv.fasta", [("s", haplotype("rcrs", "HV").sequence())])
    return CliRunner().invoke(
        main, ["classify", str(fasta), "--output-format", "json", "--tree", SAVED_NAME, *args]
    )


def test_a_row_names_the_versioned_file_and_its_own_sha256(
    upstream, tmp_path: Path, monkeypatch
) -> None:
    _download(tmp_path, "--tree-version", COMMIT)
    row = json.loads(_classify(tmp_path, monkeypatch).stdout)[0]
    assert row["tree"] == str(tmp_path / SAVED_NAME)
    assert row["provenance"]["tree_sha256"] == TREE_SHA256
    assert row["provenance"]["tree_sha256"] != downloads.MITOLEAF_TREE_SHA256


def test_classify_says_which_commit_it_read(upstream, tmp_path: Path, monkeypatch) -> None:
    _download(tmp_path, "--tree-version", COMMIT)
    result = _classify(tmp_path, monkeypatch)
    assert f"mitoLeaf commit {COMMIT}, not the pinned tree" in result.stderr


def test_classify_warns_under_quiet_of_a_tree_changed_since_download(
    upstream, tmp_path: Path, monkeypatch
) -> None:
    _download(tmp_path, "--tree-version", COMMIT)
    (tmp_path / SAVED_NAME).write_bytes(TREE + b"\n")
    result = _classify(tmp_path, monkeypatch, "-q")
    assert "changed since it was downloaded" in result.stderr
