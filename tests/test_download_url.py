"""``evehap download --url``: a tree file from a URL the user gives (TASKS.md H11).

https only, redirects only to https, a size limit, a name that never comes from the
server, an optional ``--sha256``, a manifest beside the file, and a zip archive read for
its one tree. A local HTTP server only (127.0.0.1): the tests allow ``http`` for it, and
one checks that the program itself does not. Every tree is hand-written.
"""

from __future__ import annotations

import hashlib
import http.server
import io
import json
import threading
import zipfile
from collections.abc import Iterator
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap import tree_fetch
from evehap.cli import main
from tests.test_download_failures import HTML, POLL

XML = (
    b'<?xml version="1.0"?>\n<phylotree><haplogroup name="A"><details><poly>73G</poly>'
    b"</details></haplogroup></phylotree>\n"
)
XML_SHA256 = hashlib.sha256(XML).hexdigest()
LEAF = Path(__file__).resolve().parent / "fixtures" / "mitoleaf" / "tree-fragment.json"


def _zip(members: dict[str, bytes]) -> bytes:
    body = io.BytesIO()
    with zipfile.ZipFile(body, "w", zipfile.ZIP_DEFLATED) as archive:
        for name, content in members.items():
            archive.writestr(name, content)
    return body.getvalue()


class Site:
    """What the server answers by path: (status, body, Location or None)."""

    def __init__(self, base: str) -> None:
        self.base = base
        self.replies: dict[str, tuple[int, bytes, str | None]] = {}
        self.asked: list[str] = []

    def url(self, path: str) -> str:
        return f"{self.base}/{path}"


@pytest.fixture
def site(monkeypatch: pytest.MonkeyPatch) -> Iterator[Site]:
    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def do_GET(self) -> None:
            state.asked.append(self.path)
            path = self.path.lstrip("/").partition("?")[0]
            status, body, location = state.replies.get(path, (404, b"", None))
            self.send_response(status)
            if location is not None:
                self.send_header("Location", location)
            self.send_header("Content-Disposition", 'attachment; filename="../evil.xml"')
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *args: object) -> None:
            pass

    server = http.server.HTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, args=(POLL,), daemon=True).start()
    state = Site(f"http://127.0.0.1:{server.server_port}")
    state.replies["tree.xml"] = (200, XML, None)
    monkeypatch.setattr(tree_fetch, "ALLOWED_SCHEMES", ("https", "http"))
    yield state
    server.shutdown()
    server.server_close()


def _download(outdir: Path, *args: str) -> Result:
    return CliRunner().invoke(main, ["download", "--outdir", str(outdir), *args])


def test_a_tree_is_saved_under_the_url_s_file_name(site: Site, tmp_path: Path) -> None:
    result = _download(tmp_path, "--url", site.url("tree.xml"))
    assert result.exit_code == 0, result.output
    assert (tmp_path / "tree.xml").read_bytes() == XML


def test_the_name_never_comes_from_a_response_header(site: Site, tmp_path: Path) -> None:
    _download(tmp_path, "--url", site.url("tree.xml"))
    assert sorted(p.name for p in tmp_path.iterdir()) == ["tree.xml", "tree.xml.manifest.json"]


def test_name_gives_the_file_name(site: Site, tmp_path: Path) -> None:
    _download(tmp_path, "--url", site.url("tree.xml"), "--name", "mine.xml")
    assert (tmp_path / "mine.xml").read_bytes() == XML


def test_characters_of_the_url_that_are_not_safe_become_underscores(
    site: Site, tmp_path: Path
) -> None:
    site.replies["my%20tree%3B.xml"] = (200, XML, None)
    _download(tmp_path, "--url", site.url("my%20tree%3B.xml"))
    assert (tmp_path / "my_tree_.xml").exists()


@pytest.mark.parametrize(
    "name", ["../up.xml", "a/b.xml", ".hidden.xml", "tree.txt", "mitoleaf_tree.json", "-x.xml"]
)
def test_a_name_that_is_not_a_safe_tree_file_name_is_a_usage_error(
    site: Site, tmp_path: Path, name: str
) -> None:
    result = _download(tmp_path, "--url", site.url("tree.xml"), "--name", name)
    assert result.exit_code == 2, result.output
    assert site.asked == []


def test_a_url_without_a_usable_file_name_asks_for_name(site: Site, tmp_path: Path) -> None:
    result = _download(tmp_path, "--url", site.url("download"))
    assert result.exit_code == 2, result.output
    assert "--name" in result.output


def test_http_is_refused_by_the_program_itself(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(tree_fetch, "ALLOWED_SCHEMES", ("https",))
    result = _download(tmp_path, "--url", "http://example.org/tree.xml")
    assert result.exit_code == 2, result.output
    assert "https" in result.output


@pytest.mark.parametrize(
    "url", ["file:///etc/passwd", "ftp://example.org/tree.xml", "https://u:p@example.org/t.xml"]
)
def test_a_url_of_another_scheme_or_with_a_password_is_refused(tmp_path: Path, url: str) -> None:
    result = _download(tmp_path, "--url", url)
    assert result.exit_code == 2, result.output


def test_a_redirect_to_an_allowed_scheme_on_another_path_is_followed(
    site: Site, tmp_path: Path
) -> None:
    site.replies["moved.xml"] = (302, b"", site.url("tree.xml"))
    result = _download(tmp_path, "--url", site.url("moved.xml"))
    assert result.exit_code == 0, result.output
    assert (tmp_path / "moved.xml").read_bytes() == XML


@pytest.mark.parametrize("location", ["ftp://127.0.0.1/tree.xml", "file:///etc/passwd"])
def test_a_redirect_to_another_scheme_is_refused(site: Site, tmp_path: Path, location: str) -> None:
    site.replies["moved.xml"] = (302, b"", location)
    result = _download(tmp_path, "--url", site.url("moved.xml"))
    assert result.exit_code == 1, result.output
    assert list(tmp_path.iterdir()) == []


def test_a_redirect_to_http_is_refused_when_only_https_is_allowed(
    site: Site, tmp_path: Path, monkeypatch
) -> None:
    from evehap.download_http import Deadline, scheme_opener

    site.replies["moved.xml"] = (302, b"", site.url("tree.xml"))
    with Deadline(5) as deadline, pytest.raises(OSError, match="only to https"):
        opener = scheme_opener(deadline, ("https",))
        opener.open(site.url("moved.xml"), timeout=5)


def test_a_matching_sha256_is_recorded_as_checked(site: Site, tmp_path: Path) -> None:
    result = _download(tmp_path, "--url", site.url("tree.xml"), "--sha256", XML_SHA256.upper())
    assert result.exit_code == 0, result.output
    manifest = json.loads((tmp_path / "tree.xml.manifest.json").read_text())
    assert manifest["verified"] == "sha256"
    assert "Not verified" not in result.stderr


def test_another_sha256_saves_nothing_and_names_both(site: Site, tmp_path: Path) -> None:
    wrong = "0" * 64
    result = _download(tmp_path, "--url", site.url("tree.xml"), "--sha256", wrong)
    assert result.exit_code == 1, result.output
    assert XML_SHA256 in result.stderr
    assert wrong in result.stderr
    assert list(tmp_path.iterdir()) == []


def test_a_sha256_that_is_not_one_is_a_usage_error(site: Site, tmp_path: Path) -> None:
    result = _download(tmp_path, "--url", site.url("tree.xml"), "--sha256", "abc")
    assert result.exit_code == 2, result.output


def test_without_a_sha256_stderr_says_not_verified_and_gives_it(site: Site, tmp_path: Path) -> None:
    result = _download(tmp_path, "--url", site.url("tree.xml"))
    assert "Not verified" in result.stderr
    assert f"sha256 {XML_SHA256}" in result.stdout


def test_the_manifest_records_the_url_without_its_query(site: Site, tmp_path: Path) -> None:
    _download(tmp_path, "--url", site.url("tree.xml") + "?token=secret")
    manifest = json.loads((tmp_path / "tree.xml.manifest.json").read_text())
    assert manifest["url"] == site.url("tree.xml")
    assert manifest["source"] == "url"
    assert manifest["sha256"] == XML_SHA256


def test_a_token_in_the_query_is_not_printed(site: Site, tmp_path: Path) -> None:
    result = _download(tmp_path, "--url", site.url("tree.xml") + "?token=secret")
    assert "secret" not in result.output


def test_an_html_page_is_refused(site: Site, tmp_path: Path) -> None:
    site.replies["tree.xml"] = (200, HTML, None)
    result = _download(tmp_path, "--url", site.url("tree.xml"))
    assert result.exit_code == 1, result.output
    assert "not XML" in result.stderr
    assert list(tmp_path.iterdir()) == []


def test_xml_without_a_haplogroup_is_refused(site: Site, tmp_path: Path) -> None:
    site.replies["tree.xml"] = (200, b"<rss><channel/></rss>", None)
    result = _download(tmp_path, "--url", site.url("tree.xml"))
    assert result.exit_code == 1, result.output
    assert "<haplogroup>" in result.stderr


def test_a_json_tree_must_load_as_a_mitoleaf_tree(site: Site, tmp_path: Path) -> None:
    site.replies["leaf.json"] = (200, b'{"name": "x", "children": []}', None)
    result = _download(tmp_path, "--url", site.url("leaf.json"))
    assert result.exit_code == 1, result.output
    assert "cannot read it as a mitoLeaf tree" in result.stderr


def test_a_json_tree_that_loads_is_saved(site: Site, tmp_path: Path) -> None:
    site.replies["leaf.json"] = (200, LEAF.read_bytes(), None)
    result = _download(tmp_path, "--url", site.url("leaf.json"))
    assert result.exit_code == 0, result.output
    assert (tmp_path / "leaf.json").read_bytes() == LEAF.read_bytes()


def test_a_body_over_the_limit_is_refused(site: Site, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(tree_fetch, "MAX_URL_BYTES", len(XML) - 1)
    result = _download(tmp_path, "--url", site.url("tree.xml"))
    assert result.exit_code == 1, result.output
    assert "more than" in result.stderr
    assert list(tmp_path.iterdir()) == []


def test_an_http_error_exits_1(site: Site, tmp_path: Path) -> None:
    result = _download(tmp_path, "--url", site.url("missing.xml"))
    assert result.exit_code == 1, result.output
    assert "HTTP 404" in result.stderr


def test_the_tree_in_a_zip_archive_is_saved_as_xml(site: Site, tmp_path: Path) -> None:
    site.replies["pack-1.0.zip"] = (200, _zip({"tree.xml": XML, "weights.txt": b"73G\t1\n"}), None)
    result = _download(tmp_path, "--url", site.url("pack-1.0.zip"))
    assert result.exit_code == 0, result.output
    assert (tmp_path / "pack-1.0.xml").read_bytes() == XML


def test_only_the_tree_of_an_archive_is_written(site: Site, tmp_path: Path) -> None:
    site.replies["pack.zip"] = (200, _zip({"../../evil.sh": b"#!/bin/sh\n", "tree.xml": XML}), None)
    _download(tmp_path / "a" / "b", "--url", site.url("pack.zip"))
    written = sorted(p.name for p in tmp_path.rglob("*") if p.is_file())
    assert written == ["pack.xml", "pack.xml.manifest.json"]


def test_an_archive_s_sha256_is_that_of_the_archive(site: Site, tmp_path: Path) -> None:
    archive = _zip({"tree.xml": XML})
    site.replies["pack.zip"] = (200, archive, None)
    digest = hashlib.sha256(archive).hexdigest()
    result = _download(tmp_path, "--url", site.url("pack.zip"), "--sha256", digest)
    assert result.exit_code == 0, result.output
    manifest = json.loads((tmp_path / "pack.xml.manifest.json").read_text())
    assert manifest["archive_sha256"] == digest
    assert manifest["sha256"] == XML_SHA256
    assert manifest["member"] == "tree.xml"


def test_an_archive_with_two_trees_asks_for_member(site: Site, tmp_path: Path) -> None:
    site.replies["pack.zip"] = (200, _zip({"a.xml": XML, "b.xml": XML}), None)
    result = _download(tmp_path, "--url", site.url("pack.zip"))
    assert result.exit_code == 1, result.output
    assert "--member" in result.stderr


def test_member_names_the_tree_in_an_archive(site: Site, tmp_path: Path) -> None:
    other = XML.replace(b'"A"', b'"B"')
    site.replies["pack.zip"] = (200, _zip({"a.xml": XML, "b.xml": other}), None)
    _download(tmp_path, "--url", site.url("pack.zip"), "--member", "b.xml")
    assert (tmp_path / "pack.xml").read_bytes() == other


def test_an_archive_member_over_the_limit_is_refused(
    site: Site, tmp_path: Path, monkeypatch
) -> None:
    big = XML + b" " * 200_000  # compresses to a few hundred bytes
    site.replies["pack.zip"] = (200, _zip({"tree.xml": big}), None)
    monkeypatch.setattr(tree_fetch, "MAX_URL_BYTES", 100_000)
    result = _download(tmp_path, "--url", site.url("pack.zip"))
    assert result.exit_code == 1, result.output
    assert list(tmp_path.iterdir()) == []


def test_a_file_named_zip_that_is_not_one_is_refused(site: Site, tmp_path: Path) -> None:
    site.replies["pack.zip"] = (200, XML, None)
    result = _download(tmp_path, "--url", site.url("pack.zip"))
    assert result.exit_code == 1, result.output
    assert "not a zip archive" in result.stderr


def test_a_tree_already_there_from_the_same_url_is_kept(site: Site, tmp_path: Path) -> None:
    _download(tmp_path, "--url", site.url("tree.xml"))
    site.asked.clear()
    result = _download(tmp_path, "--url", site.url("tree.xml"))
    assert result.exit_code == 0, result.output
    assert site.asked == []


def test_a_name_taken_by_another_url_is_refused_without_force(site: Site, tmp_path: Path) -> None:
    site.replies["other/tree.xml"] = (200, XML.replace(b'"A"', b'"B"'), None)
    _download(tmp_path, "--url", site.url("tree.xml"))
    result = _download(tmp_path, "--url", site.url("other/tree.xml"))
    assert result.exit_code == 1, result.output
    assert "--force" in result.stderr
    assert (tmp_path / "tree.xml").read_bytes() == XML


def test_force_replaces_a_name_taken_by_another_url(site: Site, tmp_path: Path) -> None:
    other = XML.replace(b'"A"', b'"B"')
    site.replies["other/tree.xml"] = (200, other, None)
    _download(tmp_path, "--url", site.url("tree.xml"))
    _download(tmp_path, "--url", site.url("other/tree.xml"), "--force")
    assert (tmp_path / "tree.xml").read_bytes() == other


@pytest.mark.parametrize(
    "extra",
    [("--tree-version", "latest"), ("--resource", "mitoleaf-tree"), ("--check-updates",)],
)
def test_url_with_a_mitoleaf_choice_is_a_usage_error(
    site: Site, tmp_path: Path, extra: tuple[str, ...]
) -> None:
    result = _download(tmp_path, "--url", site.url("tree.xml"), *extra)
    assert result.exit_code == 2, result.output


@pytest.mark.parametrize("option", [("--sha256", "0" * 64), ("--name", "a.xml"), ("--member", "a")])
def test_an_option_of_url_without_url_is_a_usage_error(
    tmp_path: Path, option: tuple[str, str]
) -> None:
    result = _download(tmp_path, *option)
    assert result.exit_code == 2, result.output
    assert "--url" in result.output


def test_list_says_which_url_a_tree_came_from(site: Site, tmp_path: Path) -> None:
    _download(tmp_path, "--url", site.url("tree.xml"))
    result = _download(tmp_path, "--list")
    assert f"from {site.url('tree.xml')} (not verified)" in result.output


# Review fixes (TASKS.md H11): a second download that asks for something else never
# reports the tree there as the one asked for


def _two_tree_zip(site: Site) -> bytes:
    other = XML.replace(b'"A"', b'"B"')
    archive = _zip({"a.xml": XML, "b.xml": other, "tree.xml": XML.replace(b'"A"', b'"C"')})
    site.replies["pack.zip"] = (200, archive, None)
    return archive


def test_another_member_of_the_same_archive_is_not_already_there(
    site: Site, tmp_path: Path
) -> None:
    _two_tree_zip(site)
    _download(tmp_path, "--url", site.url("pack.zip"), "--member", "a.xml")
    result = _download(tmp_path, "--url", site.url("pack.zip"), "--member", "b.xml")
    assert result.exit_code == 1, result.output
    assert "Already exists" not in result.output
    assert "--force" in result.stderr
    assert (tmp_path / "pack.xml").read_bytes() == XML


def test_the_refusal_says_which_member_is_there(site: Site, tmp_path: Path) -> None:
    _two_tree_zip(site)
    _download(tmp_path, "--url", site.url("pack.zip"), "--member", "a.xml")
    result = _download(tmp_path, "--url", site.url("pack.zip"), "--member", "b.xml")
    assert "a.xml" in result.stderr


def test_force_fetches_the_other_member(site: Site, tmp_path: Path) -> None:
    _two_tree_zip(site)
    _download(tmp_path, "--url", site.url("pack.zip"), "--member", "a.xml")
    _download(tmp_path, "--url", site.url("pack.zip"), "--member", "b.xml", "--force")
    assert (tmp_path / "pack.xml").read_bytes() == XML.replace(b'"A"', b'"B"')


def test_no_member_after_a_named_member_is_not_already_there(site: Site, tmp_path: Path) -> None:
    _two_tree_zip(site)
    _download(tmp_path, "--url", site.url("pack.zip"), "--member", "b.xml")
    result = _download(tmp_path, "--url", site.url("pack.zip"))
    assert result.exit_code == 1, result.output
    assert "Already exists" not in result.output


def test_the_same_member_again_is_kept(site: Site, tmp_path: Path) -> None:
    _two_tree_zip(site)
    _download(tmp_path, "--url", site.url("pack.zip"), "--member", "b.xml")
    site.asked.clear()
    result = _download(tmp_path, "--url", site.url("pack.zip"), "--member", "b.xml")
    assert result.exit_code == 0, result.output
    assert site.asked == []


def test_another_query_string_is_not_already_there(site: Site, tmp_path: Path) -> None:
    _download(tmp_path, "--url", site.url("tree.xml") + "?v=1")
    result = _download(tmp_path, "--url", site.url("tree.xml") + "?v=2")
    assert result.exit_code == 1, result.output
    assert "Already exists" not in result.output


def test_the_query_string_is_recorded_only_as_a_hash(site: Site, tmp_path: Path) -> None:
    url = site.url("tree.xml") + "?token=secret"
    _download(tmp_path, "--url", url)
    text = (tmp_path / "tree.xml.manifest.json").read_text()
    assert json.loads(text)["url_sha256"] == hashlib.sha256(url.encode()).hexdigest()
    assert "secret" not in text


def test_the_same_archive_with_its_sha256_twice_is_kept(site: Site, tmp_path: Path) -> None:
    digest = hashlib.sha256(_two_tree_zip(site)).hexdigest()
    args = ("--url", site.url("pack.zip"), "--sha256", digest)
    _download(tmp_path, *args)
    site.asked.clear()
    result = _download(tmp_path, *args)
    assert result.exit_code == 0, result.output
    assert site.asked == []


def test_another_sha256_for_the_archive_there_is_not_already_there(
    site: Site, tmp_path: Path
) -> None:
    _two_tree_zip(site)
    _download(tmp_path, "--url", site.url("pack.zip"))
    result = _download(tmp_path, "--url", site.url("pack.zip"), "--sha256", "0" * 64)
    assert result.exit_code == 1, result.output
    assert "Already exists" not in result.output


@pytest.mark.parametrize("name", ["Mitoleaf_tree.json", "MITOLEAF_TREE.JSON", "a.Manifest.JSON"])
def test_a_reserved_name_in_another_case_is_a_usage_error(
    site: Site, tmp_path: Path, name: str
) -> None:
    result = _download(tmp_path, "--url", site.url("tree.xml"), "--name", name)
    assert result.exit_code == 2, result.output
    assert site.asked == []


def _forged_bzip2(declared: int) -> bytes:
    """A zip whose one member, ``tree.xml``, is bzip2 of 20 MB of spaces after a tree,
    its size written as ``declared`` in both headers."""
    import struct

    body = io.BytesIO()
    with zipfile.ZipFile(body, "w", zipfile.ZIP_BZIP2) as archive:
        archive.writestr("tree.xml", XML + b" " * 20_000_000)
    data = bytearray(body.getvalue())
    local, central = data.find(b"PK\x03\x04"), data.find(b"PK\x01\x02")
    struct.pack_into("<I", data, local + 22, declared)
    struct.pack_into("<I", data, central + 24, declared)
    return bytes(data)


def test_a_bzip2_member_with_a_forged_size_is_refused_unread(site: Site, tmp_path: Path) -> None:
    site.replies["pack.zip"] = (200, _forged_bzip2(len(XML)), None)
    result = _download(tmp_path, "--url", site.url("pack.zip"))
    assert result.exit_code == 1, result.output
    assert "compress" in result.stderr
    assert list(tmp_path.iterdir()) == []


def test_a_corrupt_deflate_member_is_a_failed_download_not_a_bug(
    site: Site, tmp_path: Path
) -> None:
    import random

    noise = bytes(random.Random(1).randrange(256) for _ in range(4000))
    archive = bytearray(_zip({"tree.xml": XML + noise}))
    start = archive.find(b"tree.xml") + len(b"tree.xml")
    archive[start : start + 64] = b"\xff" * 64
    site.replies["pack.zip"] = (200, bytes(archive), None)
    result = _download(tmp_path, "--url", site.url("pack.zip"))
    assert result.exit_code == 1, result.output
    assert "not a zip archive eveHap can read" in result.stderr
    assert "bug" not in result.output
