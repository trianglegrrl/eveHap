"""No terminal escape sequence or control character reaches the terminal from text
eveHap did not write itself: a path, a sample id, a tree node name, an
exception's text or a server's reply is printed with each control character written
out (``\\x1b``), on stdout and stderr, in every command. ``info`` on a file name that is
not UTF-8 prints it, not a traceback. JSON escapes for itself and is not changed."""

from __future__ import annotations

import hashlib
import http.server
import os
import threading
from dataclasses import replace
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap import cli, downloads
from evehap.cli import format_output, main
from evehap.output.result import HaplogroupResult
from tests.test_download_failures import POLL, _unpinned
from tests.truth.haplotype import haplotype
from tests.truth.writers import VcfRecord, variant_alleles, write_vcf

#: An OSC sequence that sets a terminal's title, as a hostile name would hold it
OSC = "\x1b]0;PWNED\x07"
#: How eveHap prints it
WRITTEN_OUT = "\\x1b]0;PWNED\\x07"
H1 = haplotype("rcrs", "H1")


def _clean(result: Result) -> str:
    """Everything the command printed, checked to hold no ESC or BEL."""
    printed = result.output + result.stderr
    assert "\x1b" not in printed, printed
    assert "\x07" not in printed, printed
    return printed


def _vcf(path: Path, sample: str = "S1") -> Path:
    records = [VcfRecord(pos, ref, alt, ("1",)) for pos, ref, alt in variant_alleles(H1)]
    return write_vcf(path, [sample], records)


def _run(*args: str) -> Result:
    return CliRunner().invoke(main, list(args))


def test_info_writes_out_a_sample_id(tmp_path: Path) -> None:
    result = _run("info", str(_vcf(tmp_path / "ids.vcf", f"id{OSC}z")))
    assert result.exit_code == 0, result.output
    assert f"Sample ID: id{WRITTEN_OUT}z" in _clean(result)


def test_info_writes_out_a_file_name(tmp_path: Path) -> None:
    result = _run("info", str(_vcf(tmp_path / f"osc{OSC}.vcf")))
    assert result.exit_code == 0, result.output
    assert f"File: osc{WRITTEN_OUT}.vcf" in _clean(result)


def test_info_writes_out_the_name_of_a_file_it_cannot_read(tmp_path: Path) -> None:
    bad = tmp_path / f"osc{OSC}.vcf"
    bad.write_text("not a vcf\n")
    result = _run("info", str(bad))
    assert result.exit_code == 1, result.output
    assert WRITTEN_OUT in _clean(result)


def test_info_writes_out_the_name_of_a_directory(tmp_path: Path) -> None:
    folder = tmp_path / f"dir{OSC}"
    folder.mkdir()
    result = _run("info", str(folder))
    assert result.exit_code == 1, result.output
    assert f"dir{WRITTEN_OUT}" in _clean(result)


def test_info_prints_a_file_name_that_is_not_utf8(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """macOS refuses such names, so the path's name is replaced with what Python makes
    of a Linux name with the byte 0xE9 (a lone surrogate): it raised UnicodeEncodeError
    outside the command's error handling."""
    vcf = _vcf(tmp_path / "plain.vcf")
    undecodable = os.fsdecode(b"bad\xe9.vcf")

    class Named(type(vcf)):  # type: ignore[misc]
        @property
        def name(self) -> str:
            return undecodable

    monkeypatch.setattr(cli, "Path", Named)
    result = _run("info", str(vcf))
    assert result.exit_code == 0, result.output
    assert "File: bad\\xe9.vcf" in result.output


def test_classify_writes_out_a_file_name_on_stderr(tmp_path: Path) -> None:
    bad = tmp_path / f"osc{OSC}.vcf"
    bad.write_text("not a vcf\n")
    result = _run("classify", str(bad))
    assert result.exit_code == 1
    printed = _clean(result)
    assert f"Processing: {bad.parent}/osc{WRITTEN_OUT}.vcf" in printed
    assert f"Error: {bad.parent}/osc{WRITTEN_OUT}.vcf" in printed


def test_classify_writes_out_the_output_path(tmp_path: Path) -> None:
    out = tmp_path / f"out{OSC}.tsv"
    result = _run("classify", str(_vcf(tmp_path / "a.vcf")), "-o", str(out))
    assert result.exit_code == 0, result.output
    assert f"Results written to: {tmp_path}/out{WRITTEN_OUT}.tsv" in _clean(result)


@pytest.mark.parametrize("option", ["--tree", "--reference"])
def test_classify_writes_out_a_missing_tree_or_reference(tmp_path: Path, option: str) -> None:
    result = _run("classify", str(_vcf(tmp_path / "a.vcf")), option, f"no{OSC}")
    assert result.exit_code == 3
    assert f"no{WRITTEN_OUT}" in _clean(result)


def test_classify_writes_out_a_tree_that_cannot_be_read(tmp_path: Path) -> None:
    tree = tmp_path / f"tree{OSC}.xml"
    tree.write_text("<not a tree")
    result = _run("classify", str(_vcf(tmp_path / "a.vcf")), "--tree", str(tree))
    assert result.exit_code == 3
    assert f"tree{WRITTEN_OUT}.xml" in _clean(result)


def test_classify_writes_out_an_input_named_in_a_usage_error(tmp_path: Path) -> None:
    vcf = _vcf(tmp_path / f"in{OSC}.vcf")
    result = _run("classify", str(vcf), "--damage-filter")
    assert result.exit_code == 2
    assert f"in{WRITTEN_OUT}.vcf" in _clean(result)


def test_classify_writes_out_a_sample_id_in_a_failed_row(tmp_path: Path) -> None:
    vcf = _vcf(tmp_path / "a.vcf", f"s{OSC}")
    result = _run("classify", str(vcf), "--sample-id", f"other{OSC}")
    assert result.exit_code == 1
    assert f"other{WRITTEN_OUT}" in _clean(result)


def test_damage_writes_out_the_file_name(tmp_path: Path) -> None:
    bad = tmp_path / f"osc{OSC}.bam"
    bad.write_bytes(b"not a bam")
    result = _run("damage", str(bad))
    assert result.exit_code == 1
    assert f"osc{WRITTEN_OUT}.bam" in _clean(result)


def test_damage_writes_out_the_name_of_a_directory(tmp_path: Path) -> None:
    folder = tmp_path / f"dir{OSC}"
    folder.mkdir()
    result = _run("damage", str(folder))
    assert result.exit_code == 1
    assert f"dir{WRITTEN_OUT}" in _clean(result)


def test_text_output_writes_out_haplogroup_names() -> None:
    """A custom tree's node names reach the text output's call and back-off lines."""
    row = replace(
        HaplogroupResult(sample_id="s", haplogroup=f"H{OSC}", method="kulczynski"),
        backed_off_from=f"H1{OSC}",
        best_haplogroups=[f"H2{OSC}"],
        backed_off_to=f"H{OSC}",
    )
    text = format_output([row], "text")
    assert "\x1b" not in text
    assert "\x07" not in text
    assert f"Haplogroup: H{WRITTEN_OUT}" in text
    assert f"Backed off from: H1{WRITTEN_OUT}" in text


def test_download_writes_out_an_unknown_resource_and_the_outdir(tmp_path: Path) -> None:
    result = _run("download", "--outdir", str(tmp_path / f"d{OSC}"), "--resource", f"r{OSC}")
    assert result.exit_code == 1
    printed = _clean(result)
    assert f"r{WRITTEN_OUT}" in printed
    assert f"d{WRITTEN_OUT}" in printed


def test_download_writes_out_the_outdir_of_files_in_place(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    outdir = tmp_path / f"d{OSC}"
    outdir.mkdir()
    body = b"haplogroup,accession\nH,X1\n"
    (outdir / "mitoleaf_representatives.csv").write_bytes(body)
    resource = downloads.DOWNLOAD_RESOURCES[
        "mitoleaf-representatives"
    ]  # pinned to this file, so kept, not fetched
    monkeypatch.setitem(resource, "sha256", hashlib.sha256(body).hexdigest())
    monkeypatch.setitem(resource, "size", len(body))
    result = _run("download", "--outdir", str(outdir), "--resource", "mitoleaf-representatives")
    assert result.exit_code == 0, result.output
    printed = _clean(result)
    assert (
        f"Already exists at {outdir.parent}/d{WRITTEN_OUT}/mitoleaf_representatives.csv" in printed
    )
    assert f"Downloaded to: {outdir.parent}/d{WRITTEN_OUT}" in printed


def test_download_writes_out_the_outdir_when_checking_for_updates(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(downloads, "_upstream_sha256", lambda info: info["sha256"])  # offline
    outdir = tmp_path / f"d{OSC}"
    result = _run(
        "download",
        "--outdir",
        str(outdir),
        "--resource",
        "mitoleaf-representatives",
        "--check-updates",
    )
    assert result.exit_code == 0, result.output
    assert f"Checking for updates in {outdir.parent}/d{WRITTEN_OUT}" in _clean(result)


def _reason_handler(reason: str) -> type:
    """Answer every request 404 with ``reason`` as the status line's reason phrase."""

    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def do_HEAD(self) -> None:
            self.do_GET()

        def do_GET(self) -> None:
            self.send_response(404, reason)
            self.send_header("Content-Length", "0")
            self.end_headers()

        def log_message(self, *args: object) -> None:
            pass

    return Handler


def test_download_writes_out_the_server_s_reason(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    server = http.server.HTTPServer(("127.0.0.1", 0), _reason_handler(f"Gone{OSC}"))
    threading.Thread(target=server.serve_forever, args=(POLL,), daemon=True).start()
    try:
        info = downloads.DOWNLOAD_RESOURCES["mitoleaf-representatives"]
        url = f"http://127.0.0.1:{server.server_port}/mitoleaf_representatives.csv"
        monkeypatch.setattr(
            downloads,
            "DOWNLOAD_RESOURCES",
            {"mitoleaf-representatives": {**_unpinned(info), "url": url}},
        )
        result = _run(
            "download", "--outdir", str(tmp_path), "--resource", "mitoleaf-representatives"
        )
    finally:
        server.shutdown()
        server.server_close()
    assert result.exit_code == 1
    assert f"HTTP Error 404: Gone{WRITTEN_OUT}" in _clean(result)
