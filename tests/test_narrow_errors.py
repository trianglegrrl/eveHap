"""The catches narrowed in TASKS.md B10: each still turns a bad file or a failed network
call into its message, and lets a bug (here a RuntimeError) through instead of hiding it."""

from __future__ import annotations

import urllib.error
import urllib.request
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap import downloads
from evehap.adapters.microarray import MicroarrayAdapter
from evehap.cli import main
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd


def _raise(error: Exception):
    def fail(*args, **kwargs):
        raise error

    return fail


@pytest.mark.parametrize("content", [b"", b"hello\n", b"\xff\xfe\x00\x80"], ids=str)
def test_a_reference_pysam_cannot_read_exits_3(tmp_path: Path, content: bytes) -> None:
    reference = tmp_path / "bad.fa"
    reference.write_bytes(content)
    hsd = write_hsd(tmp_path / "one.hsd", [("s1", haplotype("rcrs", "H1"))])
    args = ["classify", str(hsd), "--tree-type", "rcrs", "-q", "--reference", str(reference)]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 3
    assert f"Error loading reference {reference}" in result.stderr


def test_remote_metadata_is_empty_when_the_network_fails(monkeypatch) -> None:
    monkeypatch.setattr(urllib.request, "urlopen", _raise(urllib.error.URLError("offline")))
    assert downloads._get_remote_metadata("https://example.invalid/x") == {}


def test_remote_metadata_lets_a_bug_through(monkeypatch) -> None:
    monkeypatch.setattr(urllib.request, "urlopen", _raise(RuntimeError("a bug")))
    with pytest.raises(RuntimeError, match="a bug"):
        downloads._get_remote_metadata("https://example.invalid/x")


def test_microarray_detection_of_an_unreadable_path_is_none(tmp_path: Path) -> None:
    directory = tmp_path / "dir.txt"
    directory.mkdir()
    assert MicroarrayAdapter()._detect_format(str(directory)) is None
