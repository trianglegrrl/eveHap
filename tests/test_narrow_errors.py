"""The catches narrowed in TASKS.md B10: each still turns a bad file or a failed network
call into its message, and lets a bug (here a RuntimeError) through instead of hiding it."""

from __future__ import annotations

import os
import urllib.error
import urllib.request
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap import downloads
from evehap.adapters.bam import BAMAdapter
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
    monkeypatch.setattr(downloads, "_open_url", _raise(urllib.error.URLError("offline")))
    assert downloads._get_remote_metadata("https://example.invalid/x") == {}


def test_remote_metadata_of_a_url_urllib_refuses_is_empty() -> None:
    # urllib raises ValueError ("unknown url type") for a URL without a scheme
    assert downloads._get_remote_metadata("not a url") == {}


def test_remote_metadata_lets_a_bug_through(monkeypatch) -> None:
    monkeypatch.setattr(downloads, "_open_url", _raise(RuntimeError("a bug")))
    with pytest.raises(RuntimeError, match="a bug"):
        downloads._get_remote_metadata("https://example.invalid/x")


def test_microarray_detection_of_an_unreadable_path_is_none(tmp_path: Path) -> None:
    directory = tmp_path / "dir.txt"
    directory.mkdir()
    assert MicroarrayAdapter()._detect_format(str(directory)) is None


FIXTURE_BAM = Path(__file__).parent / "fixtures" / "ERR1341819.chrM.bam"
#: A FASTA index that says its sequence is longer than the file holds (stale): pysam
#: opens it and raises ValueError on fetch
STALE_INDEX = "{name}\t100\t{offset}\t4\t5\n"


def _stale_reference(tmp_path: Path, name: str = "MT") -> Path:
    """A FASTA of one sequence ``name`` (as the fixture BAM's contig) with a stale index."""
    reference = tmp_path / "stale.fa"
    reference.write_text(f">{name}\nACGT\n")
    Path(f"{reference}.fai").write_text(STALE_INDEX.format(name=name, offset=len(name) + 2))
    return reference


def _empty_indexed_reference(tmp_path: Path) -> Path:
    """An empty FASTA with an empty index: pysam opens it with no sequence (IndexError)."""
    reference = tmp_path / "empty.fa"
    reference.write_text("")
    Path(f"{reference}.fai").write_text("")
    return reference


@pytest.mark.parametrize(
    "make", [_stale_reference, _empty_indexed_reference], ids=lambda f: f.__name__
)
def test_a_reference_index_pysam_cannot_use_exits_3(tmp_path: Path, make) -> None:
    reference = make(tmp_path)
    hsd = write_hsd(tmp_path / "one.hsd", [("s1", haplotype("rcrs", "H1"))])
    args = ["classify", str(hsd), "--tree-type", "rcrs", "-q", "--reference", str(reference)]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 3
    assert f"Error loading reference {reference}" in result.stderr


def _unindexed_bam(tmp_path: Path) -> Path:
    bam = tmp_path / "noindex.bam"
    bam.write_bytes(FIXTURE_BAM.read_bytes())
    return bam


@pytest.mark.parametrize("adaptive", [False, True], ids=["fixed", "adaptive"])
def test_coverage_of_a_bam_without_an_index_is_reported_as_such(
    tmp_path: Path, adaptive: bool
) -> None:
    # pysam raises ValueError (no index); the adaptive estimate passes it on to the count
    adapter = BAMAdapter(adaptive_quality=adaptive)
    with pytest.raises(ValueError, match="^Failed to count coverage for MT: fetch called"):
        adapter.extract_profile(str(_unindexed_bam(tmp_path)))


def _not_a_fasta(tmp_path: Path) -> Path:
    """Text without a FASTA header: pysam cannot index it (OSError)."""
    reference = tmp_path / "text.fa"
    reference.write_text("hello\n")
    return reference


@pytest.mark.parametrize("make", [_stale_reference, _not_a_fasta], ids=lambda f: f.__name__)
def test_a_bam_reference_pysam_cannot_read_leaves_the_bases_to_the_reads(
    tmp_path: Path, make
) -> None:
    with_bad = BAMAdapter(reference_path=str(make(tmp_path)))
    plain = BAMAdapter()
    bad_profile = with_bad.extract_profile(str(FIXTURE_BAM))
    assert bad_profile.get_variants() == plain.extract_profile(str(FIXTURE_BAM)).get_variants()


@pytest.mark.skipif(os.geteuid() == 0, reason="root reads a file without permission")
def test_microarray_detection_of_a_file_without_read_permission_is_none(
    tmp_path: Path,
) -> None:
    chip = tmp_path / "chip.txt"
    chip.write_text("# 23andMe\nrs1\tMT\t73\tG\n")
    chip.chmod(0)
    try:
        assert MicroarrayAdapter()._detect_format(str(chip)) is None
    finally:
        chip.chmod(0o600)
