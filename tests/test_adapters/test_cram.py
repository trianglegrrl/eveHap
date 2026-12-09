"""A CRAM is decoded with the bundled rCRS under the file's own contig name (TASKS.md B15).

A CRAM stores reads as differences from its reference. htslib finds that reference by the
header's ``UR`` path, ``REF_PATH``/``REF_CACHE`` (by default a download from the EBI) or
a FASTA passed in, looked up by contig name. The bundled rCRS is named ``rCRS``, so a
CRAM aligned to ``chrM`` or ``MT`` could not be decoded without ``--reference``: classify
failed with "truncated file" and ``evehap damage`` had no way to read it.

The CRAMs here carry M5 (without it samtools embeds the reference and the bug is hidden),
their reference is deleted after writing, and ``REF_PATH``/``REF_CACHE`` point nowhere,
so nothing can be fetched.
"""

from __future__ import annotations

import json
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.adapters.bam import BAMAdapter, rcrs_md5
from evehap.cli import main
from tests.truth.bam_writer import write_damaged_bam
from tests.truth.haplotype import all_haplotypes, rcrs_sequence

NODE = "J1c2"


@pytest.fixture
def no_reference_lookup(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """htslib cannot find any reference by M5: no download, no cache."""
    monkeypatch.setenv("REF_PATH", str(tmp_path / "no-ref-path"))
    monkeypatch.setenv("REF_CACHE", str(tmp_path / "no-ref-cache"))


def _with_m5(source: Path, target: Path, contig: str, reference: Path) -> Path:
    """``source`` (one contig) rewritten under ``contig`` with M5 and UR in @SQ."""
    sq = {"SN": contig, "LN": 16569, "M5": rcrs_md5(), "UR": f"file://{reference}"}
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [sq]}
    with (
        pysam.AlignmentFile(str(source)) as bam,
        pysam.AlignmentFile(str(target), "wb", header=header) as out,
    ):
        for read in bam:
            fields = {**read.to_dict(), "ref_name": contig}
            out.write(pysam.AlignedSegment.from_dict(fields, out.header))
    pysam.index(str(target))
    return target


def _cram_pair(tmp_path: Path, contig: str) -> tuple:
    """(BAM, CRAM) of the same reads; the CRAM's reference is gone."""
    hap = all_haplotypes("rcrs")[NODE]
    raw = write_damaged_bam(tmp_path / "raw.bam", hap, depth=5.0, seed=7)
    reference = tmp_path / "ref" / f"{contig}.fa"
    reference.parent.mkdir()
    reference.write_text(f">{contig}\n{rcrs_sequence()}\n")
    pysam.faidx(str(reference))
    bam = _with_m5(raw, tmp_path / f"{NODE}.bam", contig, reference)
    cram_dir = tmp_path / "cram"
    cram_dir.mkdir()
    cram = cram_dir / f"{NODE}.cram"
    pysam.samtools.view("-C", "-T", str(reference), "-o", str(cram), str(bam), catch_stdout=False)
    pysam.index(str(cram))
    for path in reference.parent.iterdir():
        path.unlink()
    reference.parent.rmdir()
    return bam, cram


@pytest.mark.parametrize("contig", ["chrM", "MT"])
def test_cram_classifies_like_its_bam(
    tmp_path: Path, no_reference_lookup: None, contig: str
) -> None:
    bam, cram = _cram_pair(tmp_path, contig)
    args = ["--tree-type", "rcrs", "-q", "--output-format", "json"]
    from_bam = CliRunner().invoke(main, ["classify", str(bam), *args])
    from_cram = CliRunner().invoke(main, ["classify", str(cram), *args])
    assert from_bam.exit_code == 0, from_bam.output
    assert from_cram.exit_code == 0, from_cram.output
    assert "truncated" not in from_cram.output
    bam_row, cram_row = json.loads(from_bam.stdout)[0], json.loads(from_cram.stdout)[0]
    assert bam_row["haplogroup"] == NODE
    # call, confidence, coverage, depth, mutations: all but the input's own path
    assert {**cram_row, "input": None} == {**bam_row, "input": None}


def _report(output: str) -> list:
    """The damage report without its first line (the file name)."""
    return [line for line in output.splitlines() if not line.startswith("Analyzing")]


@pytest.mark.parametrize("contig", ["chrM", "MT"])
def test_cram_damage_matches_its_bam(
    tmp_path: Path, no_reference_lookup: None, contig: str
) -> None:
    bam, cram = _cram_pair(tmp_path, contig)
    from_bam = CliRunner().invoke(main, ["damage", str(bam)])
    from_cram = CliRunner().invoke(main, ["damage", str(cram)])
    assert from_bam.exit_code == 0, from_bam.output
    assert from_cram.exit_code == 0, from_cram.output
    assert _report(from_cram.output) == _report(from_bam.output)


def test_explicit_reference_without_the_contig_says_so(
    tmp_path: Path, no_reference_lookup: None
) -> None:
    """An explicit reference still wins; if it lacks the contig the message says how to
    supply one, never "truncated file"."""
    _, cram = _cram_pair(tmp_path, "chrM")
    wrong = tmp_path / "wrong.fa"
    wrong.write_text(f">other\n{rcrs_sequence()}\n")
    pysam.faidx(str(wrong))
    with pytest.raises(ValueError, match="reference") as err:
        BAMAdapter(reference_path=str(wrong)).extract_profile(str(cram))
    assert "truncated" not in str(err.value)
    assert "chrM" in str(err.value)


def test_reference_lookup_is_restored(tmp_path: Path, no_reference_lookup: None) -> None:
    """The REF_PATH/REF_CACHE set for decoding do not outlive the call."""
    import os

    _, cram = _cram_pair(tmp_path, "chrM")
    before = (os.environ.get("REF_PATH"), os.environ.get("REF_CACHE"))
    BAMAdapter().extract_profile(str(cram))
    assert (os.environ.get("REF_PATH"), os.environ.get("REF_CACHE")) == before
