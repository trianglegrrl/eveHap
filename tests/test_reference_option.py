"""--reference is gone from the command line (TASKS.md M6; owner, 2026-12-09: deprecated
in 1.1.0, removed in 2.0).

It changed nothing since 1.1.0: every input is read, and a CRAM decoded, with the bundled
rCRS. ``classify`` and ``info`` now refuse it as click refuses any option they do not have.
A CRAM written against a whole-genome FASTA is still decoded without it.
"""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner, Result

from evehap import run
from evehap.cli import main
from tests.reference_fastas import chromosome, write_fasta
from tests.truth.haplotype import haplotype, rcrs_sequence
from tests.truth.writers import write_hsd

#: Simulated reads of the multi-reference CRAM: length and the step between their starts
READ_LENGTH = 100
READ_STEP = 20
#: click's exit code for a usage error
USAGE_ERROR = 2


@pytest.fixture
def hsd(tmp_path: Path) -> Path:
    return write_hsd(tmp_path / "t2b.hsd", [("s1", haplotype("rcrs", "T2b"))])


def _given_reference(command: str, sample: Path) -> Result:
    return CliRunner().invoke(main, [command, str(sample), "--reference", "rcrs"])


@pytest.mark.parametrize("command", ["classify", "info"])
def test_reference_is_a_usage_error(command: str, hsd: Path) -> None:
    assert _given_reference(command, hsd).exit_code == USAGE_ERROR


@pytest.mark.parametrize("command", ["classify", "info"])
def test_reference_is_refused_as_no_such_option(command: str, hsd: Path) -> None:
    assert "No such option '--reference'" in _given_reference(command, hsd).stderr


@pytest.mark.parametrize("command", ["classify", "info"])
def test_the_command_has_no_reference_parameter(command: str) -> None:
    assert "reference" not in {p.name for p in main.commands[command].params}


@pytest.mark.parametrize("command", ["classify", "info"])
def test_the_help_does_not_name_reference(command: str) -> None:
    assert "--reference" not in CliRunner().invoke(main, [command, "--help"]).output


def test_the_options_of_a_run_have_no_reference() -> None:
    assert "reference" not in run.ClassifyOptions._fields


def test_version_does_not_offer_the_removed_option() -> None:
    """It listed the bundled rCRS as "--reference rcrs"."""
    assert "--reference" not in CliRunner().invoke(main, ["version"]).output


def test_version_lists_the_bundled_rcrs() -> None:
    output = CliRunner().invoke(main, ["version"]).output
    assert "    ✓ rCRS.fasta  (the rCRS every input is read against, " in output


# A CRAM written against a whole-genome FASTA, its mtDNA reads in a slice with chr1's


def _genome_cram(directory: Path, reference: Path, nuclear: str) -> Path:
    md5 = {
        name: hashlib.md5(seq.encode()).hexdigest()
        for name, seq in (("chr1", nuclear), ("chrM", rcrs_sequence()))
    }
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "chr1", "LN": len(nuclear), "M5": md5["chr1"]},
            {"SN": "chrM", "LN": len(rcrs_sequence()), "M5": md5["chrM"]},
        ],
    }
    cram = directory / "genome.cram"
    # bytes: pysam 0.23 takes no text here and 0.24 takes both, though its stubs say str
    options: list[str] = [b"seqs_per_slice=100000", b"multi_seq_per_slice=1"]  # type: ignore[list-item]
    with pysam.AlignmentFile(
        str(cram), "wc", header=header, reference_filename=str(reference), format_options=options
    ) as out:
        for contig, sequence in enumerate((nuclear, haplotype("rcrs", "T2b").sequence())):
            for start in range(0, len(sequence) - READ_LENGTH, READ_STEP):
                read = pysam.AlignedSegment(out.header)
                read.query_name = f"r{contig}_{start}"
                read.reference_id, read.reference_start = contig, start
                read.cigarstring = f"{READ_LENGTH}M"
                read.query_sequence = sequence[start : start + READ_LENGTH]
                read.query_qualities = pysam.qualitystring_to_array("I" * READ_LENGTH)
                read.mapping_quality = 60
                out.write(read)
    pysam.index(str(cram))
    return cram


@pytest.fixture(scope="module")
def genome_cram(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The CRAM alone: the FASTA it was written with is deleted, as on another machine."""
    directory = tmp_path_factory.mktemp("genome")
    nuclear = chromosome()
    reference = write_fasta(directory / "genome.fa", ("chr1", nuclear), ("chrM", rcrs_sequence()))
    pysam.faidx(str(reference))
    cram = _genome_cram(directory, reference, nuclear)
    for path in (reference, Path(f"{reference}.fai")):
        path.unlink()
    return cram


def test_the_genome_cram_has_one_slice_for_both_contigs(genome_cram: Path) -> None:
    """The case worth testing: chrM's reads (seq_id 1) share chr1's (0) container and slice."""
    rows = [
        r.split("\t")
        for r in gzip.decompress(Path(f"{genome_cram}.crai").read_bytes()).decode().splitlines()
    ]
    assert {tuple(row[3:5]) for row in rows} == {tuple(rows[0][3:5])}
    assert {row[0] for row in rows} == {"0", "1"}


@pytest.mark.slow
def test_the_genome_cram_is_read_without_a_reference(genome_cram: Path) -> None:
    """Expected from the haplotype written: T2b's tree variants (tests/truth)."""
    args = ["classify", str(genome_cram), "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args)
    (row,) = json.loads(result.stdout)
    assert row["haplogroup"] == "T2b"
