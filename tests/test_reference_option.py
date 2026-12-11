"""--reference on the command line (TASKS.md M6, H10).

A FASTA sample was aligned to the reference's first sequence, a VCF's unlisted positions
read as its bases and a BAM's reference bases taken from its sequence of the contig's
name, so another sequence gave wrong rows without a word (a sequence with every 50th
base changed gave 331 extra mutations). Now a FASTA that holds no rCRS
(``tests/test_reference_fasta.py``) exits 2, and nothing is read from one that does:
every input is read, and a CRAM decoded, with the bundled rCRS, so every row is the
bundled reference's.

The classifier is made once for the module (``one_classifier``): its first sample costs
seconds, and these tests are about what the command line reads, not the tree.
"""

from __future__ import annotations

import gzip
import hashlib
import json
from collections.abc import Callable, Iterator
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner, Result

from evehap import run
from evehap.cli import main
from tests.reference_fastas import NOT_RCRS, RCRS_HOLDERS, altered, chromosome, write_fasta
from tests.truth.bam_writer import write_damaged_bam
from tests.truth.haplotype import haplotype, rcrs_sequence
from tests.truth.writers import write_fasta as write_samples
from tests.truth.writers import write_hsd, write_indexed_vcf

TREE = Path(__file__).parents[1] / "evehap" / "data" / "phylotree" / "tree-rcrs.xml"
#: Simulated reads of the multi-reference CRAM: length and the step between their starts
READ_LENGTH = 100
READ_STEP = 20


@pytest.fixture(scope="module", autouse=True)
def one_classifier() -> Iterator[None]:
    """Each run gets the classifier the first run made with the same arguments."""
    made: dict[tuple, object] = {}
    real = run.Classifier

    def cached(phylotree, **kwargs):
        key = tuple(
            sorted((k, v if isinstance(v, (int, str)) else id(v)) for k, v in kwargs.items())
        )
        if key not in made:
            made[key] = real(phylotree, **kwargs)
        return made[key]

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(run, "Classifier", cached)
        yield


@pytest.fixture(scope="module")
def samples(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    """A T2b sample in each format, written once."""
    directory = tmp_path_factory.mktemp("samples")
    t2b = haplotype("rcrs", "T2b")
    bam = write_damaged_bam(directory / "t2b.bam", t2b, rates=())
    encoding = write_fasta(directory / "encoding.fa", ("chrM", rcrs_sequence()))
    cram = directory / "t2b.cram"
    pysam.samtools.view("-C", "-T", str(encoding), "-o", str(cram), str(bam), catch_stdout=False)
    pysam.index(str(cram))
    for path in (encoding, Path(f"{encoding}.fai")):
        path.unlink()
    return {
        "hsd": write_hsd(directory / "t2b.hsd", [("s1", t2b)]),
        "fasta": write_samples(directory / "t2b.fasta", [("s1", t2b.sequence())]),
        "vcf": write_indexed_vcf(directory / "t2b.vcf.gz", "s1", t2b),
        "bam": bam,
        "cram": cram,
    }


def _classify(sample: Path, reference: str | Path, *options: str) -> Result:
    args = ["classify", str(sample), "-q", "--reference", str(reference), *options]
    return CliRunner().invoke(main, args)


def _row(sample: Path, reference: str | Path) -> dict:
    """The sample's JSON row without what names the run (input, provenance)."""
    result = _classify(sample, reference, "--output-format", "json")
    assert result.exit_code == 0, result.output
    (row,) = json.loads(result.stdout)
    return {k: v for k, v in row.items() if k not in ("input", "provenance")}


@pytest.fixture(scope="module")
def bundled_row(samples: dict[str, Path]) -> Callable[[str], dict]:
    """Each sample's row with the bundled reference, made once."""
    rows: dict[str, dict] = {}

    def row(kind: str) -> dict:
        if kind not in rows:
            rows[kind] = _row(samples[kind], "rcrs")
        return rows[kind]

    return row


@pytest.fixture
def hsd(samples: dict[str, Path]) -> Path:
    return samples["hsd"]


# Refused, exit 2, before anything else is read


@pytest.mark.parametrize("records", NOT_RCRS.values(), ids=NOT_RCRS.keys())
def test_classify_refuses_a_reference_without_the_rcrs(hsd: Path, tmp_path: Path, records) -> None:
    assert _classify(hsd, write_fasta(tmp_path / "other.fa", *records)).exit_code == 2


def test_info_refuses_a_reference_without_the_rcrs(hsd: Path, tmp_path: Path) -> None:
    reference = write_fasta(tmp_path / "other.fa", *NOT_RCRS["altered"])
    result = CliRunner().invoke(main, ["info", str(hsd), "--reference", str(reference)])
    assert result.exit_code == 2


def test_the_refusal_names_the_file(hsd: Path, tmp_path: Path) -> None:
    reference = write_fasta(tmp_path / "other.fa", ("chrM", altered()))
    assert str(reference) in _classify(hsd, reference).stderr


def test_the_refusal_says_what_to_pass(hsd: Path, tmp_path: Path) -> None:
    reference = write_fasta(tmp_path / "other.fa", ("chrM", altered()))
    assert "leave --reference out" in _classify(hsd, reference).stderr


def test_info_refuses_a_reference_with_a_tree_file() -> None:
    result = CliRunner().invoke(main, ["info", str(TREE), "--reference", "rcrs"])
    assert result.exit_code == 2


# Cannot be read: exit 3


@pytest.fixture
def gzipped(tmp_path: Path) -> Path:
    path = tmp_path / "rcrs.fa.gz"
    path.write_bytes(gzip.compress(f">chrM\n{rcrs_sequence()}\n".encode()))
    return path


def test_a_plain_gzip_reference_exits_3(hsd: Path, gzipped: Path) -> None:
    assert _classify(hsd, gzipped).exit_code == 3


def test_a_plain_gzip_reference_is_told_to_use_bgzip(hsd: Path, gzipped: Path) -> None:
    assert "compress it with bgzip, or decompress it" in _classify(hsd, gzipped).stderr


def test_a_missing_reference_exits_3(hsd: Path, tmp_path: Path) -> None:
    assert _classify(hsd, tmp_path / "missing.fa").exit_code == 3


# Accepted (shown through info, which reads the input without classifying it)


def _info(sample: Path, reference: str | Path) -> Result:
    return CliRunner().invoke(main, ["info", str(sample), "--reference", str(reference)])


def test_info_takes_rcrs_for_the_bundled_reference(hsd: Path) -> None:
    result = _info(hsd, "rcrs")
    assert result.exit_code == 0, result.output


def test_a_whole_genome_like_reference_is_accepted(hsd: Path, tmp_path: Path) -> None:
    records, _ = RCRS_HOLDERS["genome-like"]
    result = _info(hsd, write_fasta(tmp_path / "g.fa", *records))
    assert result.exit_code == 0, result.output


def test_a_bgzipped_reference_is_accepted(hsd: Path, tmp_path: Path) -> None:
    plain = write_fasta(tmp_path / "rcrs.fa", ("chrM", rcrs_sequence()))
    bgzipped = tmp_path / "rcrs.fa.gz"
    pysam.tabix_compress(str(plain), str(bgzipped))
    result = _info(hsd, bgzipped)
    assert result.exit_code == 0, result.output


# Every row is the bundled reference's (each run classifies, a second or more: slow tier)


def _decoy(tmp_path: Path) -> Path:
    """chrM and MT are not the rCRS; the rCRS is under another name, so it is accepted.
    A BAM on chrM took its reference bases from this chrM."""
    return write_fasta(
        tmp_path / "decoy.fa", ("chrM", altered()), ("MT", altered()), ("other", rcrs_sequence())
    )


REFERENCES = {
    "elongated": lambda tmp: write_fasta(tmp / "e.fa", *RCRS_HOLDERS["elongated"][0]),
    "elongated-in-a-genome": lambda tmp: write_fasta(
        tmp / "eg.fa", *RCRS_HOLDERS["elongated-in-a-genome"][0]
    ),
    "rcrs-as-MT": lambda tmp: write_fasta(tmp / "mt.fa", ("MT", rcrs_sequence())),
    "decoy": _decoy,
}


@pytest.mark.parametrize("reference", REFERENCES.keys())
@pytest.mark.parametrize("kind", ["fasta", "vcf", "bam", "cram"])
def test_every_input_is_read_against_the_bundled_rcrs(
    samples: dict[str, Path], bundled_row, tmp_path: Path, kind: str, reference: str
) -> None:
    """The decoy gave a BAM extra mutations at every 50th position; an elongated chrM
    failed a CRAM's header M5; an rCRS named MT had no chrM to decode a CRAM on chrM."""
    given = REFERENCES[reference](tmp_path)
    assert _row(samples[kind], given) == bundled_row(kind)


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
    options = ["seqs_per_slice=100000", "multi_seq_per_slice=1"]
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
def genome_cram(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, Path]:
    directory = tmp_path_factory.mktemp("genome")
    nuclear = chromosome()
    reference = write_fasta(directory / "genome.fa", ("chr1", nuclear), ("chrM", rcrs_sequence()))
    pysam.faidx(str(reference))
    return _genome_cram(directory, reference, nuclear), reference


def test_the_genome_cram_has_one_slice_for_both_contigs(genome_cram: tuple[Path, Path]) -> None:
    """The case worth testing: chrM's reads (seq_id 1) share chr1's (0) container and slice."""
    cram, _ = genome_cram
    rows = [
        r.split("\t")
        for r in gzip.decompress(Path(f"{cram}.crai").read_bytes()).decode().splitlines()
    ]
    assert {tuple(row[3:5]) for row in rows} == {tuple(rows[0][3:5])}
    assert {row[0] for row in rows} == {"0", "1"}


def test_the_genome_cram_is_read_with_its_whole_genome_reference(
    genome_cram: tuple[Path, Path],
) -> None:
    cram, reference = genome_cram
    assert _row(cram, reference) == _row(cram, "rcrs")


def test_a_bgzipped_reference_is_not_taken_for_plain_gzip(tmp_path: Path) -> None:
    plain = write_fasta(tmp_path / "rcrs.fa", ("chrM", rcrs_sequence()))
    bgzipped = tmp_path / "rcrs.fa.gz"
    pysam.tabix_compress(str(plain), str(bgzipped))
    assert not run._is_plain_gzip(str(bgzipped))


def test_a_plain_gzip_reference_is_taken_for_one(gzipped: Path) -> None:
    assert run._is_plain_gzip(str(gzipped))


@pytest.fixture
def read_only_reference(tmp_path: Path) -> Iterator[Path]:
    """An unindexed FASTA in a directory that cannot be written: no index can be built."""
    directory = tmp_path / "read-only"
    directory.mkdir()
    reference = write_fasta(directory / "rcrs.fa", ("chrM", rcrs_sequence()))
    directory.chmod(0o555)
    yield reference
    directory.chmod(0o755)


def test_an_unindexable_reference_exits_3(hsd: Path, read_only_reference: Path) -> None:
    assert _classify(hsd, read_only_reference).exit_code == 3


def test_an_unindexable_reference_is_told_where_to_index(
    hsd: Path, read_only_reference: Path
) -> None:
    expected = "its directory cannot be written, so its index (.fai) cannot be made"
    assert expected in _classify(hsd, read_only_reference).stderr


# Deprecated (owner, 2026-12-09): it changes nothing, so a run that gives it is told so

DEPRECATED = (
    "Warning: --reference is deprecated and will be removed in 2.0: every input is read "
    "against the bundled rCRS (CRAM too), so it changes nothing; leave it out"
)


def test_info_with_a_reference_says_it_is_deprecated(hsd: Path) -> None:
    assert DEPRECATED in _info(hsd, "rcrs").stderr


def test_classify_with_a_reference_says_it_is_deprecated_even_with_q(
    hsd: Path, tmp_path: Path
) -> None:
    """Refused before classifying, so quick; -q hides progress, not warnings."""
    reference = write_fasta(tmp_path / "other.fa", ("chrM", altered()))
    assert DEPRECATED in _classify(hsd, reference).stderr


def test_without_a_reference_nothing_is_said(hsd: Path) -> None:
    result = CliRunner().invoke(main, ["info", str(hsd)])
    assert "--reference" not in result.stderr


@pytest.mark.parametrize("command", ["classify", "info"])
def test_the_help_says_reference_is_deprecated(command: str) -> None:
    option = next(p for p in main.commands[command].params if p.name == "reference")
    assert option.help is not None
    assert option.help.startswith("Deprecated, to be removed in 2.0")


def test_version_does_not_offer_the_deprecated_option() -> None:
    """It listed the bundled rCRS as "--reference rcrs", an option that changes nothing."""
    assert "--reference" not in CliRunner().invoke(main, ["version"]).output


def test_version_lists_the_bundled_rcrs() -> None:
    output = CliRunner().invoke(main, ["version"]).output
    assert "    ✓ rCRS.fasta  (the rCRS every input is read against, " in output
