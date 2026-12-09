"""--reference must hold the rCRS (TASKS.md M6, H10).

Every input is read in rCRS coordinates. A FASTA sample was aligned to the reference's
first sequence and a VCF's unlisted positions read as its bases, so another sequence gave
wrong rows without a word: a sequence with every 50th base changed gave a FASTA sample
331 extra mutations, and a shortened one cut its coverage.

A FASTA is accepted when it holds the rCRS: alone, among other sequences (a whole-genome
FASTA such as GRCh38, whose chrM is the rCRS), or elongated as CircularMapper writes it
(the rCRS and its own first N bases). The rCRS is then what every input is read against;
any other FASTA is refused, exit 2, for classify and info alike.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import random
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner, Result

from evehap.cli import main
from evehap.reference_fasta import ReferenceRefused, is_rcrs, rcrs_name
from tests.truth.bam_writer import write_damaged_bam
from tests.truth.haplotype import haplotype, rcrs_sequence
from tests.truth.writers import write_fasta, write_hsd, write_indexed_vcf

#: Every this many bases the altered sequence differs from rCRS
CHANGE_EVERY = 50
#: CircularMapper's usual elongation
ELONGATION = 500
TREE = Path(__file__).parents[1] / "evehap" / "data" / "phylotree" / "tree-rcrs.xml"


def _fasta(path: Path, *records: tuple[str, str]) -> Path:
    path.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in records))
    return path


def _altered() -> str:
    swap = {"A": "C", "C": "G", "G": "T", "T": "A"}
    return "".join(
        swap.get(b, "A") if i % CHANGE_EVERY == 0 else b for i, b in enumerate(rcrs_sequence())
    )


def _chromosome(length: int = 3000) -> str:
    """A stand-in for a nuclear chromosome: random bases."""
    rng = random.Random(length)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _elongated(extra: str = "") -> str:
    return rcrs_sequence() + (extra or rcrs_sequence()[:ELONGATION])


@pytest.fixture
def hsd(tmp_path: Path) -> Path:
    return write_hsd(tmp_path / "one.hsd", [("s1", haplotype("rcrs", "T2b"))])


def _classify(sample: Path, reference: str | Path, *options: str) -> Result:
    args = ["classify", str(sample), "-q", "--reference", str(reference), *options]
    return CliRunner().invoke(main, args)


def _row(sample: Path, reference: str | Path) -> dict:
    """The sample's JSON row without what names the run (input, provenance)."""
    result = _classify(sample, reference, "--output-format", "json")
    assert result.exit_code == 0, result.output
    (row,) = json.loads(result.stdout)
    return {k: v for k, v in row.items() if k not in ("input", "provenance")}


NOT_RCRS = {
    "altered": lambda: [("chrM", _altered())],
    "shortened": lambda: [("chrM", rcrs_sequence()[:16000])],
    "elongated-by-other-bases": lambda: [("chrM", _elongated(_altered()[:ELONGATION]))],
    "elongated-not-rcrs": lambda: [("chrM", _altered() + rcrs_sequence()[:ELONGATION])],
    "elongated-twice": lambda: [("chrM", rcrs_sequence() * 2 + "A")],
    "no-rcrs-among-several": lambda: [("chr1", _chromosome()), ("chrX", _chromosome(4000))],
    "two-unnamed": lambda: [("seqA", rcrs_sequence()), ("seqB", rcrs_sequence())],
}


@pytest.mark.parametrize("make", NOT_RCRS.values(), ids=NOT_RCRS.keys())
def test_classify_refuses_a_reference_without_the_rcrs(hsd: Path, tmp_path: Path, make) -> None:
    reference = _fasta(tmp_path / "other.fa", *make())
    assert _classify(hsd, reference).exit_code == 2


@pytest.mark.parametrize("make", NOT_RCRS.values(), ids=NOT_RCRS.keys())
def test_info_refuses_a_reference_without_the_rcrs(hsd: Path, tmp_path: Path, make) -> None:
    reference = _fasta(tmp_path / "other.fa", *make())
    result = CliRunner().invoke(main, ["info", str(hsd), "--reference", str(reference)])
    assert result.exit_code == 2


def test_the_refusal_names_the_file(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "other.fa", ("chrM", _altered()))
    assert str(reference) in _classify(hsd, reference).stderr


def test_the_refusal_says_what_was_looked_for(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "other.fa", ("chr1", _chromosome()))
    assert "looked for a sequence that is the rCRS" in _classify(hsd, reference).stderr


def test_the_refusal_says_where_the_rcrs_part_first_differs(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "other.fa", ("chrM", _altered()))
    assert "chrM differs from the rCRS at position 1" in _classify(hsd, reference).stderr


def test_the_refusal_says_the_elongation_is_not_the_rcrs_start(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "other.fa", ("chrM", _elongated(_altered()[:ELONGATION])))
    expected = "chrM is the rCRS followed by 500 bases that are not the rCRS's first 500"
    assert expected in _classify(hsd, reference).stderr


def test_the_refusal_gives_the_length_of_another_length(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "other.fa", ("chrM", rcrs_sequence()[:16000]))
    assert "chrM is 16,000 bp" in _classify(hsd, reference).stderr


def test_the_refusal_of_two_unnamed_copies_says_to_name_one(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "two.fa", ("seqA", rcrs_sequence()), ("seqB", rcrs_sequence()))
    assert "keep one, or name it chrM" in _classify(hsd, reference).stderr


def test_the_refusal_says_what_to_pass(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "other.fa", ("chrM", _altered()))
    assert "leave --reference out" in _classify(hsd, reference).stderr


RCRS_HOLDERS = {
    "chrM": lambda: [("chrM", rcrs_sequence())],
    "MT": lambda: [("MT", rcrs_sequence())],
    "any-name-alone": lambda: [("my_reference", rcrs_sequence())],
    "lower-case": lambda: [("chrM", rcrs_sequence().lower())],
    "followed-by-another": lambda: [("chrM", rcrs_sequence()), ("other", _altered())],
    "genome-like": lambda: [("chr1", _chromosome()), ("chrM", rcrs_sequence())],
    "named-among-copies": lambda: [("seqA", rcrs_sequence()), ("MT", rcrs_sequence())],
    "elongated": lambda: [("chrM", _elongated())],
    "elongated-by-1": lambda: [("chrM", rcrs_sequence() + rcrs_sequence()[:1])],
    "elongated-in-a-genome": lambda: [("chr1", _chromosome()), ("chrM", _elongated())],
}


@pytest.mark.parametrize("make", RCRS_HOLDERS.values(), ids=RCRS_HOLDERS.keys())
def test_a_reference_holding_the_rcrs_is_accepted(hsd: Path, tmp_path: Path, make) -> None:
    reference = _fasta(tmp_path / "holder.fa", *make())
    assert _classify(hsd, reference).exit_code == 0


def test_rcrs_names_the_bundled_reference(hsd: Path) -> None:
    assert _classify(hsd, "rcrs").exit_code == 0


def test_info_takes_rcrs_for_the_bundled_reference(hsd: Path) -> None:
    result = CliRunner().invoke(main, ["info", str(hsd), "--reference", "rcrs"])
    assert result.exit_code == 0, result.output


def test_info_accepts_a_genome_like_reference(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "g.fa", ("chr1", _chromosome()), ("chrM", rcrs_sequence()))
    result = CliRunner().invoke(main, ["info", str(hsd), "--reference", str(reference)])
    assert result.exit_code == 0, result.output


def test_info_refuses_a_reference_with_a_tree_file() -> None:
    result = CliRunner().invoke(main, ["info", str(TREE), "--reference", "rcrs"])
    assert result.exit_code == 2


def test_a_bgzipped_reference_is_accepted(hsd: Path, tmp_path: Path) -> None:
    plain = _fasta(tmp_path / "rcrs.fa", ("chrM", rcrs_sequence()))
    bgzipped = tmp_path / "rcrs.fa.gz"
    pysam.tabix_compress(str(plain), str(bgzipped))
    assert _classify(hsd, bgzipped).exit_code == 0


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


@pytest.fixture
def t2b_fasta(tmp_path: Path) -> Path:
    return write_fasta(tmp_path / "t2b.fasta", [("s1", haplotype("rcrs", "T2b").sequence())])


@pytest.fixture
def t2b_vcf(tmp_path: Path) -> Path:
    return write_indexed_vcf(tmp_path / "t2b.vcf.gz", "s1", haplotype("rcrs", "T2b"))


@pytest.mark.parametrize("holder", ["elongated", "genome-like", "elongated-in-a-genome"])
@pytest.mark.parametrize("sample", ["t2b_fasta", "t2b_vcf"])
def test_the_rcrs_in_the_reference_is_what_the_sample_is_read_against(
    tmp_path: Path, holder: str, sample: str, request: pytest.FixtureRequest
) -> None:
    """The row is the bundled reference's: the rCRS part is used, never the whole first
    sequence or the elongation."""
    path = request.getfixturevalue(sample)
    reference = _fasta(tmp_path / "holder.fa", *RCRS_HOLDERS[holder]())
    assert _row(path, reference) == _row(path, "rcrs")


# The rule itself, without the command line


def test_is_rcrs_takes_an_elongation_up_to_one_base_short_of_a_second_copy() -> None:
    assert is_rcrs(rcrs_sequence() + rcrs_sequence()[:-1])


def test_is_rcrs_refuses_two_whole_copies() -> None:
    assert not is_rcrs(rcrs_sequence() * 2)


def test_rcrs_name_prefers_an_mtdna_name(tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "r.fa", ("seqA", rcrs_sequence()), ("chrM", rcrs_sequence()))
    assert rcrs_name(str(reference)) == "chrM"


def test_rcrs_name_skips_an_mtdna_name_that_is_not_the_rcrs(tmp_path: Path) -> None:
    """hg19's chrM is the Yoruba sequence: a copy of the rCRS under another name wins."""
    reference = _fasta(tmp_path / "r.fa", ("chrM", _altered()), ("NC_rcrs", rcrs_sequence()))
    assert rcrs_name(str(reference)) == "NC_rcrs"


def test_rcrs_name_refuses_two_unnamed_copies(tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "r.fa", ("seqA", rcrs_sequence()), ("seqB", rcrs_sequence()))
    with pytest.raises(ReferenceRefused, match="2 sequences that are the rCRS"):
        rcrs_name(str(reference))


def test_rcrs_name_reads_no_sequence_of_another_length(tmp_path: Path) -> None:
    """A whole-genome FASTA's chromosomes are not read: its index says chr1 is beyond the
    end of the file, which fetching chr1 would raise on."""
    reference = _fasta(tmp_path / "g.fa", ("chrM", rcrs_sequence()))
    length = len(rcrs_sequence())
    Path(f"{reference}.fai").write_text(
        f"chr1\t3000\t1000000\t3000\t3001\nchrM\t{length}\t6\t{length}\t{length + 1}\n"
    )
    assert rcrs_name(str(reference)) == "chrM"


def _genome_cram(tmp_path: Path, reference: Path, chromosome: str) -> Path:
    """A CRAM written against ``reference`` (chr1, then chrM = rCRS) with reads on both
    contigs in one multi-reference slice, as htslib writes a small whole-genome file."""
    md5 = {
        name: hashlib.md5(seq.encode()).hexdigest()
        for name, seq in (("chr1", chromosome), ("chrM", rcrs_sequence()))
    }
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "chr1", "LN": len(chromosome), "M5": md5["chr1"]},
            {"SN": "chrM", "LN": len(rcrs_sequence()), "M5": md5["chrM"]},
        ],
    }
    cram = tmp_path / "genome.cram"
    options = [b"seqs_per_slice=100000", b"multi_seq_per_slice=1"]
    with pysam.AlignmentFile(
        str(cram), "wc", header=header, reference_filename=str(reference), format_options=options
    ) as out:
        for contig, sequence in enumerate((chromosome, haplotype("rcrs", "T2b").sequence())):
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


#: Simulated reads: length and the step between their starts (depth 5)
READ_LENGTH = 100
READ_STEP = 20


@pytest.fixture
def genome_cram(tmp_path: Path) -> tuple[Path, Path]:
    chromosome = _chromosome()
    reference = _fasta(tmp_path / "genome.fa", ("chr1", chromosome), ("chrM", rcrs_sequence()))
    pysam.faidx(str(reference))
    return _genome_cram(tmp_path, reference, chromosome), reference


def test_the_genome_cram_has_one_slice_for_both_contigs(genome_cram: tuple[Path, Path]) -> None:
    """The case worth testing: chrM's reads share a slice with chr1's."""
    cram, _ = genome_cram
    rows = gzip.decompress(Path(f"{cram}.crai").read_bytes()).decode().splitlines()
    assert len({tuple(row.split("\t")[3:5]) for row in rows}) == 1


def test_a_cram_decodes_with_the_whole_genome_reference_it_was_written_with(
    genome_cram: tuple[Path, Path],
) -> None:
    cram, reference = genome_cram
    assert _row(cram, reference)["haplogroup"] == "T2b"


def test_the_whole_genome_reference_gives_the_bundled_rcrs_row(
    genome_cram: tuple[Path, Path],
) -> None:
    cram, reference = genome_cram
    assert _row(cram, reference) == _row(cram, "rcrs")


# Every input takes its reference bases from the bundled rCRS, whatever --reference holds


@pytest.fixture
def t2b_bam(tmp_path: Path) -> Path:
    return write_damaged_bam(tmp_path / "t2b.bam", haplotype("rcrs", "T2b"), rates=())


@pytest.fixture
def t2b_cram(tmp_path: Path, t2b_bam: Path) -> Path:
    """The T2b reads as a CRAM on chrM, written against the rCRS (header M5 rCRS's)."""
    encoding = _fasta(tmp_path / "encoding.fa", ("chrM", rcrs_sequence()))
    cram = tmp_path / "t2b.cram"
    pysam.samtools.view(
        "-C", "-T", str(encoding), "-o", str(cram), str(t2b_bam), catch_stdout=False
    )
    pysam.index(str(cram))
    for path in (encoding, Path(f"{encoding}.fai")):
        path.unlink()
    return cram


def _decoy_reference(tmp_path: Path) -> Path:
    """chrM and MT are not the rCRS; the rCRS is under another name, so it is accepted."""
    return _fasta(
        tmp_path / "decoy.fa", ("chrM", _altered()), ("MT", _altered()), ("other", rcrs_sequence())
    )


@pytest.mark.parametrize("sample", ["t2b_bam", "t2b_cram"])
def test_reads_take_no_base_from_the_reference_s_own_contig(
    tmp_path: Path, sample: str, request: pytest.FixtureRequest
) -> None:
    """The BAM's chrM was looked up in --reference by name: an altered chrM there gave
    the sample extra mutations at every 50th position."""
    path = request.getfixturevalue(sample)
    assert _row(path, _decoy_reference(tmp_path)) == _row(path, "rcrs")


def test_a_cram_decodes_with_an_elongated_reference(t2b_cram: Path, tmp_path: Path) -> None:
    """CircularMapper's chrM is 17,069 bp: as a decoding FASTA it failed the header M5."""
    reference = _fasta(tmp_path / "elongated.fa", ("chrM", _elongated()))
    assert _row(t2b_cram, reference)["haplogroup"] == "T2b"


def test_a_cram_on_chrm_decodes_with_the_rcrs_named_mt(t2b_cram: Path, tmp_path: Path) -> None:
    """A FASTA holding the rCRS as MT had "no sequence named chrM" to decode with."""
    reference = _fasta(tmp_path / "b37.fa", ("MT", rcrs_sequence()))
    assert _row(t2b_cram, reference)["haplogroup"] == "T2b"
