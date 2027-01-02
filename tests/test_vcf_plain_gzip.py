"""A VCF compressed with plain gzip is read as its bgzipped copy is (TASKS.md B26).

htslib reads a compressed VCF by seeking only in BGZF blocks, which ``bgzip`` writes and
``gzip`` does not, and pysam (0.24.1) refuses a gzip file when it opens it: a ``.vcf.gz``
made with ``gzip`` got one failed row saying "unexpected error NotImplementedError: seek
not implemented in files compressed by method 1 (a bug in eveHap; ...)". The owner ruled
that it is to be read (R-326, 2027-01-02). pysam is given the file as an open descriptor:
it then does not ask the file's offset, and htslib decompresses the file as it is read and
checks each member's checksum and length. Nothing is written to disk.

What is expected of a gzip file is what the same VCF gives bgzipped and uncompressed: the
same bytes on stdout. Damaged gzip data is one failed row that says what is wrong with it.
"""

from __future__ import annotations

import functools
import gzip
import os
import subprocess
import sys
import tracemalloc
import zlib
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner, Result

from evehap.adapters import vcf_records
from evehap.adapters.vcf_switch import ENGINE_ENV, ENGINES
from evehap.adapters.vcf_text import GZIP_EXTRA_AT, LINE_LIMIT, is_plain_gzip, record_fault
from evehap.cli import main
from evehap.core.roots import rcrs_sequence

#: The ten fixed bytes of a gzip member's header (RFC 1952); compressed data follows them
GZIP_FIXED_BYTES = 10

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chrM,length=16569>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
)
#: The rCRS's own private variants and 73G, 7028T: position, REF, ALT
VARIANTS = (
    (73, "A", "G"),
    (263, "A", "G"),
    (750, "A", "G"),
    (1438, "A", "G"),
    (4769, "A", "G"),
    (7028, "C", "T"),
    (8860, "A", "G"),
    (15326, "A", "G"),
)
NAME = "calls.vcf.gz"
PYSAMS_WORDS = "seek not implemented"
BUG_HINT = "a bug in eveHap"
#: More samples than one pass reads (512), so that --workers has units to hand out
MANY = 1100


def _text(samples: int, contig: str = "chrM") -> str:
    """A VCF of ``samples`` samples: the first carries every variant, the others all
    but 7028T."""
    names = "".join(f"\tS{number}" for number in range(1, samples + 1))
    lines = [(HEADER + names).replace("chrM", contig)]
    for position, ref, alt in VARIANTS:
        others = "\t0" if position == 7028 else "\t1"
        rest = others * (samples - 1)
        lines.append(f"{contig}\t{position}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t1{rest}")
    return "\n".join(lines) + "\n"


def _directory(tmp_path: Path, name: str) -> Path:
    directory = tmp_path / name
    directory.mkdir(exist_ok=True)
    return directory


def _bgzipped(tmp_path: Path, text: str, indexed: bool = False) -> Path:
    """``text`` compressed by bgzip, as ``NAME`` in a directory of its own."""
    directory = _directory(tmp_path, "indexed" if indexed else "bgzip")
    plain = directory / "calls.vcf"
    plain.write_text(text)
    pysam.tabix_compress(str(plain), str(directory / NAME), force=True)
    plain.unlink()
    if indexed:
        pysam.tabix_index(str(directory / NAME), preset="vcf", force=True)
    return directory / NAME


def _gzipped(tmp_path: Path, text: str, stale_index: bool = False) -> Path:
    """``text`` compressed by gzip, as ``NAME`` in a directory of its own; with
    ``stale_index``, beside the tabix index of its bgzipped copy, as a file compressed
    again after it was indexed has."""
    directory = _directory(tmp_path, "gzip")
    if stale_index:
        index = _bgzipped(tmp_path, text, indexed=True).with_name(NAME + ".tbi")
        (directory / index.name).write_bytes(index.read_bytes())
    (directory / NAME).write_bytes(gzip.compress(text.encode()))
    return directory / NAME


def _uncompressed(tmp_path: Path, text: str) -> Path:
    path = _directory(tmp_path, "text") / "calls.vcf"
    path.write_text(text)
    return path


def _run(path: Path, *args: str) -> Result:
    """``evehap`` run in the file's directory, so that rows name it alike in each."""
    here = Path.cwd()
    os.chdir(path.parent)
    try:
        return CliRunner().invoke(main, [*args])
    finally:
        os.chdir(here)


def _classify(path: Path, workers: int = 1) -> Result:
    return _run(path, "classify", path.name, "--tree-type", "rcrs", "-q", "--workers", str(workers))


def _error(path: Path) -> str:
    """The one failed row's error of a file that cannot be read."""
    result = _run(path, "classify", path.name, "-q", "--output-format", "json")
    assert result.exit_code == 1, result.output
    return str(result.stdout.split('"error": ')[1].split("\n")[0])


@pytest.fixture(params=ENGINES)
def reader(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> str:
    """Each test that asks for it runs with each of the two VCF readers."""
    monkeypatch.setenv(ENGINE_ENV, request.param)
    return str(request.param)


FORMS = pytest.mark.parametrize(
    ("samples", "stale_index"),
    [(1, False), (2, False), (1, True), (2, True)],
    ids=["one", "two", "one-stale-index", "two-stale-index"],
)


@FORMS
def test_a_gzip_vcf_is_classified(
    tmp_path: Path, reader: str, samples: int, stale_index: bool
) -> None:
    result = _classify(_gzipped(tmp_path, _text(samples), stale_index))
    assert result.exit_code == 0, result.output


@FORMS
def test_a_gzip_vcf_gives_the_rows_of_its_bgzipped_copy(
    tmp_path: Path, reader: str, samples: int, stale_index: bool
) -> None:
    text = _text(samples)
    zipped = _classify(_gzipped(tmp_path, text, stale_index))
    assert zipped.stdout == _classify(_bgzipped(tmp_path, text)).stdout


@FORMS
def test_a_gzip_vcf_gives_the_rows_of_the_uncompressed_file(
    tmp_path: Path, reader: str, samples: int, stale_index: bool
) -> None:
    text = _text(samples)
    plain = _classify(_uncompressed(tmp_path, text)).stdout.replace("calls.vcf\t", NAME + "\t")
    assert _classify(_gzipped(tmp_path, text, stale_index)).stdout == plain


def test_the_rows_are_calls_and_not_failures(tmp_path: Path, reader: str) -> None:
    """S1 carries 7028T besides what S2 carries: two samples, two calls."""
    result = _run(_gzipped(tmp_path, _text(2)), "classify", NAME, "-q", "--output-format", "json")
    assert result.stdout.count('"status": "ok"') == 2


def test_a_gzip_file_of_several_members_is_read_whole(tmp_path: Path, reader: str) -> None:
    """``cat a.gz b.gz``: the header in one member and the records in the next."""
    text = _text(2)
    head, records = text[: text.index("chrM\t73")], text[text.index("chrM\t73") :]
    path = _directory(tmp_path, "gzip") / NAME
    path.write_bytes(gzip.compress(head.encode()) + gzip.compress(records.encode()))
    assert _classify(path).stdout == _classify(_bgzipped(tmp_path, text)).stdout


def test_many_samples_on_four_workers_give_the_bgzipped_copys_rows(tmp_path: Path) -> None:
    text = _text(MANY)
    zipped = _classify(_gzipped(tmp_path, text), workers=4)
    assert zipped.stdout == _classify(_bgzipped(tmp_path, text), workers=4).stdout


@pytest.mark.slow
@pytest.mark.parametrize("workers", [1, 4])
def test_many_samples_give_the_bgzipped_copys_rows_on_each_reader(
    tmp_path: Path, reader: str, workers: int
) -> None:
    text = _text(MANY)
    zipped = _classify(_gzipped(tmp_path, text, stale_index=True), workers)
    assert zipped.stdout == _classify(_bgzipped(tmp_path, text), workers=1).stdout


def test_many_samples_are_all_there(tmp_path: Path) -> None:
    rows = _classify(_gzipped(tmp_path, _text(MANY)), workers=4).stdout.splitlines()
    assert len(rows) == MANY + 1


def _info(path: Path) -> list[str]:
    """What ``info`` prints, but for the file's size."""
    result = _run(path, "info", path.name)
    assert result.exit_code == 0, result.output
    return [line for line in result.output.splitlines() if not line.startswith("Size:")]


@pytest.mark.parametrize("samples", [1, 2])
def test_info_says_of_a_gzip_vcf_what_it_says_of_its_bgzipped_copy(
    tmp_path: Path, reader: str, samples: int
) -> None:
    text = _text(samples)
    assert _info(_gzipped(tmp_path, text)) == _info(_bgzipped(tmp_path, text))


def test_an_error_names_the_file_and_not_the_descriptor(tmp_path: Path, reader: str) -> None:
    """No record on an mtDNA contig: the refusal is the bgzipped copy's, word for word."""
    text = _text(2, contig="chr1")
    assert "no mtDNA contig" in _error(_bgzipped(tmp_path, text))
    assert _error(_gzipped(tmp_path, text)) == _error(_bgzipped(tmp_path, text))


# --- gzip data that cannot be read ---------------------------------------------------------


def _many_records() -> str:
    """A VCF long enough to compress to several kilobytes."""
    records = "".join(
        f"chrM\t{position}\t.\tN\t{'ACGT'[position % 4]}\t.\tPASS\t.\tGT\t1\t0\n"
        for position in range(1, 16001)
    )
    return HEADER + "\tS1\tS2\n" + records


def _spoiled(tmp_path: Path, spoil: str) -> Path:
    """Gzip data cut at its half, followed by bytes that are no member, or damaged half
    way: a second member whose compressed data starts with a block of a type that does
    not exist, which every zlib refuses (bytes changed at random may decompress to the
    data's end on one zlib and not on another)."""
    text = _many_records()
    data = gzip.compress(text.encode())
    half = text.index("\n", len(text) // 2) + 1
    second = gzip.compress(text[half:].encode())
    spoilt = {
        "cut": data[: len(data) // 2],
        "damaged": gzip.compress(text[:half].encode())
        + second[:GZIP_FIXED_BYTES]
        + b"\xff"
        + second[GZIP_FIXED_BYTES + 1 :],
        "trailing": data + b"not gzip data",
    }[spoil]
    path = _directory(tmp_path, spoil) / NAME
    path.write_bytes(spoilt)
    return path


SPOILED = pytest.mark.parametrize(
    ("spoil", "words"),
    [
        ("cut", "the gzip data ends early (the file is cut short)"),
        ("damaged", "the gzip data is damaged"),
        ("trailing", "the gzip data has bytes after the compressed data"),
    ],
)


@SPOILED
def test_spoiled_gzip_data_is_one_failed_row_that_says_what_is_wrong(
    tmp_path: Path, reader: str, spoil: str, words: str
) -> None:
    assert words in _error(_spoiled(tmp_path, spoil))


@SPOILED
def test_spoiled_gzip_data_gives_the_command_that_checks_it(
    tmp_path: Path, reader: str, spoil: str, words: str
) -> None:
    assert f"gzip -t {NAME}" in _error(_spoiled(tmp_path, spoil))


@SPOILED
def test_spoiled_gzip_data_is_not_called_a_bug(
    tmp_path: Path, reader: str, spoil: str, words: str
) -> None:
    result = _run(_spoiled(tmp_path, spoil), "classify", NAME, "-q")
    assert BUG_HINT not in result.output
    assert PYSAMS_WORDS not in result.output


@SPOILED
def test_spoiled_gzip_data_gives_no_call(
    tmp_path: Path, reader: str, spoil: str, words: str
) -> None:
    result = _run(_spoiled(tmp_path, spoil), "classify", NAME, "-q")
    assert result.stdout.count("\n") == 2  # the header and the one failed row


# --- a cut at any point of the gzip data gives no call --------------------------------------


@functools.cache
def _all_sites() -> str:
    """A VCF of one sample with a record for every position of the rCRS, VARIANTS as the
    variants: a cut copy of its text that still parses is a sample seen over less of the
    genome, which would be called, and called something else."""
    alts = {position: alt for position, _, alt in VARIANTS}
    records = "".join(
        f"chrM\t{position}\t.\t{base}\t{alts.get(position, '.')}\t.\tPASS\t.\tGT\t"
        f"{1 if position in alts else 0}\n"
        for position, base in enumerate(rcrs_sequence(), start=1)
        if base != "N"
    )
    return HEADER + "\tS1\n" + records


@functools.cache
def _all_sites_gzip() -> bytes:
    return gzip.compress(_all_sites().encode())


def _written(tmp_path: Path, name: str, data: bytes) -> Path:
    path = _directory(tmp_path, name) / NAME
    path.write_bytes(data)
    return path


def _rows(path: Path) -> Result:
    return _run(path, "classify", path.name, "--tree-type", "rcrs", "-q")


def test_the_whole_all_sites_file_is_called(tmp_path: Path, reader: str) -> None:
    result = _rows(_written(tmp_path, "whole", _all_sites_gzip()))
    assert result.exit_code == 0
    assert result.stdout == _rows(_bgzipped(tmp_path, _all_sites())).stdout


#: Where the gzip data is cut: fractions of it from its start, and bytes from its end
#: (the last eight are the member's checksum and length, RFC 1952)
CUTS = [0.02, 0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9, 0.98, 0.999, -9, -8, -5, -4, -1]


def _cut(data: bytes, cut: float) -> bytes:
    return data[: int(len(data) * cut) if cut > 0 else len(data) + int(cut)]


@pytest.mark.parametrize("cut", CUTS)
def test_gzip_data_cut_anywhere_is_one_failed_row(tmp_path: Path, reader: str, cut: float) -> None:
    result = _rows(_written(tmp_path, "cut", _cut(_all_sites_gzip(), cut)))
    assert result.exit_code == 1
    assert result.stdout.count("\n") == 2  # the header and the one failed row
    assert "the gzip data ends early (the file is cut short)" in result.stdout


def _last_bytes_changed(data: bytes, first: int, last: int) -> bytes:
    """``data`` with the bytes ``first`` to ``last`` from its end inverted."""
    start, end = len(data) - first, len(data) - last
    return data[:start] + bytes(byte ^ 0xFF for byte in data[start:end]) + data[end:]


@pytest.mark.parametrize(("first", "last"), [(8, 4), (4, 0)], ids=["checksum", "length"])
def test_gzip_data_whose_checksum_or_length_is_wrong_is_one_failed_row(
    tmp_path: Path, reader: str, first: int, last: int
) -> None:
    """Every record was decompressed and read before the member's last bytes were."""
    data = _last_bytes_changed(_all_sites_gzip(), first, last)
    result = _rows(_written(tmp_path, "wrong", data))
    assert result.exit_code == 1
    assert result.stdout.count("\n") == 2
    assert "the gzip data is damaged" in result.stdout


def _members(lines_in_first: int) -> tuple[bytes, bytes]:
    """The all-sites VCF as a gzip file of two members, the first holding that many
    lines, and the first member alone."""
    lines = _all_sites().splitlines(keepends=True)
    first = gzip.compress("".join(lines[:lines_in_first]).encode())
    return first + gzip.compress("".join(lines[lines_in_first:]).encode()), first


ENDS_EARLY = "the gzip data ends early (the file is cut short)"


@pytest.mark.parametrize(
    ("into_second", "words"),
    [
        # one byte is not the two every member starts with
        (1, "the gzip data has bytes after the compressed data"),
        (2, ENDS_EARLY),
        (10, ENDS_EARLY),
        (500, ENDS_EARLY),
        (-8, ENDS_EARLY),
        (-1, ENDS_EARLY),
    ],
)
def test_a_file_of_two_members_cut_in_the_second_is_one_failed_row(
    tmp_path: Path, reader: str, into_second: int, words: str
) -> None:
    both, first = _members(8000)
    end = len(first) + into_second if into_second > 0 else len(both) + into_second
    result = _rows(_written(tmp_path, "second", both[:end]))
    assert result.exit_code == 1
    assert result.stdout.count("\n") == 2
    assert words in result.stdout


def test_a_file_cut_between_two_members_reads_as_the_first_member(
    tmp_path: Path, reader: str
) -> None:
    """Nothing in gzip data says how many members there should be, so a file cut exactly
    where one member ends and the next would begin is a whole gzip file to every tool
    (``gzip -t`` passes it), and eveHap reads it as the shorter VCF it holds
    (docs/inputs.md says so). bgzip ends a file with an empty block for this reason."""
    _, first = _members(8000)
    shorter = "".join(_all_sites().splitlines(keepends=True)[:8000])
    expected = _rows(_uncompressed(tmp_path, shorter)).stdout.replace("calls.vcf", NAME)
    assert _rows(_written(tmp_path, "between", first)).stdout == expected


def test_a_gzip_file_that_is_no_vcf_is_said_to_be_no_vcf(tmp_path: Path, reader: str) -> None:
    path = _directory(tmp_path, "junk") / NAME
    path.write_bytes(gzip.compress(b"garbage\n"))
    assert "not a VCF or BCF file" in _error(path)


def _bomb(tmp_path: Path, megabytes: int) -> Path:
    """Zero bytes, ``megabytes`` of them, compressed a thousandfold."""
    path = _directory(tmp_path, "bomb") / NAME
    with gzip.open(path, "wb", compresslevel=1) as out:
        for _ in range(megabytes):
            out.write(bytes(1 << 20))
    return path


def test_a_gzip_bomb_is_said_to_be_no_vcf(tmp_path: Path) -> None:
    assert "not a VCF or BCF file" in _error(_bomb(tmp_path, 64))


# --- nothing is left behind ------------------------------------------------------------------


@pytest.mark.parametrize("spoil", [None, "cut"], ids=["read", "cut"])
def test_no_file_is_written(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, spoil: str | None
) -> None:
    """No decompressed copy: nothing in the temporary directory, nothing beside the file."""
    temporary = _directory(tmp_path, "tmp")
    monkeypatch.setenv("TMPDIR", str(temporary))
    monkeypatch.setattr("tempfile.tempdir", None)
    path = _gzipped(tmp_path, _text(2)) if spoil is None else _spoiled(tmp_path, spoil)
    _run(path, "classify", NAME, "-q")
    assert list(temporary.iterdir()) == []
    assert [entry.name for entry in path.parent.iterdir()] == [NAME]


def _open_descriptors() -> int:
    return len(os.listdir("/dev/fd"))


@pytest.mark.skipif(not os.path.isdir("/dev/fd"), reason="no /dev/fd to count in")
@pytest.mark.parametrize("spoil", [None, "cut", "damaged"], ids=["read", "cut", "damaged"])
def test_a_run_leaves_no_descriptor_open(tmp_path: Path, reader: str, spoil: str | None) -> None:
    path = _gzipped(tmp_path, _text(2)) if spoil is None else _spoiled(tmp_path, spoil)
    _run(path, "classify", NAME, "-q")  # what a first run opens and keeps is not counted
    before = _open_descriptors()
    for _ in range(5):
        _run(path, "classify", NAME, "-q")
    assert _open_descriptors() == before


#: What a gzip file may hold that is no VCF: pysam fails to open each
NOT_A_VCF = {
    "a gzip VCF": lambda: gzip.compress(_text(2).encode()),
    "zero bytes": lambda: bytes(5000),
    "a CRAM's first bytes": lambda: b"CRAM\x03\x00" + bytes(100),
    "a zip's first bytes": lambda: b"PK\x03\x04" + bytes(100),
    "text": lambda: b"hello\n" * 50,
}


@pytest.mark.skipif(not os.path.isdir("/dev/fd"), reason="no /dev/fd to count in")
@pytest.mark.parametrize("held", list(NOT_A_VCF))
def test_a_gzip_file_that_cannot_be_opened_leaves_no_descriptor_open(
    tmp_path: Path, reader: str, held: str
) -> None:
    """A run over many such files would otherwise run out of descriptors, and fail a
    sound file that came after them with "Too many open files"."""
    path = _written(tmp_path, "held", gzip.compress(NOT_A_VCF[held]()))
    _run(path, "classify", NAME, "-q")
    before = _open_descriptors()
    for _ in range(5):
        _run(path, "classify", NAME, "-q")
    assert _open_descriptors() == before


def test_the_file_is_named_as_given_to_what_reads_it(tmp_path: Path) -> None:
    path = _gzipped(tmp_path, _text(1))
    with vcf_records._open_vcf(str(path)) as vcf:
        assert os.fsdecode(vcf.filename) == str(path)


def test_a_reader_that_leaves_after_the_header_is_no_error(tmp_path: Path) -> None:
    """The sample list reads the header alone: closing the file then is no fault."""
    with vcf_records._open_vcf(str(_gzipped(tmp_path, _many_records()))) as vcf:
        assert list(vcf.header.samples) == ["S1", "S2"]


# --- gzip files htslib does not read through a descriptor ------------------------------------
#
# Each is one failed row in plain words and never a call (docs/inputs.md lists them). The
# files hold MANY samples, so that on 4 workers the workers read them too.

ON_WORKERS = pytest.mark.parametrize("workers", [1, 4])


def _named_member(text: bytes, name: bytes) -> bytes:
    """``text`` as a gzip member whose header holds the file name ``name`` (RFC 1952)."""
    deflate = zlib.compressobj(6, zlib.DEFLATED, -zlib.MAX_WBITS)
    body = deflate.compress(text) + deflate.flush()
    tail = zlib.crc32(text).to_bytes(4, "little") + len(text).to_bytes(4, "little")
    return b"\x1f\x8b\x08\x08" + bytes(6) + name + b"\x00" + body + tail


@functools.cache
def _many_gzip() -> bytes:
    return gzip.compress(_text(MANY).encode())


def _cut_bgzip_then_gzip(tmp_path: Path) -> bytes:
    """A bgzipped VCF that lost its end, compressed again with gzip: sound gzip data
    holding a cut file."""
    data = _bgzipped(tmp_path, _all_sites()).read_bytes()
    return gzip.compress(data[: len(data) // 2])


def _block_ends(bgzipped: bytes) -> list[int]:
    """Where each BGZF block of a bgzipped file ends (the SAM specification, 4.1: a
    block's size less one is the two bytes at its offset 16)."""
    ends: list[int] = []
    while (start := ends[-1] if ends else 0) < len(bgzipped):
        ends.append(start + int.from_bytes(bgzipped[start + 16 : start + 18], "little") + 1)
    return ends


def _bgzip_cut_between_blocks_then_gzip(tmp_path: Path, text: str) -> bytes:
    """A bgzipped VCF cut where one of its middle blocks ends, so that what is left is
    whole blocks without bgzip's empty last one, compressed again with gzip. Decompressed
    once it is sound blocks, and decompressed twice a VCF that stops early."""
    data = _bgzipped(tmp_path, text).read_bytes()
    ends = _block_ends(data)
    assert len(ends) >= 4  # two blocks of data at least, and the empty last one
    return gzip.compress(data[: ends[len(ends) // 2 - 1]])


def _gzip_without_its_last_member_then_gzip(tmp_path: Path) -> bytes:
    """The first of the all-sites VCF's two gzip members alone (a sound gzip file of
    half the VCF), compressed again with gzip."""
    _, first = _members(8000)
    return gzip.compress(first)


@functools.cache
def _many_in_blocks() -> str:
    """A VCF of MANY samples long enough for several BGZF blocks."""
    names = "".join(f"\tS{number}" for number in range(1, MANY + 1))
    cells = "\t1" * MANY
    records = "".join(
        f"chrM\t{position}\t.\tN\t{'ACGT'[position % 4]}\t.\tPASS\t.\tGT{cells}\n"
        for position in range(1, 201)
    )
    return HEADER + names + "\n" + records


REFUSED = {
    "zero bytes after": (
        lambda tmp_path: _many_gzip() + bytes(512),
        "the gzip data is followed by zero bytes",
    ),
    "gzipped twice": (
        lambda tmp_path: gzip.compress(_many_gzip()),
        "the VCF is compressed with gzip twice",
    ),
    "a cut bgzip file gzipped": (_cut_bgzip_then_gzip, "the VCF is compressed with gzip twice"),
    "a bgzip file cut between blocks, gzipped": (
        lambda tmp_path: _bgzip_cut_between_blocks_then_gzip(tmp_path, _all_sites()),
        "the VCF is compressed with gzip twice",
    ),
    "a bgzip file of many samples cut between blocks, gzipped": (
        lambda tmp_path: _bgzip_cut_between_blocks_then_gzip(tmp_path, _many_in_blocks()),
        "the VCF is compressed with gzip twice",
    ),
    "a gzip file without its last member, gzipped": (
        _gzip_without_its_last_member_then_gzip,
        "the VCF is compressed with gzip twice",
    ),
    "a header of 3,000 bytes": (
        lambda tmp_path: _named_member(_text(MANY).encode(), b"n" * 3000),
        "not a VCF or BCF file",
    ),
}


@pytest.mark.parametrize("kind", list(REFUSED))
@ON_WORKERS
def test_a_gzip_file_htslib_does_not_read_is_one_failed_row_in_plain_words(
    tmp_path: Path, reader: str, kind: str, workers: int
) -> None:
    make, words = REFUSED[kind]
    result = _classify(_written(tmp_path, "refused", make(tmp_path)), workers)
    assert result.exit_code == 1
    assert result.stdout.count("\n") == 2  # the header and the one failed row
    assert words in result.stdout
    assert BUG_HINT not in result.output


def test_a_file_gzipped_twice_is_told_to_decompress_it_once(tmp_path: Path, reader: str) -> None:
    path = _written(tmp_path, "twice", gzip.compress(_many_gzip()))
    assert f"decompress it once (gzip -dc {NAME} > once.vcf.gz)" in _error(path)


@pytest.mark.parametrize("kind", ["gzipped twice", "a bgzip file cut between blocks, gzipped"])
def test_info_gives_no_samples_of_a_file_gzipped_twice(tmp_path: Path, kind: str) -> None:
    path = _written(tmp_path, "refused", REFUSED[kind][0](tmp_path))
    result = _run(path, "info", NAME)
    assert "the VCF is compressed with gzip twice" in result.output
    assert "Samples:" not in result.output


def test_an_empty_last_member_is_not_taken_for_zero_bytes_after_the_data(
    tmp_path: Path, reader: str
) -> None:
    """A sound gzip file whose last member is empty ends with nine zero bytes (the end of
    its empty data, its checksum and its length). When the VCF in it is refused for a
    reason of its own, here a REF that is not the rCRS's, the row says that reason."""
    text = _text(1).replace("\t263\t.\tA\tG", "\t263\t.\tC\tG")
    path = _written(tmp_path, "empty-last", gzip.compress(text.encode()) + gzip.compress(b""))
    assert gzip.compress(b"").endswith(bytes(9))
    assert "was not called against rCRS" in _classify(path).stdout


def test_zero_bytes_after_a_large_file_are_said_too(tmp_path: Path, reader: str) -> None:
    """htslib reads every record of this one before it meets the zeros."""
    result = _rows(_written(tmp_path, "padded", _all_sites_gzip() + bytes(4096)))
    assert result.exit_code == 1
    assert result.stdout.count("\n") == 2
    assert "the gzip data is followed by zero bytes" in result.stdout


SOUND = {
    "an empty last member": lambda: _many_gzip() + gzip.compress(b""),
    "an empty member between two": lambda: (
        gzip.compress(_text(MANY)[:200].encode())
        + gzip.compress(b"")
        + gzip.compress(_text(MANY)[200:].encode())
    ),
    "a file name of 1,500 bytes in the header": lambda: _named_member(
        _text(MANY).encode(), b"n" * 1500
    ),
}


@pytest.mark.parametrize("kind", list(SOUND))
def test_a_sound_gzip_file_of_an_unusual_make_gives_the_bgzipped_copys_rows(
    tmp_path: Path, reader: str, kind: str
) -> None:
    expected = _classify(_bgzipped(tmp_path, _text(MANY))).stdout
    assert _classify(_written(tmp_path, "sound", SOUND[kind]())).stdout == expected


# --- a read that failed is said again when pysam closes the file ------------------------------

#: pysam (0.23 on) raises TypeError from ``close()`` after a read through a descriptor
#: failed. No file or read error was found that shows only there, so here every close
#: of a VCF opened from a descriptor does, in every process of the run (a ``sitecustomize`` module, which
#: each interpreter imports as it starts; workers import nothing of the command's own)
_CLOSE_FAILS = """
import pysam

class _ClosesBadly(pysam.VariantFile):
    def close(self):
        super().close()
        if isinstance(self.filename, int):
            raise TypeError("expected bytes, int found")

pysam.VariantFile = _ClosesBadly
"""


def _run_where_close_fails(
    tmp_path: Path, path: Path, reader: str, workers: int
) -> subprocess.CompletedProcess[str]:
    site = _directory(tmp_path, "site")
    (site / "sitecustomize.py").write_text(_CLOSE_FAILS)
    command = [sys.executable, "-m", "evehap.cli", "classify", path.name, "--tree-type", "rcrs"]
    paths = os.pathsep.join([str(site), str(Path(__file__).parent.parent)])
    return subprocess.run(
        [*command, "-q", "--workers", str(workers)],
        cwd=path.parent,
        env={**os.environ, ENGINE_ENV: reader, "PYTHONPATH": paths},
        capture_output=True,
        text=True,
        timeout=300,
    )


@ON_WORKERS
@pytest.mark.parametrize("engine", ENGINES)
def test_a_failed_read_said_at_close_is_one_failed_row_and_not_a_bug(
    tmp_path: Path, engine: str, workers: int
) -> None:
    path = _gzipped(tmp_path, _text(MANY))
    result = _run_where_close_fails(tmp_path, path, engine, workers)
    assert result.returncode == 1
    assert result.stdout.count("\n") == 2
    assert "a VCF record cannot be read" in result.stdout
    assert BUG_HINT not in result.stdout + result.stderr


@ON_WORKERS
def test_the_close_that_fails_is_only_that_of_a_gzip_file(tmp_path: Path, workers: int) -> None:
    """The control: the bgzipped copy, opened by its path, is called in the same run."""
    path = _bgzipped(tmp_path, _text(MANY))
    result = _run_where_close_fails(tmp_path, path, ENGINES[0], workers)
    assert result.returncode == 0
    assert result.stdout.count("\n") == MANY + 1


# --- telling gzip from bgzip -----------------------------------------------------------------


def _member(extra: bytes) -> bytes:
    """The start of a gzip member whose extra field is ``extra`` (RFC 1952), its other
    bytes as bgzip writes them: htslib knows bgzip's empty last block by its bytes."""
    start = b"\x1f\x8b\x08\x04" + bytes(5) + b"\xff"
    return start + len(extra).to_bytes(2, "little") + extra


BGZF = b"BC\x02\x00\x1b\x00"
OTHER = b"XY\x03\x00abc"


def _block(text: bytes, layout: str) -> bytes:
    """``text`` as one whole gzip member with an extra field: BGZF's subfield, holding
    the block's true size, alone (``bc``, what bgzip writes), after another subfield
    (``other-bc``) or before one (``bc-other``)."""
    deflate = zlib.compressobj(6, zlib.DEFLATED, -zlib.MAX_WBITS)
    body = deflate.compress(text) + deflate.flush()
    length = {"bc": 6, "other-bc": 6 + len(OTHER), "bc-other": 6 + len(OTHER)}[layout]
    size = GZIP_EXTRA_AT + length + len(body) + 8
    subfield = b"BC\x02\x00" + (size - 1).to_bytes(2, "little")
    extra = {"bc": subfield, "other-bc": OTHER + subfield, "bc-other": subfield + OTHER}[layout]
    tail = zlib.crc32(text).to_bytes(4, "little") + len(text).to_bytes(4, "little")
    return _member(extra) + body + tail


def _blocks(tmp_path: Path, layout: str) -> Path:
    """A VCF as one block of ``layout`` and bgzip's empty last block."""
    path = _directory(tmp_path, layout) / NAME
    path.write_bytes(_block(_text(2).encode(), layout) + _block(b"", "bc"))
    return path


def test_a_file_gzip_wrote_is_plain_gzip(tmp_path: Path) -> None:
    assert is_plain_gzip(str(_gzipped(tmp_path, _text(1))))


def test_a_file_bgzip_wrote_is_not_plain_gzip(tmp_path: Path) -> None:
    assert not is_plain_gzip(str(_bgzipped(tmp_path, _text(1))))


def test_a_text_file_is_not_plain_gzip(tmp_path: Path) -> None:
    assert not is_plain_gzip(str(_uncompressed(tmp_path, _text(1))))


def test_a_file_that_is_not_there_is_not_plain_gzip(tmp_path: Path) -> None:
    assert not is_plain_gzip(str(tmp_path / "none.vcf.gz"))


def test_a_gzip_member_with_another_extra_field_is_plain_gzip(tmp_path: Path) -> None:
    path = tmp_path / "other.gz"
    path.write_bytes(_member(OTHER))
    assert is_plain_gzip(str(path))


def test_a_block_with_another_subfield_before_bgzfs_is_plain_gzip(tmp_path: Path) -> None:
    """htslib takes a member for a BGZF block only if BGZF's subfield is the first of
    its extra field (pysam 0.24.1 refuses this file as it refuses one gzip wrote)."""
    assert is_plain_gzip(str(_blocks(tmp_path, "other-bc")))


def test_a_block_with_another_subfield_after_bgzfs_is_not_plain_gzip(tmp_path: Path) -> None:
    assert not is_plain_gzip(str(_blocks(tmp_path, "bc-other")))


def test_the_hand_made_block_is_what_htslib_reads_as_bgzf(tmp_path: Path) -> None:
    """The blocks these tests make by hand are BGZF to htslib when laid out as bgzip's."""
    with pysam.VariantFile(str(_blocks(tmp_path, "bc"))) as vcf:
        assert vcf.compression == "BGZF"


@pytest.mark.parametrize("layout", ["other-bc", "bc-other"])
def test_a_block_with_another_subfield_gives_the_bgzipped_copys_rows(
    tmp_path: Path, reader: str, layout: str
) -> None:
    """Whichever way htslib takes the file, it is read: not "a bug in eveHap"."""
    expected = _classify(_bgzipped(tmp_path, _text(2))).stdout
    assert _classify(_blocks(tmp_path, layout)).stdout == expected


# --- the text read again when pysam refuses a file ---------------------------------------------


def test_damaged_gzip_data_has_no_record_fault_found(tmp_path: Path) -> None:
    """zlib's error for damaged data ends the search for a record's fault as the end of
    cut data does: no fault is named rather than an error raised. The first byte of the
    compressed data is made a block of a type that does not exist."""
    data = gzip.compress(_text(2).encode())
    path = tmp_path / "damaged.vcf.gz"
    path.write_bytes(data[:GZIP_FIXED_BYTES] + b"\xff" + data[GZIP_FIXED_BYTES + 1 :])
    with pytest.raises(zlib.error):
        gzip.open(path).read()
    assert record_fault(str(path)) is None


def test_a_line_longer_than_any_header_is_not_held_in_memory(tmp_path: Path) -> None:
    """A file of 256 MiB with no line end (a gzip bomb) is read for its sample names
    when pysam refuses it: the names are not looked for past ``LINE_LIMIT``."""
    path = _bomb(tmp_path, 256)
    tracemalloc.start()
    try:
        names = vcf_records._duplicated_samples(str(path))
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert names == []
    assert peak < 4 * LINE_LIMIT


def test_a_sample_named_twice_on_a_long_header_line_is_still_found(tmp_path: Path) -> None:
    names = "\t".join(f"S{number}" for number in range(100_000))
    path = tmp_path / "twice.vcf"
    path.write_text(HEADER + "\t" + names + "\tS7\n")
    assert vcf_records._duplicated_samples(str(path)) == ["S7"]
