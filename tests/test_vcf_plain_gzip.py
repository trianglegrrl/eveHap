"""A VCF compressed with plain gzip is read as its bgzipped copy is (TASKS.md B26).

htslib reads a compressed VCF by seeking only in BGZF blocks, which ``bgzip`` writes and
``gzip`` does not, and pysam (0.24.1) refuses a gzip file when it opens it: a ``.vcf.gz``
made with ``gzip`` got one failed row saying "unexpected error NotImplementedError: seek
not implemented in files compressed by method 1 (a bug in eveHap; ...)". The owner ruled
that it is to be read (2027-01-02). It is decompressed into a pipe by a process of its own
as pysam reads it, so nothing is written to disk and nothing is held in memory.

What is expected of a gzip file is what the same VCF gives bgzipped and uncompressed: the
same bytes on stdout. Damaged gzip data is one failed row that says what is wrong with it.
"""

from __future__ import annotations

import functools
import gzip
import os
import signal
import subprocess
import sys
import time
import tracemalloc
import zlib
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner, Result

from evehap.adapters import vcf_gunzip, vcf_records
from evehap.adapters.vcf_switch import ENGINE_ENV, ENGINES
from evehap.adapters.vcf_text import GZIP_EXTRA_AT, LINE_LIMIT, is_plain_gzip, record_fault
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError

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


def test_an_error_names_the_file_and_not_the_pipe(tmp_path: Path, reader: str) -> None:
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


def test_gzip_data_cut_where_a_record_ends_is_still_an_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The text before the cut can be a VCF that reads well, with fewer records: the
    decompressing process is made to write one whole and then report a cut."""
    whole_then_cut = (
        "import sys\n"
        f"sys.stdout.write({_text(2)!r})\n"
        "sys.stdout.flush()\n"
        "sys.stderr.write('EOFError\\ncut')\n"
        f"sys.exit({vcf_gunzip.FAULT})\n"
    )
    monkeypatch.setattr(vcf_gunzip, "_DECOMPRESS", whole_then_cut)
    assert "the gzip data ends early" in _error(_gzipped(tmp_path, _text(2)))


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


def test_a_gzip_bomb_is_not_decompressed_past_what_is_read(tmp_path: Path) -> None:
    """Half a gigabyte would take seconds to decompress: the reader takes its first
    megabyte and goes, and the decompressing process goes with it."""
    path = _bomb(tmp_path, 512)
    started = time.monotonic()
    with vcf_gunzip.gunzipped(str(path)) as stream:
        taken = os.read(stream.fileno(), 1 << 16)
    assert len(taken) > 0
    assert time.monotonic() - started < 1.5


# --- nothing is left behind ------------------------------------------------------------------


@pytest.fixture
def started(monkeypatch: pytest.MonkeyPatch) -> list[subprocess.Popen[bytes]]:
    """Every decompressing process started during the test."""
    processes: list[subprocess.Popen[bytes]] = []
    popen = subprocess.Popen

    def recorded(*args: object, **kwargs: object) -> subprocess.Popen[bytes]:
        process: subprocess.Popen[bytes] = popen(*args, **kwargs)  # type: ignore[call-overload]
        processes.append(process)
        return process

    monkeypatch.setattr(vcf_gunzip.subprocess, "Popen", recorded)
    return processes


def _left_running(processes: list[subprocess.Popen[bytes]]) -> list[int]:
    return [process.pid for process in processes if process.poll() is None]


def test_every_decompressing_process_has_ended_after_a_run(
    tmp_path: Path, started: list[subprocess.Popen[bytes]]
) -> None:
    _classify(_gzipped(tmp_path, _text(2)))
    assert len(started) >= 2  # the sample list, then the records
    assert _left_running(started) == []


def test_every_decompressing_process_has_ended_after_an_error(
    tmp_path: Path, started: list[subprocess.Popen[bytes]]
) -> None:
    _error(_spoiled(tmp_path, "cut"))
    assert len(started) >= 1
    assert _left_running(started) == []


def test_the_decompressing_process_ends_when_the_read_is_interrupted(
    tmp_path: Path, started: list[subprocess.Popen[bytes]]
) -> None:
    """Ctrl-C while the file is open: KeyboardInterrupt leaves through ``_open_vcf``."""
    with pytest.raises(KeyboardInterrupt):
        with vcf_records._open_vcf(str(_gzipped(tmp_path, _many_records()))):
            assert _left_running(started) != []  # more text than a pipe holds
            raise KeyboardInterrupt
    assert len(started) == 1
    assert _left_running(started) == []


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


def test_the_file_is_named_as_given_to_what_reads_it(tmp_path: Path) -> None:
    path = _gzipped(tmp_path, _text(1))
    with vcf_records._open_vcf(str(path)) as vcf:
        assert os.fsdecode(vcf.filename) == str(path)


def test_without_a_python_to_run_the_file_is_refused_with_what_to_do(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An embedded interpreter has no ``sys.executable`` to decompress with."""
    monkeypatch.setattr(vcf_gunzip.sys, "executable", "")
    with pytest.raises(InputError, match=r"bgzip > bgzipped\.vcf\.gz"):
        with vcf_records._open_vcf(str(_gzipped(tmp_path, _text(1)))):
            pass


# --- a decompressing process that does not end well ------------------------------------------
#
# The text a process wrote before it died is a VCF that may read well, with fewer records:
# only a process that ended with status 0 wrote the whole file (TASKS.md B26).

#: What the process runs in place of ``vcf_gunzip._DECOMPRESS``: each writes a whole,
#: sound VCF of MANY samples first, so that a run that trusted the text would call them
_WRITES = "import os, signal, sys\nsys.stdout.write({text!r})\nsys.stdout.flush()\n"
ENDINGS = {
    "SIGKILL": (
        "os.kill(os.getpid(), signal.SIGKILL)\n",
        "could not be decompressed (the decompressing process was ended by SIGKILL)",
    ),
    "SIGTERM": (
        "os.kill(os.getpid(), signal.SIGTERM)\n",
        "could not be decompressed (the decompressing process was ended by SIGTERM)",
    ),
    "status 1": (
        "sys.exit(1)\n",
        "could not be decompressed (the decompressing process ended with status 1)",
    ),
    "status 3, nothing said": (
        f"sys.exit({vcf_gunzip.FAULT})\n",
        f"could not be decompressed (the decompressing process ended with status "
        f"{vcf_gunzip.FAULT})",
    ),
    "a closed pipe claimed": (
        f"sys.exit({vcf_gunzip.READER_LEFT})\n",
        f"could not be decompressed (the decompressing process ended with status "
        f"{vcf_gunzip.READER_LEFT})",
    ),
}
#: Before the process's own code: the file opens, gives the VCF and then cannot be read
_UNREADABLE = """
import gzip
class _Fails:
    def __init__(self):
        self.text = [{text!r}.encode()]
    def __enter__(self):
        return self
    def __exit__(self, *error):
        return False
    def read(self, size=-1):
        if self.text:
            return self.text.pop()
        raise OSError(5, "Input/output error")
gzip.open = lambda *args, **kwargs: _Fails()
"""


def _decompress_script(ending: str) -> str:
    if ending == "unreadable":
        return _UNREADABLE.format(text=_text(MANY)) + vcf_gunzip._DECOMPRESS
    return _WRITES.format(text=_text(MANY)) + ENDINGS[ending][0]


def _words(ending: str) -> str:
    if ending == "unreadable":
        return "could not be read to its end (Input/output error)"
    return ENDINGS[ending][1]


def _run_with_process(
    tmp_path: Path, script: str, reader: str = ENGINES[0], workers: int = 1, cut: bool = False
) -> subprocess.CompletedProcess[str]:
    """``evehap classify`` on a gzip VCF in a process of its own, where every
    decompressing process runs ``script``: the workers' too, which import nothing of the
    command's own, so the change is made by a ``sitecustomize`` module that each
    interpreter imports as it starts (the decompressing process, run with ``-I``, does
    not). With ``cut`` the file itself is cut gzip data, so that a process that read it
    and not ``script``'s text would fail."""
    path = _gzipped(tmp_path, _text(MANY))
    if cut:
        path.write_bytes(path.read_bytes()[:-20])
    site = _directory(tmp_path, "site")
    (site / "sitecustomize.py").write_text(
        f"from evehap.adapters import vcf_gunzip\nvcf_gunzip._DECOMPRESS = {script!r}\n"
    )
    command = [sys.executable, "-m", "evehap.cli", "classify", NAME, "--tree-type", "rcrs", "-q"]
    paths = os.pathsep.join([str(site), str(Path(__file__).parent.parent)])
    return subprocess.run(
        [*command, "--workers", str(workers)],
        cwd=path.parent,
        env={**os.environ, ENGINE_ENV: reader, "PYTHONPATH": paths},
        capture_output=True,
        text=True,
        timeout=300,
    )


BAD_ENDS = pytest.mark.parametrize("ending", [*ENDINGS, "unreadable"])
ON_WORKERS = pytest.mark.parametrize("workers", [1, 4])


@BAD_ENDS
@ON_WORKERS
@pytest.mark.parametrize("engine", ENGINES)
def test_a_process_that_ends_badly_after_a_whole_vcf_gives_no_call(
    tmp_path: Path, ending: str, engine: str, workers: int
) -> None:
    result = _run_with_process(tmp_path, _decompress_script(ending), engine, workers)
    assert result.returncode == 1
    assert result.stdout.count("\n") == 2  # the header and the one failed row
    assert _words(ending) in result.stdout


@ON_WORKERS
def test_the_whole_vcf_those_processes_write_is_called_when_one_ends_well(
    tmp_path: Path, workers: int
) -> None:
    """The control: the same text from a process that exits 0 is MANY calls, and it is
    that text every process of the run reads, since the file itself is cut."""
    script = _WRITES.format(text=_text(MANY))
    result = _run_with_process(tmp_path, script, workers=workers, cut=True)
    assert result.returncode == 0
    assert result.stdout.count("\n") == MANY + 1


@pytest.mark.parametrize("sent", [signal.SIGKILL, signal.SIGTERM])
def test_a_process_killed_from_outside_while_the_pipe_is_full_is_an_error(
    tmp_path: Path, started: list[subprocess.Popen[bytes]], sent: signal.Signals
) -> None:
    """The process holds more text than the pipe takes when it is killed, as the
    kernel kills one for memory: what was read of it is not a file read whole."""
    with pytest.raises(InputError, match=f"was ended by {sent.name}"):
        with vcf_records._open_vcf(str(_gzipped(tmp_path, _many_records()))) as vcf:
            time.sleep(0.5)  # the pipe fills
            started[0].send_signal(sent)
            started[0].wait()
            for _ in vcf:
                pass


def test_a_reader_that_leaves_early_is_no_error(
    tmp_path: Path, started: list[subprocess.Popen[bytes]]
) -> None:
    """Only the header is read (as the sample list is): the process is stopped, and that
    is neither a fault nor a file read whole."""
    with vcf_records._open_vcf(str(_gzipped(tmp_path, _many_records()))) as vcf:
        assert list(vcf.header.samples) == ["S1", "S2"]
    assert _left_running(started) == []


def test_a_fault_the_process_names_wrongly_is_still_an_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The fault's exit code with a name that is none of gzip's errors."""
    script = f"import sys\nsys.stderr.write('Surprise\\nwords')\nsys.exit({vcf_gunzip.FAULT})\n"
    monkeypatch.setattr(vcf_gunzip, "_DECOMPRESS", script)
    assert "could not be decompressed" in _error(_gzipped(tmp_path, _text(2)))


def test_the_process_is_not_in_the_runs_process_group(
    tmp_path: Path, started: list[subprocess.Popen[bytes]]
) -> None:
    """Ctrl-C goes to the run's process group: the run ends the process itself on its
    way out, so a process the signal killed first is never taken for a fault."""
    with vcf_records._open_vcf(str(_gzipped(tmp_path, _many_records()))):
        assert os.getpgid(started[0].pid) != os.getpgid(0)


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
