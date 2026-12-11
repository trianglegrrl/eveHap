"""A FASTA compressed with gzip or bgzip is read as the plain file is (TASKS.md H8).

Each case is classified twice, from the plain file and from its compressed copy; the
rows, the exit code and stderr must be the same but for the input path. A compressed
file is told by its first bytes, so a ``.fa.gz``, a BGZF ``.fasta.gz`` and a ``.gz``
whose name says nothing all read alike. A huge record in a compressed file is refused
while it is decompressed, a piece at a time, as in a plain one (TASKS.md B5); a
truncated or damaged one is a failed row saying so.
"""

from __future__ import annotations

import gzip
import json
import random
import tracemalloc
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pysam
import pytest
from click.testing import CliRunner, Result

from evehap.adapters import fasta_reading
from evehap.adapters.fasta import NO_SAMPLES
from evehap.adapters.fasta_placement import reverse_complement
from evehap.adapters.fasta_reading import _records
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError
from evehap.exit_codes import EXIT_INPUT_FAILED
from evehap.formats import detect_format
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta

J1C2 = haplotype("rcrs", "J1c2").sequence()
U5A = haplotype("rcrs", "U5a1").sequence()
L2A = haplotype("rcrs", "L2a1").sequence()
#: Bases from where a rotated record starts (it runs across the origin)
ROTATION = 9_000
#: The bound on a record's bases set for the oversized case, and that record's length
SMALL_BOUND = 20_000
OVERSIZED = "ACGT" * 10_000


def _unrelated(length: int) -> str:
    rng = random.Random(7)
    return "".join(rng.choice("ACGT") for _ in range(length))


#: (id, sequence) records of each FASTA case the plain tests cover
CASES: dict[str, list[tuple[str, str]]] = {
    "one-record": [("J1c2_sample", J1C2)],
    "many-records-in-file-order": [("u5", U5A), ("j1", J1C2), ("l2", L2A)],
    "rotated": [("rotated", J1C2[ROTATION:] + J1C2[:ROTATION])],
    "reverse-complemented": [("turned", reverse_complement(J1C2))],
    "fragments": [("front", J1C2[2_000:6_000]), ("back", J1C2[9_000:14_000])],
    "n-masked": [("masked", J1C2[:5_000] + "N" * 1_500 + J1C2[6_500:])],
    "unrelated-record": [("random", _unrelated(len(J1C2))), ("j1", J1C2)],
    "oversized-record": [("chr1", OVERSIZED), ("j1", J1C2)],
}


def _gzip(plain: Path, compressed: Path) -> Path:
    compressed.write_bytes(gzip.compress(plain.read_bytes()))
    return compressed


def _bgzip(plain: Path, compressed: Path) -> Path:
    pysam.tabix_compress(str(plain), str(compressed), force=True)
    return compressed


COMPRESSORS: dict[str, Callable[[Path, Path], Path]] = {"gzip": _gzip, "bgzip": _bgzip}


def _run(*paths: Path, output_format: str = "json") -> Result:
    args = ["classify", *map(str, paths), "--tree-type", "rcrs", "-q"]
    return CliRunner().invoke(main, [*args, "--output-format", output_format])


def _json_rows(result: Result) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = json.loads(result.stdout)
    return rows


def _without_input(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return [{key: value for key, value in row.items() if key != "input"} for row in rows]


def _rows_of(result: Result, path: Path, shown_as: Path) -> list[dict[str, Any]]:
    """The rows of ``path``, with ``path`` written as ``shown_as`` wherever it appears."""
    rows = [row for row in _json_rows(result) if row["input"] == str(path)]
    return _without_input(json.loads(json.dumps(rows).replace(str(path), str(shown_as))))


def _stderr_of(result: Result, path: Path, shown_as: Path) -> list[str]:
    """The stderr lines naming ``path``, with it written as ``shown_as``."""
    lines = [line for line in result.stderr.splitlines() if str(path) in line]
    return [line.replace(str(path), str(shown_as)) for line in lines]


def _shows(case: str, rows: list[dict[str, Any]], stderr: list[str]) -> None:
    """What each case's plain rows show, so that the comparison covers calls, warnings,
    notes and refusals."""
    calls = [row["haplogroup"] for row in rows]
    expected = {
        "one-record": lambda: calls == ["J1c2"],
        "many-records-in-file-order": lambda: calls == ["U5a1", "J1c2", "L2a1"],
        "rotated": lambda: "ROTATED" in rows[0]["warnings"],
        "reverse-complemented": lambda: "REVERSE_COMPLEMENTED" in rows[0]["warnings"],
        "fragments": lambda: any("look like fragments" in line for line in stderr),
        "n-masked": lambda: calls == ["J1c2"],
        "unrelated-record": lambda: "does not look like human mtDNA" in rows[0]["error"],
        "oversized-record": lambda: f"{SMALL_BOUND:,}" in rows[0]["error"],
    }
    assert expected[case](), f"{case}: {rows} {stderr}"


@pytest.mark.parametrize("case", sorted(CASES))
def test_gzip_and_bgzip_give_the_plain_files_rows(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, case: str
) -> None:
    """The plain file and its gzip and BGZF copies, classified in one run."""
    if case == "oversized-record":
        monkeypatch.setattr(fasta_reading, "MAX_RECORD_BASES", SMALL_BOUND)
    plain = write_fasta(tmp_path / "s.fasta", CASES[case])
    copies = [
        compress(plain, tmp_path / f"s.{name}.fasta.gz") for name, compress in COMPRESSORS.items()
    ]
    result = _run(plain, *copies)
    plain_rows, plain_stderr = _rows_of(result, plain, plain), _stderr_of(result, plain, plain)
    _shows(case, plain_rows, plain_stderr)
    for copy in copies:
        assert _rows_of(result, copy, plain) == plain_rows, copy.name
        assert _stderr_of(result, copy, plain) == plain_stderr, copy.name


def test_a_compressed_fasta_gives_the_plain_files_tsv(tmp_path: Path) -> None:
    plain = write_fasta(tmp_path / "s.fasta", CASES["one-record"])
    compressed = _bgzip(plain, tmp_path / "s.fa.gz")
    plain_lines = _run(plain, output_format="tsv").stdout.splitlines()
    compressed_lines = _run(compressed, output_format="tsv").stdout.splitlines()
    assert [line.split("\t", 1)[1] for line in compressed_lines] == [
        line.split("\t", 1)[1] for line in plain_lines
    ]


#: Records enough for a BGZF file of several blocks (a block holds at most 64 KiB)
BLOCKS_OF_RECORDS = 10


def test_a_bgzf_file_of_several_blocks_holds_the_plain_files_records(tmp_path: Path) -> None:
    records = [(f"s{i}", J1C2) for i in range(BLOCKS_OF_RECORDS)]
    plain = write_fasta(tmp_path / "s.fasta", records)
    compressed = _bgzip(plain, tmp_path / "s.fasta.gz")
    with pysam.BGZFile(str(compressed), "rb", index=None) as handle:  # BGZF, read as BGZF
        assert handle.read().startswith(b">s0\n")
    assert list(_records(str(compressed))) == list(_records(str(plain)))


def test_a_gzipped_fasta_is_classified_end_to_end(tmp_path: Path) -> None:
    plain = write_fasta(tmp_path / "plain.fasta", CASES["one-record"])
    rows = _json_rows(_run(_gzip(plain, tmp_path / "s.fa.gz")))
    assert [(row["sample_id"], row["haplogroup"]) for row in rows] == [("J1c2_sample", "J1c2")]


@pytest.mark.parametrize(
    "name",
    ["s.fasta.gz", "s.fa.gz", "s.fna.gz", "s.fas.gz", "s.fsa.gz", "S.FASTA.GZ", "s.gz", "reads"],
)
@pytest.mark.parametrize("compressor", sorted(COMPRESSORS))
def test_every_fasta_name_and_one_told_by_content_is_read(
    tmp_path: Path, name: str, compressor: str
) -> None:
    """A FASTA name is taken at its word; a ``.gz`` or a name without an extension is
    told by its decompressed content (TASKS.md B8)."""
    plain = write_fasta(tmp_path / "plain.fasta", CASES["many-records-in-file-order"])
    compressed = COMPRESSORS[compressor](plain, tmp_path / name)
    assert detect_format(str(compressed)) == "fasta"
    assert list(_records(str(compressed))) == list(_records(str(plain)))


def test_a_compressed_file_that_is_not_fasta_is_refused_as_the_plain_one_is(
    tmp_path: Path,
) -> None:
    plain = tmp_path / "notes.fa"
    plain.write_text("sample\tJ1c2\nanother\tH2a2a1\n")
    compressed = _gzip(plain, tmp_path / "notes.fa.gz")
    result = _run(plain, compressed)
    assert result.exit_code == EXIT_INPUT_FAILED
    assert _rows_of(result, compressed, plain) == _rows_of(result, plain, plain)
    assert (
        _rows_of(result, plain, plain)[0]["error"] == f"No samples found in {plain}: {NO_SAMPLES}"
    )


def _truncated(data: bytes) -> bytes:
    return data[: len(data) // 2]


def _damaged(data: bytes) -> bytes:
    middle = len(data) // 2
    return data[:middle] + bytes(b ^ 0xFF for b in data[middle : middle + 64]) + data[middle + 64 :]


def _trailing(data: bytes) -> bytes:
    return data + b"not gzip"


#: How each spoiled file is described, after "the gzip data "
SPOILED = {
    "truncated": (_truncated, "ends early (the file is cut short)"),
    "damaged": (_damaged, "is damaged"),
    "trailing-bytes": (_trailing, "has bytes after the compressed data"),
}


def _spoiled(tmp_path: Path, how: str, name: str = "s.fasta.gz") -> Path:
    plain = write_fasta(tmp_path / "s.fasta", CASES["many-records-in-file-order"])
    path = tmp_path / name
    path.write_bytes(SPOILED[how][0](gzip.compress(plain.read_bytes())))
    return path


@pytest.mark.parametrize("how", sorted(SPOILED))
def test_a_spoiled_gzip_fasta_says_what_is_wrong_and_what_to_do(tmp_path: Path, how: str) -> None:
    path = _spoiled(tmp_path, how)
    with pytest.raises(InputError) as raised:
        list(_records(str(path)))
    assert str(raised.value) == (
        f"{path}: the gzip data {SPOILED[how][1]}; check it with gzip -t {path}, then "
        "download or compress the FASTA again"
    )


def test_a_truncated_gzip_fasta_is_one_failed_row(tmp_path: Path) -> None:
    """Named ``reads.gz``, it is told by the part that decompresses, and its row says
    it ends early (it said "Cannot detect format")."""
    path = _spoiled(tmp_path, "truncated", name="reads.gz")
    result = _run(path)
    rows = _json_rows(result)
    assert result.exit_code == EXIT_INPUT_FAILED
    assert [(row["sample_id"], row["status"]) for row in rows] == [(None, "error")]
    assert rows[0]["error"].startswith(f"{path}: the gzip data ends early")


def test_a_truncated_gzip_head_is_sniffed_from_what_decompresses(tmp_path: Path) -> None:
    path = _spoiled(tmp_path, "truncated", name="reads.gz")
    assert detect_format(str(path)) == "fasta"


# The memory bound of TASKS.md B5 holds for a compressed file: the decompressed bases
# are read a piece at a time, so a small file that expands to a huge record (a gzip
# bomb) is refused without holding what it expands to. The bound is lowered to keep
# the test fast; the measure scales with it.

BOMB_BOUND = 1_000_000
BOMB_BASES = 2 * BOMB_BOUND
#: Peak memory allowed while reading it: the bases kept up to the bound and the read and
#: decompression buffers, under what it expands to
PEAK_BYTES = 1_600_000
#: A compressed size far under what the file expands to
BOMB_COMPRESSED_BYTES = 100_000


def test_a_gzip_bomb_is_refused_without_holding_what_it_expands_to(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(fasta_reading, "MAX_RECORD_BASES", BOMB_BOUND)
    path = tmp_path / "bomb.fa.gz"
    chunk = "N" * 100_000
    with gzip.open(path, "wt") as handle:
        handle.write(">bomb\n")
        for _ in range(BOMB_BASES // len(chunk)):
            handle.write(chunk)
        handle.write("\n>rcrs\n" + rcrs_sequence() + "\n")
    assert path.stat().st_size < BOMB_COMPRESSED_BYTES
    tracemalloc.start()
    try:
        bomb, small = list(_records(str(path)))
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    assert bomb.sequence == ""
    assert bomb.error is not None
    assert f"{BOMB_BOUND:,}" in bomb.error
    assert (small.id, small.sequence, small.error) == ("rcrs", rcrs_sequence(), None)
    assert peak < PEAK_BYTES, f"peak {peak:,} bytes"
