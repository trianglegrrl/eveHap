"""The oldest pysam eveHap runs with is 0.23.0, because older ones misread a malformed VCF
record where they should refuse it (TASKS.md B29).

htslib 1.17 (pysam 0.21.0) takes the digits a POS starts with and drops the rest: ``3x97``
is position 3, a variant the sample does not have and one it has gone, with no warning.
htslib up to 1.19 (pysam 0.22.0 and 0.22.1) reads a record line that has spaces for tabs,
or starts with a NUL byte, as a contig named after the whole line, which eveHap then
passes over as not mtDNA. With the five records that decide U5 written so, a sample that
is U5a'b was called ``U 1.000 high``, exit 0, from uncompressed, bgzipped and gzipped
files alike (the challenge of B26's descriptor reader, ``/tmp/b26-fd-challenge/report.md``,
which ran each pysam). pysam 0.23.0 refuses both, and eveHap's row is then a failed one.

These tests hold what eveHap relies on, on whatever pysam is installed: each malformed file
is one failed row and never a call. A pysam that went back to reading them would fail
them, as 0.21.0 and 0.22.1 do. The sound file's call is the control.
"""

from __future__ import annotations

import gzip
import os
import re
from collections.abc import Callable
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner, Result

from evehap.adapters.vcf_switch import ENGINE_ENV, ENGINES
from evehap.cli import main

ROOT = Path(__file__).parent.parent
#: The oldest pysam that refuses every record below
FLOOR = (0, 23, 0)

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chrM,length=16569>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)
#: The challenge's sample, U5a'b on every pysam when its file is sound, against the rCRS:
#: position, REF, ALT
VARIANTS = (
    (73, "A", "G"),
    (263, "A", "G"),
    (750, "A", "G"),
    (1438, "A", "G"),
    (2706, "A", "G"),
    (3197, "T", "C"),
    (4769, "A", "G"),
    (7028, "C", "T"),
    (8860, "A", "G"),
    (9477, "G", "A"),
    (11467, "A", "G"),
    (11719, "G", "A"),
    (12308, "A", "G"),
    (12372, "G", "A"),
    (13617, "T", "C"),
    (14766, "C", "T"),
    (15326, "A", "G"),
    (16192, "C", "T"),
    (16270, "C", "T"),
)
#: The five records without which the sample is called U: the ones written badly
DECIDING = frozenset({3197, 9477, 13617, 16192, 16270})

Columns = list[str]


def _letter_in_pos(columns: Columns) -> str:
    """3197 as ``3x97``: a position that starts with a digit and is no number."""
    position = columns[1]
    return "\t".join([columns[0], position[0] + "x" + position[2:], *columns[2:]])


#: How a deciding record's line is written, by what is wrong with it
MALFORMED: dict[str, Callable[[Columns], str]] = {
    "a letter in POS": _letter_in_pos,
    "spaces for tabs": " ".join,
    "a NUL byte first": lambda columns: "\x00" + "\t".join(columns),
}


def _text(written: Callable[[Columns], str]) -> str:
    lines = []
    for position, ref, alt in VARIANTS:
        columns = ["chrM", str(position), ".", ref, alt, ".", "PASS", ".", "GT:DP", "1:50"]
        lines.append(written(columns) if position in DECIDING else "\t".join(columns))
    return HEADER + "".join(line + "\n" for line in lines)


def _file(tmp_path: Path, text: str, form: str) -> Path:
    """``text`` uncompressed, gzipped or bgzipped."""
    if form == "uncompressed":
        path = tmp_path / "sample.vcf"
        path.write_bytes(text.encode())
        return path
    path = tmp_path / "sample.vcf.gz"
    if form == "gzip":
        path.write_bytes(gzip.compress(text.encode()))
        return path
    plain = tmp_path / "plain.vcf"
    plain.write_bytes(text.encode())
    pysam.tabix_compress(str(plain), str(path), force=True)
    plain.unlink()
    return path


def _classify(path: Path) -> Result:
    here = Path.cwd()
    os.chdir(path.parent)
    try:
        return CliRunner().invoke(main, ["classify", path.name, "--tree-type", "rcrs", "-q"])
    finally:
        os.chdir(here)


@pytest.fixture(params=ENGINES)
def reader(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> str:
    """Each test that asks for it runs with each of the two VCF readers."""
    monkeypatch.setenv(ENGINE_ENV, request.param)
    return str(request.param)


FORMS = pytest.mark.parametrize("form", ["uncompressed", "gzip", "bgzip"])


@FORMS
def test_the_sound_file_is_called_u5ab(tmp_path: Path, reader: str, form: str) -> None:
    result = _classify(_file(tmp_path, _text("\t".join), form))
    assert result.stdout.splitlines()[1].split("\t")[2] == "U5a'b"


@FORMS
@pytest.mark.parametrize("fault", list(MALFORMED))
def test_a_malformed_record_is_one_failed_row_and_never_a_call(
    tmp_path: Path, reader: str, form: str, fault: str
) -> None:
    result = _classify(_file(tmp_path, _text(MALFORMED[fault]), form))
    assert result.exit_code == 1
    assert result.stdout.count("\n") == 2  # the header and the one failed row
    assert result.stdout.splitlines()[1].split("\t")[2] == ""


# --- the floor, wherever it is written -------------------------------------------------------

REASON = (
    "pysam below 0.23.0 misreads malformed VCF records and eveHap then calls the sample "
    "from what is left, with no warning (TASKS.md B29)"
)


def _floor(path: str, pattern: str) -> tuple[int, ...]:
    """The lowest pysam ``path`` asks for, by the line ``pattern`` finds."""
    found = re.search(pattern, (ROOT / path).read_text(), flags=re.MULTILINE)
    assert found is not None, f"{path} names no lowest pysam"
    return tuple(int(part) for part in found.group(1).split("."))


@pytest.mark.parametrize(
    ("path", "pattern"),
    [
        ("pyproject.toml", r'^\s*"pysam>=([0-9.]+)",$'),
        ("requirements.txt", r"^pysam>=([0-9.]+)$"),
        ("packaging/bioconda/meta.yaml", r"^\s*- pysam >=([0-9.]+)$"),
    ],
    ids=["pyproject", "requirements", "bioconda"],
)
def test_the_lowest_pysam_asked_for_refuses_malformed_records(path: str, pattern: str) -> None:
    assert _floor(path, pattern) >= FLOOR, REASON


def test_the_pysam_installed_is_not_below_the_floor() -> None:
    installed = tuple(int(part) for part in pysam.__version__.split(".")[:3])
    assert installed >= FLOOR, REASON


def test_ci_tests_the_lowest_pysam_asked_for() -> None:
    """One leg of ci.yml's ``test`` job installs the floor itself; no job else would
    meet a fault that only the oldest pysam has."""
    asked = ".".join(str(part) for part in _floor("pyproject.toml", r'^\s*"pysam>=([0-9.]+)",$'))
    assert f'run: pip install "pysam=={asked}"' in (ROOT / ".github/workflows/ci.yml").read_text()
