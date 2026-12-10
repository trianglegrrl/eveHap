"""The trigger record and the helpers every area's triggers share (TASKS.md M7)."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd

FIXTURES = Path(__file__).parent.parent / "fixtures"
BAM = FIXTURES / "ERR1341839.chrM.bam"
RCRS_TREE = Path(__file__).parent.parent.parent / "evehap" / "data" / "phylotree" / "tree-rcrs.xml"

VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chrM,length=16569>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
)
VCF_COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"


@dataclass(frozen=True)
class Trigger:
    """One error: how to cause it, and what its message must name.

    ``file`` is the file the message names; None when the error is about options alone.
    ``record`` is the line, record or sample; None when the error is about the whole file.
    ``expected`` is the words that say what was expected, or what is wrong.
    ``fix`` is the option, command or action that fixes it; None when the message gives
    none, and then ``no_fix`` says why (a gap the guard makes explicit).
    ``slow`` marks a trigger that takes seconds to fail, kept out of the fast tier.
    ``sites`` are the functions (module:function) where it raises or exits;
    ``tests/test_error_sites.py`` checks that it does, and that every function with an
    error site has a trigger or a reason it has none.
    """

    name: str
    build: Callable[[Path], list[str]]
    exit_code: int
    file: str | None
    record: str | None
    expected: str
    fix: str | None
    no_fix: str | None = None
    slow: bool = False
    sites: tuple[str, ...] = ()


def _write(path: Path, text: str) -> str:
    path.write_text(text)
    return str(path)


def _hsd(tmp: Path) -> str:
    return str(write_hsd(tmp / "sample.hsd", [("s1", haplotype("rcrs", "H1"))]))


def _vcf(tmp: Path, body: str = "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\n", head: str = "") -> str:
    text = VCF_HEADER + head + VCF_COLUMNS + "\tS1\n" + body
    return _write(tmp / "sample.vcf", text)


def _fasta(tmp: Path) -> str:
    return _write(tmp / "sample.fasta", ">s1\n" + "ACGT" * 100 + "\n")


def _classify(*args: str) -> list[str]:
    return ["classify", "-q", *args]
