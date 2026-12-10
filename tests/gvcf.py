"""Small hand-built gVCFs and callable-regions BEDs for the VCF coverage tests (TASKS.md H1).

A gVCF here is written as GATK HaplotypeCaller and Mutect2 write one: reference blocks
(ALT ``<NON_REF>``, INFO ``END``, a reference GT) between the records that call a site.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from collections.abc import Set as AbstractSet
from dataclasses import dataclass
from pathlib import Path

from evehap.core.profile import MTDNA_LENGTH
from evehap.core.roots import rcrs_sequence

CONTIG = "chrM"
#: A reference block's FORMAT and one sample's values: 30 reads, GQ 60, 25 at the least
BLOCK_FORMAT = "GT:DP:GQ:MIN_DP"
BLOCK_SAMPLE = "0/0:30:60:25"

HEADER = (
    "##fileformat=VCFv4.2",
    f"##contig=<ID={CONTIG},length={MTDNA_LENGTH}>",
    '##ALT=<ID=NON_REF,Description="Any other allele">',
    '##FILTER=<ID=LowQual,Description="Low quality">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End of the block">',
    '##INFO=<ID=MIN_DP,Number=1,Type=Integer,Description="Least depth in the block">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Least depth in the block">',
)


@dataclass(frozen=True)
class Line:
    """One gVCF record; ``samples`` holds each sample's FORMAT values."""

    pos: int
    ref: str
    alt: str
    samples: tuple[str, ...]
    info: str = "."
    filter: str = "PASS"
    format: str = "GT"

    def text(self) -> str:
        fields = [CONTIG, str(self.pos), ".", self.ref, self.alt, ".", self.filter, self.info]
        return "\t".join([*fields, self.format, *self.samples]) + "\n"


def block(
    start: int,
    end: int,
    samples: Sequence[str] = (BLOCK_SAMPLE,),
    fmt: str = BLOCK_FORMAT,
    alt: str = "<NON_REF>",
    filter: str = "PASS",
) -> Line:
    """A reference block over rCRS ``start..end``."""
    ref = rcrs_sequence()[start - 1]
    return Line(start, ref, alt, tuple(samples), f"END={end}", filter, fmt)


def runs(positions: Iterable[int]) -> list[tuple[int, int]]:
    """Sorted positions as (first, last) runs of consecutive positions."""
    out: list[tuple[int, int]] = []
    for pos in sorted(positions):
        if out and out[-1][1] == pos - 1:
            out[-1] = (out[-1][0], pos)
        else:
            out.append((pos, pos))
    return out


def blocks_except(
    skip: AbstractSet[int], samples: Sequence[str] = (BLOCK_SAMPLE,), fmt: str = BLOCK_FORMAT
) -> list[Line]:
    """Reference blocks over every rCRS position but ``skip``."""
    kept = set(range(1, MTDNA_LENGTH + 1)) - set(skip)
    return [block(first, last, samples, fmt) for first, last in runs(kept)]


def ref_span(line: Line) -> set[int]:
    """The positions a record's REF covers."""
    return set(range(line.pos, line.pos + len(line.ref)))


def write_gvcf(path: Path, sample_ids: Sequence[str], lines: Sequence[Line]) -> Path:
    """Write a gVCF with ``lines`` in position order."""
    header = "\n".join(HEADER) + "\n"
    columns = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
    header += "\t".join([*columns, *sample_ids]) + "\n"
    body = "".join(line.text() for line in sorted(lines, key=lambda line: line.pos))
    path.write_text(header + body)
    return path


def write_bed(path: Path, intervals: Sequence[tuple[str, int, int]], head: str = "") -> Path:
    """A BED of (contig, start, end) intervals, 0-based and end-exclusive."""
    path.write_text(head + "".join(f"{c}\t{s}\t{e}\n" for c, s, e in intervals))
    return path
