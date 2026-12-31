"""Hand-made VCFs for holding the two VCF readers to each other (TASKS.md R17).

Each ``Case`` is a small VCF and the options it is read with. Together they hold every
kind of cell and record the fast reader (``evehap.adapters.vcf_cells``) has to tell apart:
a cell it does not visit (``0`` under a FORMAT of ``GT`` alone), a cell it visits, and a
record it leaves to the reference reader whole. ``tests/test_vcf_engines.py`` and
``scripts/compare_vcf_engines.py --generated`` read every one with both readers.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pysam

from evehap.core.roots import rcrs_sequence

RCRS = rcrs_sequence()
CONTIG = "MT"
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
GT = '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
DP = '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">'
AD = '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">'
GQ = '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">'
AF = '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fraction">'
LOW = '##FILTER=<ID=q10,Description="Low quality">'
END = '##INFO=<ID=END,Number=1,Type=Integer,Description="End of the block">'
NON_REF = '##ALT=<ID=NON_REF,Description="Any other allele">'
MUTECT2 = "##source=Mutect2"
#: A header that declares GT a number: htslib then reads the cell's digits as the
#: genotype's own encoding, not as an allele
_NUMBER_GT = '##FORMAT=<ID=GT,Number=1,Type=Integer,Description="Genotype">'
#: Written as text, bgzipped (no index), bgzipped with a tabix index, or BCF
PLAIN, BGZIP, INDEXED, BCF = "vcf", "vcf.gz", "indexed.vcf.gz", "bcf"
#: The samples a pass of the fast tier's VCF reader holds, and one more: the last sample
#: is read in a pass of its own
ONE_OVER_A_PASS = 513


def ref(pos: int, length: int = 1) -> str:
    """rCRS's bases at ``pos``."""
    return RCRS[pos - 1 : pos - 1 + length]


def other(pos: int, skip: int = 1) -> str:
    """A base that rCRS does not have at ``pos``."""
    return "ACGT"[("ACGT".index(ref(pos)) + skip) % 4]


def rec(
    pos: int,
    alt: str,
    cells: str,
    *,
    ref_allele: str | None = None,
    fmt: str = "GT",
    filt: str = "PASS",
    info: str = ".",
    contig: str = CONTIG,
) -> str:
    """One record; ``cells`` are the samples' values, separated by spaces."""
    fields = [contig, str(pos), ".", ref_allele or ref(pos), alt, ".", filt, info, fmt]
    return "\t".join([*fields, *cells.split()])


@dataclass(frozen=True)
class Case:
    """A VCF, how it is written and the adapter options it is read with."""

    name: str
    records: tuple[str, ...]
    #: None: as many samples as the first record has cells, named s0, s1, ...
    samples: tuple[str, ...] | None = None
    header: tuple[str, ...] = (GT,)
    form: str = PLAIN
    #: ``VCFAdapter`` keyword arguments
    options: dict[str, Any] = field(default_factory=dict)
    #: Positions of a callable-regions BED (1-based, inclusive runs), if the case has one
    bed: tuple[tuple[int, int], ...] = ()
    contig_line: str = f"##contig=<ID={CONTIG},length={len(RCRS)}>"

    def names(self) -> tuple[str, ...]:
        if self.samples is not None:
            return self.samples
        cells = len(self.records[0].split("\t")) - 9
        return tuple(f"s{i}" for i in range(cells))

    def text(self) -> str:
        lines = ["##fileformat=VCFv4.2", self.contig_line, *self.header]
        lines.append("\t".join([COLUMNS, *self.names()]))
        return "\n".join([*lines, *self.records]) + "\n"

    def write(self, directory: Path) -> str:
        """Write the VCF under ``directory`` (and its BED, if any); the VCF's path."""
        directory.mkdir(parents=True, exist_ok=True)
        plain = directory / f"{self.name}.vcf"
        plain.write_text(self.text(), encoding="utf-8")
        if self.form == PLAIN:
            return str(plain)
        if self.form == BCF:
            path = directory / f"{self.name}.bcf"
            with pysam.VariantFile(str(plain)) as source:
                with pysam.VariantFile(str(path), "wb", header=source.header) as out:
                    for record in source:
                        out.write(record)
            return str(path)
        path = directory / f"{self.name}.vcf.gz"
        pysam.tabix_compress(str(plain), str(path), force=True)
        if self.form == INDEXED:
            pysam.tabix_index(str(path), preset="vcf", force=True)
        return str(path)

    def adapter_options(self, directory: Path) -> dict[str, Any]:
        """The case's options, with the path of its BED written under ``directory``."""
        options = dict(self.options)
        if self.bed:
            bed = directory / f"{self.name}.bed"
            bed.write_text(
                "".join(f"{CONTIG}\t{first - 1}\t{last}\n" for first, last in self.bed),
                encoding="utf-8",
            )
            options["callable_bed"] = str(bed)
        return options


#: Every way a cell is written, at one record: reference, an ALT, missing, diploid
#: reference unphased and phased, a mixture, a half call, a diploid ALT, a half reference
#: call, and a triploid reference
EVERY_CELL = "0 1 . 0/0 0|0 0/1 ./1 1/1 0/. 0/0/0 1|1 ./."

#: 73 A>G as two records write it: alone, and padded with the base before it
SNP = (73, other(73))
PADDED = (72, ref(72) + other(73))
#: A C inserted after 315 as two records write it: at 315, and at 310 (the tract's start)
INSERTION = (315, ref(315) + "C")
INSERTION_EARLIER = (310, ref(310) + "C")
#: The 9-base deletion, 8281-8289
DELETION = (8280, ref(8280))
DELETION_REF = ref(8280, 10)
#: Refused and called: each sample's cell at the first record, then at the second, for
#: (refused by one, called by the other), (called, refused), (called by both), (neither),
#: (called, missing), (missing, refused), (mixture, called), (called, mixture)
DISPUTE_FIRST = "0 1 1 0 1 . 0/1 1"
DISPUTE_SECOND = "1 0 1 0 . 0 1 0/1"


def _pseudo(sample: int, record: int) -> str:
    """A cell for a sample and record: mostly reference, as real cells are."""
    value = (sample * 7919 + record * 104729 + sample * record) % 97
    if value < 80:
        return "0"
    if value < 92:
        return "1"
    if value < 94:
        return "."
    return ("0/1", "0/0", "1/1")[value - 94]


def _many(samples: int) -> tuple[str, ...]:
    """Records for ``samples`` samples: substitutions, a disputed pair, an insertion twice,
    a deletion and a record inside it, each sample's cell from ``_pseudo``."""
    sites = [
        (72, ref(72) + other(73), ref(72, 2)),
        (73, other(73), None),
        (152, f"{other(152)},{other(152, 2)}", None),
        (263, other(263), None),
        (310, ref(310) + "C", None),
        (315, ref(315) + "C", None),
        (750, other(750), None),
        (8280, ref(8280), DELETION_REF),
        (8285, other(8285), None),
        (16183, "CCCCCCC", ref(16183, 7)),
        (16189, other(16189), None),
    ]
    return tuple(
        rec(pos, alt, " ".join(_pseudo(s, r) for s in range(samples)), ref_allele=ref_allele)
        for r, (pos, alt, ref_allele) in enumerate(sites)
    )


def cases() -> list[Case]:
    """Every case, by name."""
    two_alts = f"{other(152)},{other(152, 2)}"
    found = [
        Case("every-cell", (rec(73, other(73), EVERY_CELL),)),
        Case(
            "every-cell-and-plain-records",
            (
                rec(73, other(73), EVERY_CELL),
                rec(263, other(263), " ".join(["0"] * 12)),
                rec(750, other(750), "1 0 0 0 0 0 0 0 0 0 0 ."),
            ),
        ),
        Case("multi-allelic", (rec(152, two_alts, "0 1 2 1/2 0/2 . 0/0 3"),)),
        Case(
            "multi-allelic-split",
            (
                rec(152, other(152), "0 1 0 1 0 . 0/0 0"),
                rec(152, other(152, 2), "0 0 1 1 0 0 . 1"),
            ),
        ),
        Case(
            "disputed-alt",
            (
                rec(SNP[0], SNP[1], DISPUTE_FIRST),
                rec(PADDED[0], PADDED[1], DISPUTE_SECOND, ref_allele=ref(72, 2)),
            ),
        ),
        Case(
            "disputed-alt-same-record-twice",
            (rec(SNP[0], SNP[1], DISPUTE_FIRST), rec(SNP[0], SNP[1], DISPUTE_SECOND)),
        ),
        Case(
            "disputed-alt-three-records",
            (
                rec(SNP[0], SNP[1], "1 0 0 1 1 0"),
                rec(SNP[0], SNP[1], "0 1 0 1 0 0"),
                rec(PADDED[0], PADDED[1], "0 0 1 1 . 0", ref_allele=ref(72, 2)),
            ),
        ),
        Case(
            "disputed-insertion",
            (
                rec(INSERTION[0], INSERTION[1], DISPUTE_FIRST),
                rec(INSERTION_EARLIER[0], INSERTION_EARLIER[1], DISPUTE_SECOND),
            ),
        ),
        Case(
            "disputed-across-formats",
            (
                rec(SNP[0], SNP[1], "1 0 1 0"),
                rec(SNP[0], SNP[1], "0:9 1:9 1:9 0:9", fmt="GT:DP"),
            ),
            header=(GT, DP),
        ),
        Case(
            "overlapping-records-not-disputed",
            (
                rec(16183, "CCCCCCC", "1 0 0 1", ref_allele=ref(16183, 7)),
                rec(16189, other(16189), "0 1 0 1"),
            ),
        ),
        Case(
            "deletion-and-a-record-inside-it",
            (
                rec(DELETION[0], DELETION[1], "1 0 1 0 . 1", ref_allele=DELETION_REF),
                rec(8285, other(8285), "0 1 1 0 0 ."),
            ),
        ),
        Case(
            "insertion",
            (rec(INSERTION[0], INSERTION[1], "1 0 . 0/1"), rec(16189, other(16189), "0 0 1 0")),
        ),
        Case(
            "depth-fields",
            (
                rec(
                    73, other(73), "0:30:30,0:99 1:30:0,30:99 0:2:2,0:5 .:.:.:.", fmt="GT:DP:AD:GQ"
                ),
                rec(263, other(263), "0:30,0 0:10,20 1:28,2 0:0,0", fmt="GT:AD"),
                rec(750, other(750), "0:30 1:0 0:. 0:7", fmt="GT:DP"),
                rec(1438, other(1438), "0 1 0 0"),
            ),
            header=(GT, DP, AD, GQ),
        ),
        Case(
            "depth-not-declared",
            (rec(73, other(73), "0:30 1:30 0:x", fmt="GT:DP"), rec(263, other(263), "0 0 1")),
        ),
        Case(
            "filtered",
            (
                rec(73, other(73), "0 1 . 0/1", filt="q10"),
                rec(263, other(263), "1 0 0 0"),
                rec(750, other(750), "0 0 1 0", filt="q10"),
            ),
            header=(GT, LOW),
        ),
        Case(
            "filtered-included",
            (
                rec(73, other(73), "0 1 . 0/1", filt="q10"),
                rec(263, other(263), "1 0 0 0"),
                rec(SNP[0], SNP[1], "1 0 0 0", filt="q10"),
            ),
            header=(GT, LOW),
            options={"include_filtered": True},
        ),
        Case(
            "gvcf-from-the-first-record",
            (
                rec(1, "<NON_REF>", "0 0 .", info="END=72"),
                rec(73, f"{other(73)},<NON_REF>", "1 0 0"),
                rec(74, "<NON_REF>", "0 0 0", info="END=16569"),
            ),
            header=(GT, END, NON_REF),
        ),
        Case(
            "gvcf-from-a-later-record",
            (
                rec(73, other(73), "1 0 0 ."),
                rec(SNP[0], SNP[1], "0 0 1 0"),
                rec(263, other(263), "0 1 0 0"),
                rec(264, "<NON_REF>", "0 0 . 0", info="END=16000"),
                rec(16189, other(16189), "0 1 0 0"),
            ),
            header=(GT, END, NON_REF),
        ),
        Case(
            "gvcf-with-depths",
            (
                rec(73, other(73), "1:30 0:30 0:0", fmt="GT:DP"),
                rec(74, "<NON_REF>", "0:30 0:0 0:30", info="END=16569", fmt="GT:DP"),
            ),
            header=(GT, DP, END, NON_REF),
        ),
        Case(
            "end-in-a-plain-vcf",
            (rec(73, other(73), "1 0 0", info="END=73"), rec(263, other(263), "0 1 0")),
            header=(GT, END),
        ),
        Case(
            "all-sites",
            (rec(72, ".", "0 0 ."), rec(73, other(73), "1 0 0"), rec(74, ".", "0 . 0")),
        ),
        Case(
            "callable-bed",
            (rec(73, other(73), "1 0 0 ."), rec(263, other(263), "0 1 0 0")),
            bed=((1, 100),),
        ),
        Case(
            "alleles-that-are-not-bases",
            (
                rec(73, "*", "0 1 . 0"),
                rec(263, f"{other(263)},*", "0 1 2 0"),
                rec(750, "<DEL>", "0 1 0 ."),
                rec(1438, "<NON_REF>", "0 0 1 0"),
                rec(3107, "T", "0 1 0 0"),
                rec(4769, "N", "0 1 0 0"),
                rec(8860, ref(8860), "0 1 0 0"),
            ),
        ),
        Case(
            "ref-in-lower-case",
            (rec(73, other(73), "0 1 0", ref_allele=ref(73).lower()), rec(263, "g", "1 0 0")),
        ),
        Case(
            "out-of-range",
            (
                rec(73, other(73), "0 1 0"),
                rec(16569, ref(16569), "0 0 1", ref_allele=ref(16569) + "A"),
                rec(16570, "A", "0 1 0", ref_allele="G"),
            ),
        ),
        Case(
            "ref-an-ambiguity-code",
            (rec(73, other(73), "0 1 . 0", ref_allele="R"), rec(263, other(263), "0 0 1 0")),
        ),
        Case("ref-not-rcrs", (rec(73, "T", "0 1", ref_allele="C"), rec(263, other(263), "0 1"))),
        Case("no-non-reference-cell", (rec(73, other(73), "0 1"), rec(263, other(263), "0 0"))),
        Case("no-genotype-anywhere", (rec(73, other(73), ". 1"), rec(263, other(263), ". 0"))),
        Case("no-mtdna-record", (rec(73, "G", "0 1", ref_allele="A", contig="chr1"),)),
        Case("single-sample", (rec(73, other(73), "1"), rec(263, other(263), "0"))),
        Case("single-sample-reference-only", (rec(73, other(73), "0"),)),
        Case("bgzipped", _many(9), form=BGZIP),
        Case("indexed", _many(9), form=INDEXED),
        Case("bcf", _many(9), form=BCF),
        Case("bcf-mixed-ploidy", (rec(73, other(73), EVERY_CELL),), form=BCF),
        Case("one-sample-of-many", _many(9), options={"sample_id": "s4"}),
        Case("one-sample-of-many-indexed", _many(9), form=INDEXED, options={"sample_id": "s8"}),
        Case(
            "genotype-declared-a-number", (rec(73, other(73), "0 2 4 . 1"),), header=(_NUMBER_GT,)
        ),
        Case("genotype-not-declared", (rec(73, other(73), "0 1 . 0/0"),), header=()),
        Case(
            "known-caller-without-fractions",
            (rec(73, other(73), "0 1 0/1"), rec(263, other(263), "0/1 0 1")),
            header=(GT, MUTECT2),
        ),
        Case(
            "known-caller-with-fractions",
            (
                rec(73, other(73), "0:0.0 1:0.99 0/1:0.4 0:0.95", fmt="GT:AF"),
                rec(263, other(263), "0 1 0 0"),
            ),
            header=(GT, AF, MUTECT2),
        ),
        Case("one-over-a-pass", _many(ONE_OVER_A_PASS)),
    ]
    return found


def case(name: str) -> Case:
    """The case of that name."""
    return next(c for c in cases() if c.name == name)
