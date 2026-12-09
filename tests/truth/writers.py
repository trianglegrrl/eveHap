"""Turn truth haplotypes into input files: VCF, FASTA and HSD (see ``bam_writer`` for BAM)."""

from __future__ import annotations

import os
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, replace
from pathlib import Path

import pysam

from evehap.adapters.contigs import MTDNA_CONTIGS
from tests.truth.haplotype import Haplotype, rcrs_sequence

CONTIG = "chrM"
RCRS_LENGTH = 16569
#: Length given to a contig that is not the mtDNA (GRCh38 chr1)
NUCLEAR_CONTIG_LENGTH = 248_956_422


@dataclass(frozen=True)
class VcfRecord:
    """One VCF line. ``samples`` holds the FORMAT values, one string per sample."""

    pos: int
    ref: str
    alt: str
    samples: tuple[str, ...]
    filter: str = "PASS"
    format: str = "GT"
    contig: str = CONTIG


def deletion_runs(positions: Iterable[int]) -> tuple[tuple[int, int], ...]:
    """Group sorted positions into (first, last) runs of consecutive positions."""
    runs: list[tuple[int, int]] = []
    for pos in sorted(positions):
        if runs and runs[-1][1] == pos - 1:
            runs[-1] = (runs[-1][0], pos)
        else:
            runs.append((pos, pos))
    return tuple(runs)


def variant_alleles(hap: Haplotype) -> tuple[tuple[int, str, str], ...]:
    """(pos, REF, ALT) for each variant, with indels anchored on the preceding base.

    Deletions keep PhyloTree placement (``8281-8289d`` is written at 8280); they are not
    left-aligned. Insertions are anchored on their own position.
    """
    ref = rcrs_sequence()
    alleles = [(pos, ref[pos - 1], alt) for pos, alt in hap.substitutions]
    for first, last in deletion_runs(hap.deletions):
        anchor = first - 1
        alleles.append((anchor, ref[anchor - 1 : last], ref[anchor - 1]))
    for pos, bases in hap.insertions:
        alleles.append((pos, ref[pos - 1], ref[pos - 1] + bases))
    return tuple(sorted(alleles))


def left_aligned_deletion(
    first: int, last: int, blocked: frozenset[int] = frozenset()
) -> VcfRecord:
    """The deletion of rCRS ``first..last`` shifted as far left as the sequence allows,
    as a normalising variant caller (``bcftools norm``) would write it. It does not take
    in a ``blocked`` position (the sample's own substitution or insertion anchor there):
    the sample's sequence is the reference's only up to it."""
    ref = rcrs_sequence()
    while first > 2 and first - 1 not in blocked and ref[first - 2] == ref[last - 1]:
        first, last = first - 1, last - 1
    anchor = first - 1
    return VcfRecord(anchor, ref[anchor - 1 : last], ref[anchor - 1], ("1",))


def left_aligned_insertion(
    anchor: int, bases: str, blocked: frozenset[int] = frozenset()
) -> VcfRecord:
    """The insertion of ``bases`` after rCRS ``anchor`` moved as far left as the sequence
    allows (rotating the bases), anchored on the base before it, as ``bcftools norm`` writes.
    It does not take in, or come to rest after, a ``blocked`` position (substituted or
    deleted)."""
    ref = rcrs_sequence()
    while anchor > 1 and not {anchor, anchor - 1} & blocked and ref[anchor - 1] == bases[-1]:
        bases, anchor = bases[-1] + bases[:-1], anchor - 1
    return VcfRecord(anchor, ref[anchor - 1], ref[anchor - 1] + bases, ("1",))


def left_aligned_records(hap: Haplotype) -> tuple[VcfRecord, ...]:
    """The haplotype's records with every insertion and deletion left-aligned across the
    positions where the sample is the reference, so the file spells the node's sequence
    (a deletion does not move across the sample's substitution: L0d2b1b's 15944d stays
    beside its 15941C). A substitution at an indel's anchor is written in that record."""
    ref = rcrs_sequence()
    subs = dict(hap.substitutions)
    anchors = frozenset(pos for pos, _ in hap.insertions)
    indels = [
        left_aligned_deletion(first, last, frozenset(subs) | anchors)
        for first, last in deletion_runs(hap.deletions)
    ]
    indels += [
        left_aligned_insertion(pos, bases, frozenset(subs) | frozenset(hap.deletions))
        for pos, bases in hap.insertions
    ]
    merged = [replace(r, alt=subs[r.pos] + r.alt[1:]) if r.pos in subs else r for r in indels]
    taken = {r.pos for r in merged}
    plain = [
        VcfRecord(pos, ref[pos - 1], alt, ("1",))
        for pos, alt in hap.substitutions
        if pos not in taken
    ]
    return tuple(sorted([*plain, *merged], key=lambda r: (r.pos, len(r.ref))))


def haplotype_records(hap: Haplotype, genotype: str = "1") -> tuple[VcfRecord, ...]:
    return tuple(VcfRecord(pos, r, a, (genotype,)) for pos, r, a in variant_alleles(hap))


def _vcf_header(sample_ids: Sequence[str], contigs: Sequence[str]) -> str:
    lines = ["##fileformat=VCFv4.2"]
    # Another contig is given a nuclear length: one of rCRS's length alone would be read
    # as the mtDNA whatever its name (TASKS.md B9)
    lengths = {c: RCRS_LENGTH if c in MTDNA_CONTIGS else NUCLEAR_CONTIG_LENGTH for c in contigs}
    lines += [f"##contig=<ID={c},length={length}>" for c, length in lengths.items()]
    lines += [
        '##FILTER=<ID=LowQual,Description="Low quality">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"])
        + "\t"
        + "\t".join(sample_ids),
    ]
    return "\n".join(lines) + "\n"


def _vcf_line(rec: VcfRecord) -> str:
    fields = [rec.contig, str(rec.pos), ".", rec.ref, rec.alt, ".", rec.filter, ".", rec.format]
    return "\t".join(fields + list(rec.samples)) + "\n"


def write_vcf(
    path: Path,
    sample_ids: Sequence[str],
    records: Sequence[VcfRecord],
    contigs: Sequence[str] = (CONTIG,),
) -> Path:
    """Write a VCF. ``.vcf.gz`` paths are bgzipped; use ``index_vcf`` to add a tabix index."""
    path = Path(path)
    plain = path.with_suffix("") if path.suffix == ".gz" else path
    ordered = sorted(records, key=lambda r: (r.contig, r.pos))
    with open(plain, "w") as handle:
        handle.write(_vcf_header(sample_ids, contigs))
        handle.writelines(_vcf_line(r) for r in ordered)
    if path.suffix == ".gz":
        pysam.tabix_compress(str(plain), str(path), force=True)
        os.remove(plain)
    return path


def write_samples_vcf(path: Path, samples: Sequence[tuple[str, Haplotype]]) -> Path:
    """A multi-sample VCF: one record per variant of any sample, GT 1 for the samples
    that carry it and 0 for the others, sample columns in the order given."""
    carried = [set(variant_alleles(hap)) for _, hap in samples]
    alleles = sorted(set().union(*carried))
    records = [
        VcfRecord(pos, ref, alt, tuple("1" if (pos, ref, alt) in c else "0" for c in carried))
        for pos, ref, alt in alleles
    ]
    return write_vcf(path, tuple(sample_id for sample_id, _ in samples), records)


def index_vcf(path: Path) -> Path:
    pysam.tabix_index(str(path), preset="vcf", force=True, keep_original=True)
    return path


def write_indexed_vcf(path: Path, sample_id: str, hap: Haplotype) -> Path:
    return index_vcf(write_vcf(path, (sample_id,), haplotype_records(hap)))


def write_left_aligned_vcf(path: Path, sample_id: str, hap: Haplotype) -> Path:
    """An indexed VCF of ``hap`` as a normalising caller writes it (see ``left_aligned_records``)."""
    return index_vcf(write_vcf(path, (sample_id,), left_aligned_records(hap)))


def write_fasta(path: Path, records: Sequence[tuple[str, str]], width: int = 60) -> Path:
    """Write (id, sequence) records."""
    with open(path, "w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n")
            handle.writelines(seq[i : i + width] + "\n" for i in range(0, len(seq), width))
    return Path(path)


def hsd_tokens(hap: Haplotype) -> tuple[str, ...]:
    """HSD polymorphism tokens in Haplogrep notation, sorted by position."""
    tokens = [(pos, f"{pos}{alt}") for pos, alt in hap.substitutions]
    tokens += [(pos, f"{pos}d") for pos in hap.deletions]
    for pos, bases in hap.insertions:
        tokens += [(pos, f"{pos}.{i + 1}{base}") for i, base in enumerate(bases)]
    return tuple(token for _, token in sorted(tokens))


def write_hsd(
    path: Path, samples: Sequence[tuple[str, Haplotype]], coverage_range: str = "1-16569"
) -> Path:
    """Write HSD lines: id, range, haplogroup placeholder, then one poly per column."""
    with open(path, "w") as handle:
        for sample_id, hap in samples:
            fields = [sample_id, coverage_range, "?", *hsd_tokens(hap)]
            handle.write("\t".join(fields) + "\n")
    return Path(path)
