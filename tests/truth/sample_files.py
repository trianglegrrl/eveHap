"""Multi-sample FASTA, HSD and VCF files of samples that need not be a tree node's sequence:
a heteroplasmic site, positions not observed, or only part of the molecule observed.

A ``Sample`` is a truth haplotype with those additions, in rCRS coordinates. Each format
writes what it can carry, and refuses what it cannot (a VCF has no observed range).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from tests.truth.haplotype import Haplotype, rcrs_sequence
from tests.truth.writers import (
    RCRS_LENGTH,
    VcfRecord,
    hsd_tokens,
    variant_alleles,
    write_fasta,
    write_vcf,
)

#: The two bases of each two-base IUPAC code
IUPAC_PAIRS = {"R": "AG", "Y": "CT", "K": "GT", "M": "AC", "S": "CG", "W": "AT"}
WHOLE = ((1, RCRS_LENGTH),)


@dataclass(frozen=True)
class Sample:
    """``hap`` observed over ``spans`` (1-based, inclusive) but at ``hidden``, with an IUPAC
    code at each of ``mixed``'s positions (heteroplasmy). Additions need a haplotype
    without indels, so that sequence positions are rCRS positions."""

    sample_id: str
    hap: Haplotype
    mixed: tuple[tuple[int, str], ...] = ()
    hidden: tuple[int, ...] = ()
    spans: tuple[tuple[int, int], ...] = WHOLE

    def __post_init__(self) -> None:
        added = self.mixed or self.hidden or self.spans != WHOLE
        if added and (self.hap.deletions or self.hap.insertions):
            raise ValueError(f"{self.sample_id}: additions need a haplotype without indels")

    @property
    def observed(self) -> frozenset[int]:
        shown = {pos for first, last in self.spans for pos in range(first, last + 1)}
        return frozenset(shown - set(self.hidden))

    def sequence(self) -> str:
        if self.mixed == () and self.hidden == () and self.spans == WHOLE:
            return self.hap.sequence()
        bases = list(self.hap.sequence())
        for pos, code in self.mixed:
            bases[pos - 1] = code
        observed = self.observed
        return "".join(b if i + 1 in observed else "N" for i, b in enumerate(bases))


def _ranges(positions: frozenset[int]) -> str:
    """HSD range text for ``positions``: ``a-b;c-d``."""
    runs: list[list[int]] = []
    for pos in sorted(positions):
        if runs and runs[-1][1] == pos - 1:
            runs[-1][1] = pos
        else:
            runs.append([pos, pos])
    return ";".join(f"{first}-{last}" for first, last in runs)


def hsd_line(sample: Sample, tokens: Sequence[str] | None = None) -> str:
    """The sample's HSD line; ``tokens`` in place of its own polymorphisms, if given."""
    if tokens is None:
        observed = sample.observed
        mixed = dict(sample.mixed)
        own = [t for t in hsd_tokens(sample.hap) if _position(t) in observed]
        own = [t for t in own if _position(t) not in mixed]
        tokens = sorted([*own, *(f"{p}{c}" for p, c in mixed.items())], key=_position)
    return "\t".join([sample.sample_id, _ranges(sample.observed), "?", *tokens])


def _position(token: str) -> int:
    digits = ""
    for char in token:
        if not char.isdigit():
            break
        digits += char
    return int(digits)


def write_samples_hsd(path: Path, samples: Sequence[Sample]) -> Path:
    path.write_text("".join(hsd_line(sample) + "\n" for sample in samples))
    return path


def write_samples_fasta(path: Path, samples: Sequence[Sample]) -> Path:
    return write_fasta(path, [(sample.sample_id, sample.sequence()) for sample in samples])


def _mixed_allele(pos: int, code: str) -> tuple[int, str, str]:
    ref = rcrs_sequence()[pos - 1]
    (alt,) = set(IUPAC_PAIRS[code]) - {ref}
    return (pos, ref, alt)


def _genotype(sample: Sample, allele: tuple[int, str, str]) -> str:
    pos = allele[0]
    if pos in sample.hidden:
        return "."
    if allele in {_mixed_allele(p, c) for p, c in sample.mixed}:
        return "0/1"
    return "1" if allele in variant_alleles(sample.hap) else "0"


def write_samples_vcf(path: Path, samples: Sequence[Sample]) -> Path:
    """One record per allele of any sample, each sample's GT: ``1`` carried, ``0/1`` a mixed
    site, ``.`` hidden (a record must be there), ``0`` otherwise. A VCF cannot carry an
    observed range."""
    for sample in samples:
        if sample.spans != WHOLE:
            raise ValueError(f"{sample.sample_id}: a VCF cannot carry an observed range")
    alleles = set()
    for sample in samples:
        alleles |= set(variant_alleles(sample.hap))
        alleles |= {_mixed_allele(pos, code) for pos, code in sample.mixed}
    hidden = {pos for sample in samples for pos in sample.hidden}
    missing = hidden - {pos for pos, _, _ in alleles}
    if missing:
        raise ValueError(f"a VCF can hide only a listed position, not {sorted(missing)}")
    records = [
        VcfRecord(pos, ref, alt, tuple(_genotype(s, (pos, ref, alt)) for s in samples))
        for pos, ref, alt in sorted(alleles)
    ]
    return write_vcf(path, tuple(sample.sample_id for sample in samples), records)


#: Reads per sample at every record of ``write_samples_vcf_with_depths``, and of them the
#: reads of a mixed site's ALT allele: a third, under the 90% a base needs to be called
READ_DEPTH, MIXED_ALT_READS = 30, 10


#: The REF reads of each genotype ``write_samples_vcf`` writes, but ``.`` (no depths)
REF_READS = {"1": 0, "0/1": READ_DEPTH - MIXED_ALT_READS, "0": READ_DEPTH}


def _with_depths(genotype: str) -> str:
    """``genotype`` with the allele depths and read depth a caller writes for it."""
    if genotype not in REF_READS:
        raise ValueError(f"no allele depths for genotype {genotype!r}")
    ref_reads = REF_READS[genotype]
    return f"{genotype}:{ref_reads},{READ_DEPTH - ref_reads}:{READ_DEPTH}"


def write_samples_vcf_with_depths(path: Path, samples: Sequence[Sample]) -> Path:
    """``write_samples_vcf``'s records with FORMAT ``GT:AD:DP``: READ_DEPTH reads at every
    record, all of one allele but at a mixed site (MIXED_ALT_READS of the ALT). No sample
    may hide a position: a ``.`` genotype has no depths. No position may have two records:
    a sample's reads of one ALT would be READ_DEPTH reads of REF at the other's."""
    for sample in samples:
        if sample.hidden:
            raise ValueError(f"{sample.sample_id}: hidden positions have no allele depths")
    plain = write_samples_vcf(path, samples)
    lines = plain.read_text().splitlines(keepends=True)
    out, positions = [], set()
    for line in lines:
        if line.startswith("#"):
            out.append(line)
            continue
        fields = line.rstrip("\n").split("\t")
        if fields[1] in positions:
            raise ValueError(f"two records at {fields[1]} would give contradictory depths")
        positions.add(fields[1])
        fields[8] = "GT:AD:DP"
        fields[9:] = [_with_depths(genotype) for genotype in fields[9:]]
        out.append("\t".join(fields) + "\n")
    path.write_text("".join(out))
    return path
