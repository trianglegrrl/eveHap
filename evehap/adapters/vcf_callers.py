"""What FORMAT allele fractions mean, per mtDNA variant caller.

FORMAT ``AF`` is not defined by the VCF specification, and mtDNA callers use it, or a
field of their own, differently. FORMAT ``AD`` (read depths per allele) is read first
by ``vcf_calls.allele_fractions`` and needs no caller. Without ``AD``, a fraction is
read only when the header names a caller whose meaning is known from its own source:

- mutserve (also run by mtDNA-Server 2), header line ``##Mutserve=<command>``.
  ``AF`` (Number=1, Type=String) is "Inferred Allele Frequency of top (non-reference)
  allele": one value, the level of the non-reference allele. GT lists the major allele
  first, so a heteroplasmy is ``0/1`` (REF major) or ``1/0`` (ALT major). Where neither
  allele is REF, ``AF`` holds two levels and GT names the major one first. No ``AD``.
  https://github.com/seppinho/mutserve/blob/master/src/main/java/genepi/mut/pileup/VcfWriter.java
  (createVCF, generateHeader), the example
  https://github.com/seppinho/mutserve/blob/master/test-data/mtdna/cram/output/variants.vcf
  and the README "VCF" section ("the heteroplasmy level is included in the FORMAT using
  the AF attribute (allele frequency) of the first non-reference allele"). mtDNA-Server
  2 runs ``bcftools norm -m-any`` on it, which leaves both levels on a one-ALT record:
  https://github.com/genepi/mtdna-server-2/blob/main/modules/local/mutserve.nf
- GATK Mutect2 and FilterMutectCalls, header ``##source=Mutect2`` (or
  ``FilterMutectCalls``) and ``##MutectVersion``. ``AF`` (Number=A) is "Allele
  fractions of alternate alleles in the tumor"; ``AD`` (Number=R) is always written.
  https://github.com/broadinstitute/gatk/blob/master/src/main/java/org/broadinstitute/hellbender/utils/variant/GATKVCFHeaderLines.java
  https://github.com/broadinstitute/gatk/blob/master/src/main/java/org/broadinstitute/hellbender/tools/walkers/mutect/SomaticGenotypingEngine.java
  https://github.com/broadinstitute/gatk/blob/master/src/main/java/org/broadinstitute/hellbender/utils/variant/GATKVariantContextUtils.java
  (``##source=<tool name>``)
- mity, header ``##mityCommandline=``. freebayes (ploidy 2) writes ``AD`` (Number=R);
  ``mity normalise`` splits multi-allelic records and adds ``VAF`` (Number=A), ALT reads
  over DP.
  https://github.com/KCCG/mity/blob/master/mitylib/call.py
  https://github.com/KCCG/mity/blob/master/mitylib/normalise.py
  https://github.com/freebayes/freebayes/blob/master/src/AlleleParser.cpp

For any other caller, ``AF`` without ``AD`` is not read: a mixed genotype is then a
mixed site, unscored (``MIXED_GENOTYPE``), and a single-allele genotype is trusted
(``vcf_calls``).
"""

from collections.abc import Sequence
from typing import Any, Optional

MUTSERVE = "mutserve"
MUTECT2 = "mutect2"
MITY = "mity"
UNKNOWN_CALLER = "unknown"

# ##source values written by GATK's Mutect2 and its filtering step
MUTECT2_SOURCES = frozenset({"Mutect2", "FilterMutectCalls"})

# Sum of fractions allowed above 1.0 before the field is rejected (rounding in the file)
AF_SUM_TOLERANCE = 0.01

# mutserve writes two AF levels only for a site with two non-reference alleles
MUTSERVE_TWO_ALT_ALLELES = 3


def caller_from_header(header: Any) -> str:
    """The caller that wrote the VCF, from its header lines; UNKNOWN_CALLER if none."""
    keys = set()
    sources = set()
    for line in header.records:
        keys.add(line.key)
        if line.key == "source" and line.value:
            sources.add(line.value.split()[0])
    if "Mutserve" in keys:
        return MUTSERVE
    if "mityCommandline" in keys:
        return MITY
    if "MutectVersion" in keys or sources & MUTECT2_SOURCES:
        return MUTECT2
    return UNKNOWN_CALLER


def caller_fractions(
    caller: str, sample: Any, gt: tuple[Optional[int], ...], n_alleles: int
) -> Optional[tuple[float, ...]]:
    """Fraction of each allele, REF first, from the caller's own fraction field.

    Returns None when the caller is unknown or the field is absent or does not fit.
    """
    if caller == MUTECT2:
        return alt_fractions(_floats(sample.get("AF")), n_alleles)
    if caller == MITY:
        return alt_fractions(_floats(sample.get("VAF")), n_alleles)
    if caller == MUTSERVE:
        return _mutserve_fractions(_floats(sample.get("AF")), gt, n_alleles)
    return None


def alt_fractions(values: Optional[Sequence[float]], n_alleles: int) -> Optional[tuple[float, ...]]:
    """REF and ALT fractions from one fraction per ALT allele, REF taking the rest."""
    if values is None or len(values) != n_alleles - 1:
        return None
    alt_total = sum(values)
    if alt_total > 1.0 + AF_SUM_TOLERANCE:
        return None
    return (max(0.0, 1.0 - alt_total),) + tuple(values)


def _mutserve_fractions(
    levels: Optional[Sequence[float]], gt: tuple[Optional[int], ...], n_alleles: int
) -> Optional[tuple[float, ...]]:
    """One level: the single ALT's. Two levels: the two ALTs named by GT, major first."""
    if levels is None:
        return None
    if len(levels) == 1:
        return alt_fractions(levels, n_alleles)
    if len(levels) != 2 or n_alleles != MUTSERVE_TWO_ALT_ALLELES or len(gt) != 2:
        return None
    major, minor = gt
    if major is None or minor is None or 0 in (major, minor) or major == minor:
        return None
    major_level, minor_level = max(levels), min(levels)
    if major_level + minor_level > 1.0 + AF_SUM_TOLERANCE:
        return None
    fractions = [max(0.0, 1.0 - major_level - minor_level), 0.0, 0.0]
    fractions[major] = major_level
    fractions[minor] = minor_level
    return tuple(fractions)


def _floats(value: Any) -> Optional[tuple[float, ...]]:
    """A FORMAT value as floats: a number, a sequence, or a comma-separated string
    (mutserve declares AF as a String). None if missing or not numeric."""
    if value is None:
        return None
    parts: list[Any]
    if isinstance(value, str):
        parts = value.split(",")
    elif isinstance(value, (int, float)):
        parts = [value]
    else:
        parts = list(value)
    if any(part is None for part in parts):
        return None
    try:
        return tuple(float(part) for part in parts)
    except ValueError:
        return None
