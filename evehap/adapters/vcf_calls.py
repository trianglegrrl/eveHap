"""What one VCF record says about one sample's mtDNA.

A record gives one of four answers for the sample:

- ``CALLED``: one allele, the true majority, is the sample's state (it may be REF);
- ``HETEROPLASMIC``: allele fractions are known and no allele reaches
  ``MIN_MAJOR_ALLELE_FRACTION``; the site is reported but not scored;
- ``MIXED_GENOTYPE``: a GT of two or more base alleles without depths or a known
  caller's fractions (``0/1``); reported as a mixed site (HETEROPLASMY, as the owner
  decided on 2026-12-07; an ambiguity code in FASTA or HSD is AMBIGUOUS_BASE), not scored;
- ``UNOBSERVED``: the record cannot say which allele the sample carries (a GT with a
  missing allele, a spanning deletion or symbolic allele in the call).
"""

import math
import re
from collections.abc import Sequence
from dataclasses import dataclass, replace
from functools import lru_cache
from typing import Any

from evehap.adapters.vcf_callers import UNKNOWN_CALLER, caller_fractions
from evehap.core.indels import inserted_after, right_align_insertion, trim_alleles
from evehap.core.profile import HETEROPLASMY_THRESHOLD, AlleleObservation
from evehap.core.roots import rcrs_sequence

# The major allele must carry at least this fraction of the reads (AD) or of the
# caller's allele fraction (see vcf_callers.py) for the site to be called. 0.9 means a minor allele at 10% or more makes
# the site heteroplasmic, the same line as HETEROPLASMY_THRESHOLD in core/profile.py.
MIN_MAJOR_ALLELE_FRACTION = 1.0 - HETEROPLASMY_THRESHOLD

# FILTER values that mean the record passed. A missing FILTER (".") also passes.
PASSING_FILTERS = frozenset({"PASS"})

# Alleles that are bases. Anything else (the spanning deletion "*", symbolic alleles such
# as <NON_REF> or <DEL>, breakends) never becomes a mutation.
_BASE_ALLELE = re.compile(r"^[ACGTN]+$", re.IGNORECASE)

#: How many (genotype, alleles) pairs ``_genotype_call`` remembers. Records are read one
#: at a time for every sample, so those of the record being read are enough; not a
#: threshold on any call
GENOTYPE_CALLS_KEPT = 256

CALLED = "called"
HETEROPLASMIC = "heteroplasmic"
MIXED_GENOTYPE = "mixed_genotype"
UNOBSERVED = "unobserved"


@dataclass(frozen=True)
class SiteCall:
    """One record's answer for one sample.

    Attributes:
        kind: CALLED, HETEROPLASMIC, MIXED_GENOTYPE or UNOBSERVED
        allele_index: Index of the called allele (0 = REF); CALLED only
        fraction: Fraction of the called allele (1.0 when only GT was available)
        fractions: Fraction of every allele, REF first, when AD or AF was used; for
            MIXED_GENOTYPE, an equal share for each allele of the GT
        measured: Whether ``allele_fractions`` gave the record's allele shares (AD, or a
            known caller's fraction field), whatever the call
    """

    kind: str
    allele_index: int = 0
    fraction: float = 1.0
    fractions: tuple[float, ...] = ()
    measured: bool = False


def is_base_allele(allele: str) -> bool:
    """True if the allele is a run of bases rather than ``*`` or a symbolic allele."""
    return bool(_BASE_ALLELE.match(allele))


def record_passes(record: Any) -> bool:
    """True if the record's FILTER is PASS or missing."""
    filters = set(record.filter.keys())
    return not filters or filters <= PASSING_FILTERS


def _complete(values: Sequence[Any | None] | None, length: int) -> list | None:
    """The values if there are ``length`` of them and none is missing, else None."""
    if values is None:
        return None
    present = [value for value in values if value is not None]
    return present if len(present) == len(values) == length else None


def whole_number(value: Any) -> int | None:
    """``value`` if it is an int, else None: a FORMAT field the header does not declare
    is read by htslib as text (TASKS.md B12), and its digits are not a count."""
    return value if isinstance(value, int) and not isinstance(value, bool) else None


def numeric_depth(value: Any) -> float | None:
    """A FORMAT DP as a depth: an int (Type=Integer) or a float (Type=Float, which some
    callers write) of zero or more is used as it is; anything else (text, a list, a
    negative, infinite or NaN number, missing) is None (inf crashed the output
    and nan printed as NaN, which is not JSON). One value declared Number=. is read by
    pysam as a tuple of one, and is that value."""
    if isinstance(value, tuple) and len(value) == 1:
        return numeric_depth(value[0])
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    if not math.isfinite(value) or value < 0:
        return None
    return value


def _depth_fractions(ad: Any, n_alleles: int) -> tuple | None:
    depths = _complete(ad, n_alleles)
    # An undeclared AD is one string, whose characters are not depths
    if depths is None or any(whole_number(depth) is None for depth in depths):
        return None
    total = sum(depths)
    if total <= 0:
        return None
    return tuple(depth / total for depth in depths)


def allele_fractions(
    sample: Any,
    gt: tuple[int | None, ...],
    n_alleles: int,
    caller: str = UNKNOWN_CALLER,
) -> tuple[float, ...] | None:
    """Fraction of each allele, REF first; None if the record does not give them.

    FORMAT AD (read depths) is used first. Without it, the caller's own fraction field
    is read only for a caller whose meaning is known (``vcf_callers``); FORMAT AF from
    any other caller is not read. INFO AF (a population frequency) is never read.
    """
    fractions = _depth_fractions(sample.get("AD"), n_alleles)
    if fractions is None:
        fractions = caller_fractions(caller, sample, gt, n_alleles)
    return fractions


def _call_from_fractions(fractions: tuple[float, ...]) -> SiteCall:
    major = max(range(len(fractions)), key=lambda i: fractions[i])
    if fractions[major] < MIN_MAJOR_ALLELE_FRACTION:
        return SiteCall(HETEROPLASMIC, fractions=fractions)
    return SiteCall(CALLED, allele_index=major, fraction=fractions[major], fractions=fractions)


def _call_from_genotype(gt: tuple[int | None, ...], n_alleles: int) -> SiteCall:
    indices = {i for i in gt if i is not None}
    if len(indices) != len(set(gt)) or max(indices) >= n_alleles:
        # ./1: one allele unknown
        return SiteCall(UNOBSERVED)
    if len(indices) != 1:
        # 0/1 without allele depths: a mixture, with no way to tell which allele dominates
        share = 1.0 / len(indices)
        fractions = tuple(share if i in indices else 0.0 for i in range(n_alleles))
        return SiteCall(MIXED_GENOTYPE, fractions=fractions)
    (index,) = indices
    return SiteCall(CALLED, allele_index=index)


def interpret_sample(record: Any, sample: Any, caller: str = UNKNOWN_CALLER) -> SiteCall | None:
    """What the record says about this sample, read as ``caller`` writes it.

    Returns None when the genotype is missing (``.`` or ``./.``).
    """
    gt = sample.get("GT")
    if gt is None or all(index is None for index in gt):
        return None

    alleles = (record.ref,) + tuple(record.alts or ())
    fractions = allele_fractions(sample, gt, len(alleles), caller)
    if not fractions:
        return _genotype_call(gt, alleles)
    return replace(_observable(_call_from_fractions(fractions), alleles), measured=True)


@lru_cache(maxsize=GENOTYPE_CALLS_KEPT)
def _genotype_call(gt: tuple[int | None, ...], alleles: tuple[str, ...]) -> SiteCall:
    """The call of a genotype with no allele shares. It follows from the genotype and the
    record's alleles alone, so the samples of a record that share a genotype share the
    call (TASKS.md R8); a SiteCall cannot be changed."""
    return _observable(_call_from_genotype(gt, len(alleles)), alleles)


def _observable(call: SiteCall, alleles: tuple[str, ...]) -> SiteCall:
    """``call``, or UNOBSERVED where it names an allele that is not a base."""
    if call.kind == CALLED and not (
        call.allele_index < len(alleles) and is_base_allele(alleles[call.allele_index])
    ):
        return SiteCall(UNOBSERVED)
    if call.kind == MIXED_GENOTYPE and not all(
        is_base_allele(allele) for allele, f in zip(alleles, call.fractions, strict=True) if f
    ):
        return SiteCall(UNOBSERVED)
    return call


def allele_observations(
    pos: int,
    ref: str,
    allele: str,
    freq: float,
    depth: float | None,
    quality: float | None,
    source: str,
) -> tuple[AlleleObservation, ...]:
    """Observations implied by calling ``allele`` at a record with this REF.

    The bases REF and ALT share (VCF padding) are dropped first. Bases replaced one for
    one give an observation each; deleted bases a ``-`` at each deleted position, as
    written. The VCF adapter moves deletions to their 3'-most placement once all the
    sample's records are read (``evehap.adapters.deletions``), because a substitution in
    another record can stop the move. Inserted bases come from ``inserted_bases``.
    """

    def observe(at: int, ref_base: str, alt_base: str) -> AlleleObservation:
        return AlleleObservation(
            position=at,
            ref_allele=ref_base.upper(),
            alleles={alt_base.upper(): freq},
            depth=depth,
            quality=quality,
            source=source,
        )

    pos, ref, allele = trim_alleles(pos, ref, allele)
    # REF and the allele may differ in length: their shared prefix is compared here, and
    # REF's extra bases are deleted below
    replaced = tuple(
        observe(pos + i, r, a) for i, (r, a) in enumerate(zip(ref, allele, strict=False)) if r != a
    )
    deleted = tuple(observe(pos + i, ref[i], "-") for i in range(len(allele), len(ref)))
    return replaced + deleted


def inserted_bases(pos: int, ref: str, allele: str) -> tuple[int, str] | None:
    """(anchor, bases) if calling ``allele`` at a record with this REF inserts bases.

    After dropping VCF padding (``trim_alleles``), the ALT bases beyond REF's length are
    read as inserted after the last REF base, then moved to their 3'-most anchor in rCRS.
    """
    reference = rcrs_sequence()
    trimmed = inserted_after(*trim_alleles(pos, ref, allele), len(reference))
    if trimmed is None:
        return None
    return right_align_insertion(*trimmed, reference)


def site_depth(sample: Any, n_alleles: int) -> float | None:
    """A mixed site's depth for the report (TASKS.md H3): its allele depths summed when
    ``AD`` gives one whole number per allele, else ``DP`` (``numeric_depth``)."""
    depths = _complete(sample.get("AD"), n_alleles)
    if depths is not None and all(whole_number(depth) is not None for depth in depths):
        return float(sum(depths))
    return numeric_depth(sample.get("DP"))


def one_base_alleles(pos: int, alleles: Sequence[str]) -> tuple[str, ...] | None:
    """``alleles`` (REF first) as the one base each has at ``pos``, when every ALT trimmed
    against REF (``trim_alleles``: the padding and shared bases dropped) is one base at
    ``pos`` itself: ``AC`` and ``GC`` are ``A`` and ``G``. None for an indel (``A`` and
    ``AC``) or a change elsewhere in the record (TASKS.md H3)."""
    ref = alleles[0]
    bases = [ref[:1].upper()]
    for alt in alleles[1:]:
        at, trimmed_ref, trimmed_alt = trim_alleles(pos, ref, alt)
        if at != pos or len(trimmed_ref) != 1 or len(trimmed_alt) != 1:
            return None
        bases.append(trimmed_alt)
    return tuple(bases)


def heteroplasmic_observation(
    pos: int,
    alleles: Sequence[str],
    fractions: Sequence[float],
    source: str,
    depth: float | None = None,
) -> AlleleObservation:
    """An observation that records a heteroplasmic site's alleles for reporting only. Each
    allele is its one base at ``pos`` where every allele is one there (``one_base_alleles``),
    else as the record writes it, so an indel's padded REF (``A`` of ``A`` > ``AC``) is never
    read as a base (TASKS.md H3)."""
    alleles = one_base_alleles(pos, alleles) or alleles
    present = {allele.upper(): f for allele, f in zip(alleles, fractions, strict=True) if f > 0}
    return AlleleObservation(
        position=pos,
        ref_allele=alleles[0][0].upper(),
        alleles=present,
        depth=depth,
        source=source,
    )
