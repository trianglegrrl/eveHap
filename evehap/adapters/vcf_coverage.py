"""Which positions a VCF observes: gVCF reference blocks and a callable-regions BED
(TASKS.md H1).

A plain VCF lists variants and never says which positions were sequenced: eveHap reads
an unlisted position as the reference and does not measure the coverage. Two inputs say
more, and with either the coverage is measured and every other position is unobserved:

- A gVCF. A reference block is a record whose ALTs are only ``<NON_REF>`` (GATK) or
  ``<*>`` (DeepVariant, bcftools), or that has no ALT (Strelka2), with INFO ``END``. A
  block observes POS..END as the reference for a sample whose genotype there is a
  reference call with evidence (``block_has_evidence``). Every record the sample has a
  genotype at observes its REF's positions; a no-call, a mixed site or a conflict there
  is still unobserved. A file is a gVCF when any of its mtDNA records is a block, so a
  plain VCF, whatever its header, is read as before.
- A callable-regions BED (``--callable-bed``): only its positions are observed. Calls
  outside it are not scored. With a gVCF, a position must be in both.
"""

import re
from typing import Any, Dict, FrozenSet, Optional

from evehap.adapters.contigs import is_mtdna_name
from evehap.adapters.vcf_calls import CALLED, SiteCall, whole_number
from evehap.adapters.vcf_text import text_lines
from evehap.core.profile import MTDNA_LENGTH, AlleleObservation, AlleleProfile
from evehap.errors import InputError

#: ALT alleles that stand for "any allele but REF" in a reference block
REF_BLOCK_ALLELES = frozenset({"<NON_REF>", "<*>"})

#: INFO END as written, for a header that does not declare it (htslib then ignores it)
_END_FIELD = re.compile(r"(?:^|;)END=([^;]*)")

#: INFO fields holding a block's least depth, for a sample with no depth in FORMAT
INFO_DEPTHS = ("MIN_DP", "MinDP")

#: BED lines that hold no interval
_BED_HEADERS = ("#", "track", "browser")


def is_block_shaped(record: Any) -> bool:
    """True if the record's ALTs are only reference-block alleles, or it has none."""
    return all(alt in REF_BLOCK_ALLELES for alt in record.alts or ())


def block_end(record: Any, block_seen: bool, end_declared: bool) -> Optional[int]:
    """The END of a reference block, or None if the record is not one.

    htslib folds a declared END (``end_declared``: the header declares INFO END) into
    the record's length, and hides one equal to POS, so the INFO text is read: always
    for a record whose ALTs are ``<NON_REF>`` or ``<*>`` (written by gVCF callers, and
    by ``bcftools mpileup`` before ``bcftools call``; rare in a plain called VCF), and
    for a record with no ALT (every reference site of an all-sites VCF) only once a
    block has been seen or when END is not declared. An END that is not a position in
    POS..16569 makes the record no block while no block has been seen (``block_seen``),
    so a plain VCF is read as before whatever its INFO holds; in a gVCF it is refused.

    Raises:
        InputError: If a block of a gVCF ends before its POS or past 16569
    """
    if not is_block_shaped(record):
        return None
    # A record with a symbolic ALT is a block whenever it has an END: its text is read,
    # as htslib hides a declared END equal to POS. A record with no ALT, as an all-sites
    # VCF writes every reference site, is read without its text until a block is seen:
    # one of one position then reads as an ordinary record of the same span
    folded_only = end_declared and not block_seen and not record.alts
    written = _written_end(record, folded_only)
    if written is None:
        return None
    end = _position(written)
    if end is not None and record.pos <= end <= MTDNA_LENGTH:
        return end
    if not block_seen:
        return None
    raise InputError(
        f"VCF reference block at {record.chrom}:{record.pos} has END={written}: a block "
        f"must end at or after its POS and at most at {MTDNA_LENGTH}, rCRS's last position; "
        "correct the END, or make the gVCF again"
    )


def _position(text: str) -> Optional[int]:
    """``text`` as an integer, or None if it is not one."""
    try:
        return int(text)
    except ValueError:
        return None


def _written_end(record: Any, folded_only: bool) -> Optional[str]:
    """The record's INFO END as written, or None if it has none; with ``folded_only``,
    only an END htslib folded into the record's length is read, not the text."""
    if record.rlen != len(record.ref or ""):
        return str(record.stop)
    if folded_only:
        return None
    columns = str(record).split("\t")
    match = _END_FIELD.search(columns[7]) if len(columns) > 7 else None
    return None if match is None else match.group(1)


def block_has_evidence(sample: Any, record: Any) -> bool:
    """False if the sample's block shows no evidence for the reference: a least depth
    (FORMAT MIN_DP, else DP) of 0, or a GQ of 0. Any other GQ or depth counts, as eveHap
    applies no GQ or depth threshold to any VCF record. With neither depth in FORMAT, a
    file of one sample is judged by INFO MIN_DP (or MinDP), as ``bcftools call --gvcf``
    writes it; INFO is the site's, so it is not read for one of several samples."""
    depth = sample.get("MIN_DP")
    if depth is None:
        depth = sample.get("DP")
    if depth is None and len(record.samples) == 1:
        depth = _info_depth(record)
    return all(whole_number(_one(value)) != 0 for value in (depth, sample.get("GQ")))


def _one(value: Any) -> Any:
    """A field declared Number=. holding one value, which pysam reads as a tuple of one,
    as that value (as ``vcf_calls.numeric_depth`` reads FORMAT DP); anything else as it is."""
    if isinstance(value, tuple) and len(value) == 1:
        return value[0]
    return value


def _info_depth(record: Any) -> Any:
    """The record's INFO MIN_DP, else MinDP, else None."""
    for key in INFO_DEPTHS:
        try:
            value = record.info.get(key)
        except (KeyError, ValueError):  # not declared
            value = None
        if value is not None:
            return value
    return None


def read_callable_bed(path: str) -> FrozenSet[int]:
    """The rCRS positions (1-based) in a BED's intervals on the mtDNA contig.

    Intervals are 0-based and end-exclusive, on a contig named as the mtDNA (``chrM``,
    ``MT``, ``NC_012920.1``...), fields separated by tabs or spaces. A line on any other
    contig is skipped unread, so a genome-wide BED can be given, and so is a header line
    (``chrom start end``); comment, ``track``, ``browser`` and blank lines are skipped, and
    an empty interval (start equal to end). A gzipped BED is read.

    Raises:
        InputError: If an mtDNA line is not an interval, has a negative start, wraps the
            origin or reaches past 16569, or no interval is on the mtDNA
        OSError: If the file cannot be read
    """
    positions: set = set()
    for number, line in enumerate(text_lines(path), start=1):
        fields = line.split()
        if not fields or fields[0].startswith(_BED_HEADERS) or not is_mtdna_name(fields[0]):
            continue
        start, end = _interval(path, number, fields)
        positions.update(range(start + 1, end + 1))
    if not positions:
        raise InputError(
            f"{path}: the callable-regions BED has no interval on the mtDNA (a contig named "
            "chrM, MT, NC_012920 or another rCRS name) that holds a position; name the mtDNA "
            "intervals' contig chrM or MT, or leave --callable-bed out"
        )
    return frozenset(positions)


def callable_regions(
    callable_bed: Optional[str], callable_positions: Optional[FrozenSet[int]]
) -> Optional[FrozenSet[int]]:
    """The callable positions from a BED path or as given (1-based), or None for neither.

    Raises:
        InputError: If both are given, the positions are none, not all integers or not
            all in 1-16569, or the BED cannot be read as one (``read_callable_bed``)
    """
    if callable_bed and callable_positions is not None:
        raise InputError("Give a callable-regions BED or its positions, not both")
    if callable_bed:
        return read_callable_bed(callable_bed)
    if callable_positions is None:
        return None
    if not callable_positions:
        raise InputError("The callable positions hold no position")
    if not all(isinstance(p, int) and not isinstance(p, bool) for p in callable_positions):
        raise InputError("Callable positions must be integers (1-based rCRS positions)")
    if not all(1 <= p <= MTDNA_LENGTH for p in callable_positions):
        raise InputError(f"Callable positions must be rCRS positions 1-{MTDNA_LENGTH}")
    return frozenset(callable_positions)


def _interval(path: str, number: int, fields: list) -> tuple:
    """(start, end) of an mtDNA BED line, checked.

    Raises:
        InputError: If the line has no start and end, or they are not an interval in rCRS
    """
    try:
        start, end = int(fields[1]), int(fields[2])
    except (IndexError, ValueError) as e:
        raise InputError(
            f"{path}: line {number} is not a BED interval (contig, start and end); correct "
            "the line, or leave --callable-bed out"
        ) from e
    if start < 0:
        raise InputError(
            f"{path}: line {number}: the interval starts at {start}, a negative position; "
            "a BED start counts from 0"
        )
    if start > end:
        raise InputError(
            f"{path}: line {number}: the interval {start}-{end} ends before it starts; an "
            f"interval across the origin must be given as two: split it at the origin "
            f"({start}-{MTDNA_LENGTH} and 0-{end})"
        )
    if end > MTDNA_LENGTH:
        raise InputError(
            f"{path}: line {number}: the interval ends at {end}, past rCRS's {MTDNA_LENGTH} "
            "positions: the BED is not in rCRS coordinates (hg19's chrM has 16,571); give a "
            "BED in rCRS coordinates, or leave --callable-bed out"
        )
    return start, end


def new_observed() -> bytearray:
    """Positions 1-16569 a sample's records observe, as flags (index 0 unused)."""
    return bytearray(MTDNA_LENGTH + 1)


def note_observed(
    observed: bytearray, record: Any, sample: Any, call: SiteCall, end: Optional[int]
) -> None:
    """Flag the positions the record observes for the sample (``call`` its reading): its
    REF's, or for a reference block (``end`` given) POS..END. A reference call observes
    them only with evidence for it (``block_has_evidence``): a gVCF merged from several
    samples (CombineGVCFs, ``bcftools merge --gvcf``) splits a sample's zero-depth block
    at another sample's variant, giving it a ``0/0`` with no reads on that record. A
    block observes nothing unless the call is the reference."""
    reference = call.kind == CALLED and call.allele_index == 0
    if reference and not block_has_evidence(sample, record):
        return
    if end is None:
        last = record.pos + len(record.ref) - 1
    elif reference:
        last = end
    else:
        return
    observed[record.pos : last + 1] = b"\x01" * (last + 1 - record.pos)


def meets(record: Any, callable_positions: Optional[FrozenSet[int]]) -> bool:
    """True if a BED is given and the record's REF has a position in it."""
    if callable_positions is None:
        return False
    return any(p in callable_positions for p in range(record.pos, record.pos + len(record.ref)))


def observes(call: SiteCall, sample: Any, record: Any) -> bool:
    """True if the call shows the sample's allele at the record: an ALT called, or the
    reference with evidence for it (``block_has_evidence``). A half call (``./1``), a
    mixed site or a reference call with no reads does not."""
    if call.kind != CALLED:
        return False
    return call.allele_index > 0 or block_has_evidence(sample, record)


def observed_positions(
    observed: Optional[bytearray], callable_positions: Optional[FrozenSet[int]]
) -> Optional[FrozenSet[int]]:
    """The positions a sample is observed at, or None when the VCF does not say (a plain
    VCF without a BED, read as before).

    Args:
        observed: The flags of ``note_observed`` for a gVCF, None for a plain VCF
        callable_positions: The BED's positions, or None
    """
    if observed is None and callable_positions is None:
        return None
    seen = (
        frozenset(i for i in range(1, MTDNA_LENGTH + 1) if observed[i])
        if observed is not None
        else frozenset(range(1, MTDNA_LENGTH + 1))
    )
    return seen if callable_positions is None else seen & callable_positions


def mask_unobserved(
    profile: AlleleProfile, called_at: Dict[int, AlleleObservation], observed: FrozenSet[int]
) -> Dict[int, AlleleObservation]:
    """Mark every position not in ``observed`` unobserved, drop the insertions anchored
    and the mixed sites written there, and return the calls in ``observed``; the
    profile's coverage is then measured."""
    for position in range(1, MTDNA_LENGTH + 1):
        if position not in observed:
            profile.mark_unobserved(position)
    for anchor in [a for a in profile.insertions if a not in observed]:
        del profile.insertions[anchor]
    profile.heteroplasmic_sites = {
        p: obs for p, obs in profile.heteroplasmic_sites.items() if p in observed
    }
    profile.coverage_is_measured = True
    return {p: obs for p, obs in called_at.items() if p in observed}
