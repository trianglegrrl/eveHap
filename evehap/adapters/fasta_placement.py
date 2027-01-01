"""Where a FASTA record lies on the circular reference, and on which strand (TASKS.md B4).

A record may be the reverse complement of the genome, or start elsewhere on the circle
than position 1 (a rotated genome, or a control-region fragment read across the origin,
16024-16569 then 1-576). Aligned as given, a reverse complement made the aligner fail
(it counted its optimal alignments past 2**63) and a rotated genome gave a wrong call.

Each ANCHOR_LENGTH-base stretch of the record that occurs once in the reference says
where the record's first base would be; the strand with more such anchors is the
record's. A fragment is rotated when its anchors show that it runs across the origin,
its first anchor giving the start. A complete genome that does not start at the origin
(rotated, or with bases before position 1, or a trimmed start) is cut at the anchor
nearest the middle of the reference, so that its own start and end, wherever they lie,
meet inside the alignment (``fasta_junction`` reads them there). A record with fewer
than MIN_ANCHORS anchors on both strands (a short one, or one whose variants lie closer
together than ANCHOR_LENGTH) is refused at once if it is long (MAX_UNANCHORED_LENGTH,
MAX_JUDGED_LENGTH, MAX_JUDGED_BASES), else
judged by its best local alignment to the reference instead: it is turned if that is better on the other strand, and refused as not human
mtDNA if it scores less than MIN_LOCAL_SCORE per base. One with fewer than
MIN_CHECKED_BASES bases of A, C, G and T is read as given.
"""

import re
from collections import Counter
from functools import lru_cache
from importlib import import_module
from types import ModuleType
from typing import Any, NamedTuple

from evehap.adapters.aligner_threads import one_thread, pairwise_aligner
from evehap.adapters.fasta_switch import FAST, REFERENCE
from evehap.core.letter_case import upper_case
from evehap.core.profile import MTDNA_LENGTH
from evehap.errors import InputError

#: Stands for parasail before the first alignment asks for it
NOT_LOADED: Any = object()
#: parasail once loaded, None where it is not installed or its library fails to load (no
#: wheel for some machines: Apple silicon, ARM Linux, musl), when Biopython scores
parasail: Any = NOT_LOADED


def parasail_module() -> ModuleType | None:
    """parasail, imported on the first alignment and not before, so a BAM or VCF run never
    loads it or numpy (TASKS.md L18); None where it cannot be imported."""
    global parasail
    if parasail is NOT_LOADED:
        parasail = _import_parasail()
    loaded: ModuleType | None = parasail
    return loaded


def _import_parasail() -> ModuleType | None:
    """Import parasail with one thread (``one_thread``)."""
    with one_thread():
        try:
            return import_module("parasail")
        except (ImportError, OSError):
            return None


#: Bases in an anchor. Every 16-base stretch of rCRS already occurs once in it (at 12
#: bases, 58 do not); 20 leaves room, and a 20-base stretch of random DNA matches one by
#: chance with probability 16,569 / 4**20 = 1.5e-8, so a random genome has none
ANCHOR_LENGTH = 20

#: What to do about a record that does not look like human mtDNA (TASKS.md M7)
NOT_MTDNA_FIX = "check that the record is human mtDNA, and leave it out if it is not"
#: Anchors a strand needs before the record is turned or rotated by them alone: with
#: chance anchors that rare, 10 is little more than an error-free 29-base stretch. A
#: record with fewer is judged by its best local alignment instead
MIN_ANCHORS = 10
#: Bases of A, C, G and T a record needs before it is judged: random DNA of 50 bases
#: scores at most 0.36 per base on either strand (2,000 seeds), still well below
#: MIN_LOCAL_SCORE; shorter, chance matches weigh more. A shorter record is read as given
MIN_CHECKED_BASES = 50
#: Best local alignment score (+1 a match, -1 a mismatch, -4 to open a gap, -1 to
#: extend it; N scores 0) per base of A, C, G and T that a record judged needs on one
#: strand to be human mtDNA. Measured: every window of 100-200 bases of the 3,525
#: distinct control regions of both trees with fewer than MIN_ANCHORS anchors scores at
#: least 0.80, human 100-200 bp reads with 10% of their bases wrong at least 0.68
#: (40,000 reads); random, shuffled, reversed or complemented DNA of 60-2,000 bases at
#: most 0.32 (100 seeds each), rCRS with 40% of its bases substituted 0.20. Half lies
#: between them
MIN_LOCAL_SCORE = 0.5
#: The local alignment scores MIN_LOCAL_SCORE was measured with (chosen with it in B4,
#: 0f00b19; see TASKS.md B4 and I13): a gap costs LOCAL_OPEN_GAP_SCORE for its first base
#: and LOCAL_EXTEND_GAP_SCORE for each further one, by Biopython and by parasail alike
LOCAL_MATCH_SCORE = 1
LOCAL_MISMATCH_SCORE = -1
LOCAL_OPEN_GAP_SCORE = -4
LOCAL_EXTEND_GAP_SCORE = -1
#: Bases in stretches of A, C, G and T long enough to hold an anchor (ANCHOR_LENGTH or
#: more without another character) above which a record with fewer than MIN_ANCHORS
#: anchors is refused without being judged: judging aligns it against the whole circular
#: reference, which took 168 s for a random 1-Mb record. Human records (windows of
#: 200-16,500 bases of the 6,454 distinct node sequences, clean or with 10% errors
#: including indels, N-masked in islands or base by base; 27,816 records) with more than
#: 1,000 such bases have at least 11 anchors, with more than 2,000 at least 52. Judging a
#: 2,000-base record takes 0.2 s
MAX_JUDGED_BASES = 2000
#: Bases other than N above which a record with fewer than MIN_ANCHORS anchors is refused
#: without being judged: two genomes (Ns padding a masked genome do not count). One with
#: an N every 15 bases has no stretch MAX_JUDGED_BASES counts, and judging took about 3
#: minutes per Mb; a genome N-masked base by base, the longest record judged and read, is
#: one genome. Judging this length takes about 6 s
MAX_JUDGED_LENGTH = 2 * MTDNA_LENGTH
#: Length, Ns between its first and last other base included, above which a record with
#: fewer than MIN_ANCHORS anchors is refused without being judged: three genomes. The
#: Ns at a record's ends are neither counted nor judged (``_judged_reverse``), nor, in
#: a record longer than this, aligned when it is read: a masked genome with 500 kb of N
#: on each side is judged and read in seconds (it took 155 s to judge
#: and 64 s to read with them)
MAX_UNANCHORED_LENGTH = 3 * MTDNA_LENGTH
#: Bases of leeway for indels between anchors: an anchor whose start is within this of
#: the most common start agrees with it. The indels between a record's first anchor and
#: most of the others sum to far less: the largest common one, 8281-8289d, is 9 bases,
#: and the control-region C-tract length variants a few more
INDEL_SLACK = 50
#: A record within this many bases of the reference's length is a complete circular
#: genome: aligned end to end, and reference bases it lacks at its ends are deleted
#: (16569d). A shorter record is a fragment: aligned semi-globally, and the reference
#: positions beyond its ends are not observed (TASKS.md B4). Every genome of both trees
#: is 16,559-16,587 bases (-10 to +18 against rCRS); 50 keeps them all complete with
#: room for a few trimmed end bases, and a record missing more than 50 is a fragment
COMPLETE_GENOME_SLACK = 50

#: Warning code: the record was the reverse complement of the genome, and was read turned
REVERSE_COMPLEMENTED = "REVERSE_COMPLEMENTED"
#: Warning code: the record started elsewhere than position 1 and was read around the origin
ROTATED = "ROTATED"

_ANCHORABLE = re.compile(f"[ACGT]{{{ANCHOR_LENGTH},}}")
_COMPLEMENT = str.maketrans("ACGTUNRYKMSWBDHVacgtunrykmswbdhv", "TGCAANYRMKSWVHDBtgcaanyrmkswvhdb")


#: Anchors: (index in the record, index in the reference), in record order
Anchors = list[tuple[int, int]]


class Placement(NamedTuple):
    """A record as it is read: on the reference's strand, aligned to the reference
    started at index ``rotation`` (0-based), and the warning codes saying what was done
    to it. For a complete genome cut at an anchor, ``cut`` is the index of the turned
    record at which ``sequence`` starts (ROTATED is then decided by
    ``fasta_junction.junction``)."""

    sequence: str
    rotation: int
    warnings: tuple[str, ...]
    cut: int | None = None


class Placed(NamedTuple):
    """A placement, and what was found on the way that the alignment can use."""

    placement: Placement
    #: The anchors of ``placement.sequence`` on the circular reference as it is written
    #: (not rotated), for the chain (``fasta_alignment.anchor_chain``). None where they
    #: are not the chain's to take: a genome that was cut (they were found before the
    #: cut), a reference that is not ``stretches_sound``, and the reference reader
    anchors: Anchors | None = None


def reverse_complement(sequence: str) -> str:
    """The reverse complement, IUPAC codes included; other characters kept as they are."""
    return sequence.translate(_COMPLEMENT)[::-1]


@lru_cache(maxsize=4)
def _anchor_index(reference: str) -> dict[str, int]:
    """Each ANCHOR_LENGTH-base stretch occurring once on the circular ``reference``, and
    its 0-based start."""
    circular = reference.upper() + reference[: ANCHOR_LENGTH - 1].upper()
    starts: dict[str, list[int]] = {}
    for start in range(len(reference)):
        starts.setdefault(circular[start : start + ANCHOR_LENGTH], []).append(start)
    return {kmer: found[0] for kmer, found in starts.items() if len(found) == 1}


@lru_cache(maxsize=4)
def stretches_sound(reference: str) -> bool:
    """Whether every ANCHOR_LENGTH-base stretch of the circular ``reference`` occurs once
    on it, and none is the reverse complement of one. Both hold for the rCRS, and the
    fast reader's shortcuts rest on them (TASKS.md R25): a stretch of a record and the
    same stretch turned are then never both anchors, and a stretch found on the circle is
    the only one of its kind in the reference however it is rotated."""
    index = _anchor_index(reference)
    return len(index) == len(reference) and not any(
        reverse_complement(stretch) in index for stretch in index
    )


def _anchors(sequence: str, reference: str) -> list[tuple[int, int]]:
    """For each anchor of ``sequence`` in record order, its index in the record and in
    the reference."""
    index = _anchor_index(reference)
    upper = upper_case(sequence)
    return [
        (i, index[upper[i : i + ANCHOR_LENGTH]])
        for i in range(len(upper) - ANCHOR_LENGTH + 1)
        if upper[i : i + ANCHOR_LENGTH] in index
    ]


def _found_anchors(sequence: str, reference: str) -> list[tuple[int, int]]:
    """What ``_anchors`` gives, with each stretch of the record cut out and looked up
    once, not twice or three times (TASKS.md R13)."""
    found = _anchor_index(reference).get
    upper = upper_case(sequence)
    return [
        (i, ref)
        for i in range(len(upper) - ANCHOR_LENGTH + 1)
        if (ref := found(upper[i : i + ANCHOR_LENGTH])) is not None
    ]


def place(sequence: str, reference: str, engine: str = FAST) -> Placement:
    """How to read ``sequence`` against the circular ``reference``: as given, turned to
    the reference's strand, and/or rotated so that it is read around the origin.
    ``engine`` is the reader (``fasta_switch``): the two find the same anchors and the
    same agreeing ones, the fast one with less work (``placed``).

    Raises:
        ValueError: If the record does not look like human mtDNA
    """
    return placed(sequence, reference, engine).placement


def placed(sequence: str, reference: str, engine: str = FAST) -> Placed:
    """``place``, with the anchors it found for the alignment to use.

    Raises:
        ValueError: If the record does not look like human mtDNA
    """
    sound = engine != REFERENCE and stretches_sound(reference)
    read, anchors, turn = _strand(sequence, reference, engine, sound)
    if not anchors:
        return Placed(Placement(read, 0, turn), anchors if sound else None)
    if len(read) >= len(reference) - COMPLETE_GENOME_SLACK:
        placement = _cut_genome(read, anchors, len(reference), turn, engine)
        # A cut genome's anchors are not those found: it is another text, or the same
        # text (cut at its first base) against a reference that starts elsewhere
        return Placed(placement, anchors if sound and placement.cut is None else None)
    rotation = _rotation(anchors, len(reference), engine)
    placement = Placement(read, rotation, turn + (ROTATED,) * bool(rotation))
    return Placed(placement, anchors if sound else None)


def _strand(
    sequence: str, reference: str, engine: str, sound: bool
) -> tuple[str, Anchors, tuple[str, ...]]:
    """The record on the strand with more anchors (as given, if as many), those anchors,
    and the warning if it was turned.

    Where the reference is ``sound``, a window of the record and the same window turned
    are never both anchors, so the anchors of the two strands sum to no more than the
    record's windows: a record with half its windows anchors as given has no more turned,
    and is not turned to be looked at.

    Raises:
        ValueError: If the record does not look like human mtDNA
    """
    anchors_of = _anchors if engine == REFERENCE else _found_anchors
    forward = anchors_of(sequence, reference)
    windows = len(sequence) - ANCHOR_LENGTH + 1
    if sound and len(forward) >= MIN_ANCHORS and 2 * len(forward) >= windows:
        return sequence, forward, ()
    turned = reverse_complement(sequence)
    backward = anchors_of(turned, reference)
    if max(len(forward), len(backward)) >= MIN_ANCHORS:
        reverse = len(backward) > len(forward)
    else:
        _check_unanchored_length(sequence, max(len(forward), len(backward)))
        reverse = _judged_reverse(sequence, turned, reference)
    if reverse:
        return turned, backward, (REVERSE_COMPLEMENTED,)
    return sequence, forward, ()


def _cut_genome(
    read: str,
    anchors: list[tuple[int, int]],
    reference_length: int,
    warnings: tuple[str, ...],
    engine: str = FAST,
) -> Placement:
    """A complete genome whose first agreeing anchor puts its start at the origin and
    whose last leaves no more bases after it than the reference has, as given; any other
    (rotated, or with bases before or after the genome) cut at its agreeing anchor
    nearest the middle of the reference (the same anchor however the record is rotated,
    and far from the origin)."""
    agreeing = _agreeing(anchors, reference_length, engine)
    first_index, first_ref = agreeing[0]
    last_index, last_ref = agreeing[-1]
    runs_on = len(read) - last_index > reference_length - last_ref
    if first_ref == first_index % reference_length and not runs_on:
        return Placement(read, 0, warnings)
    middle = reference_length // 2
    cut, start = min(agreeing, key=lambda anchor: abs(anchor[1] - middle))
    return Placement(read[cut:] + read[:cut], start, warnings, cut)


def _check_unanchored_length(sequence: str, anchors: int) -> None:
    """Refuse a record with too few anchors to place it that is longer than
    MAX_UNANCHORED_LENGTH without the Ns at its ends (they are not judged), or has more
    than MAX_JUDGED_LENGTH bases other than N, or whose stretches that could hold one
    sum to more than MAX_JUDGED_BASES: a human record that long has dozens.

    Raises:
        ValueError: If the record is that long, has that many bases, or has more than
            MAX_JUDGED_BASES such bases
    """
    judged = len(sequence.strip("Nn"))  # the Ns at its ends are not judged
    if judged > MAX_UNANCHORED_LENGTH:
        raise InputError(
            f"does not look like human mtDNA: only {anchors} of its {ANCHOR_LENGTH}-base "
            f"stretches occur in the reference, and at {judged:,} bases from its first "
            f"base other than N to its last, Ns between included, it is longer than any "
            f"mtDNA record ({MAX_UNANCHORED_LENGTH:,}); {NOT_MTDNA_FIX}"
        )
    bases = len(sequence) - upper_case(sequence).count("N")
    if bases > MAX_JUDGED_LENGTH:
        raise InputError(
            f"does not look like human mtDNA: only {anchors} of its {ANCHOR_LENGTH}-base "
            f"stretches occur in the reference, and with {bases:,} bases other than N it is "
            f"longer than any mtDNA record ({MAX_JUDGED_LENGTH:,}); {NOT_MTDNA_FIX}"
        )
    anchorable = sum(len(stretch) for stretch in _ANCHORABLE.findall(upper_case(sequence)))
    if anchorable > MAX_JUDGED_BASES:
        raise InputError(
            f"does not look like human mtDNA: {anchorable:,} of its {len(sequence):,} bases "
            f"lie in stretches of {ANCHOR_LENGTH} or more without an N, but only {anchors} "
            f"of its {ANCHOR_LENGTH}-base stretches occur in the reference (a human record "
            f"with more than {MAX_JUDGED_BASES:,} such bases has dozens); {NOT_MTDNA_FIX}"
        )


def _judged_reverse(sequence: str, turned: str, reference: str) -> bool:
    """Whether a record with too few anchors to place it reads better turned, by its
    best local alignment on each strand; False if it is too short to judge.

    Raises:
        ValueError: If neither strand scores MIN_LOCAL_SCORE per base
    """
    bases = sum(base in "ACGT" for base in upper_case(sequence))
    if bases < MIN_CHECKED_BASES:
        return False
    # The Ns at its ends score nothing in a local alignment, and are not aligned
    forward = _local_score(upper_case(sequence).strip("N"), reference)
    backward = _local_score(upper_case(turned).strip("N"), reference)
    best = max(forward, backward)
    if best < MIN_LOCAL_SCORE * bases:
        raise InputError(
            f"does not look like human mtDNA: its best match to the reference on either "
            f"strand scores {best:.0f} over its {bases:,} bases (+1 a matching base, -1 "
            f"a mismatch; a human sequence scores at least {MIN_LOCAL_SCORE:.0%} of "
            f"its bases); {NOT_MTDNA_FIX}"
        )
    return backward > forward


def _local_score(sequence: str, reference: str) -> float:
    """The best local alignment score of ``sequence`` (gaps removed) anywhere on the
    circular ``reference``: by parasail's striped Smith-Waterman where it is installed
    (0.2 s for a genome masked base by base; TASKS.md F1), else by Biopython's aligner
    (1.5-5 s), with the same scoring and so the same score."""
    record = upper_case(sequence).replace("-", "").replace(".", "")
    circular = reference.upper() + reference[: len(record)].upper()
    aligner = parasail_module()
    if aligner is None:
        return _biopython_local_score(record, circular)
    return _parasail_local_score(aligner, record, circular)


def _biopython_local_score(record: str, circular: str) -> float:
    """The best local alignment score of ``record`` on ``circular``, by Biopython."""
    return float(_local_aligner().score(circular, record))


def _parasail_local_score(parasail: Any, record: str, circular: str) -> float:
    """The best local alignment score of ``record`` on ``circular`` by parasail, scored as
    ``_local_aligner`` scores: +1 the same character, -1 another, 0 a pair with an N; a
    gap -4, and -1 each further base. ``sat`` redoes it in 32 bits if 16 overflow."""
    alphabet = "".join(sorted(set(record) | set(circular)))
    matrix = parasail.matrix_create(alphabet, LOCAL_MATCH_SCORE, LOCAL_MISMATCH_SCORE)
    if "N" in alphabet:
        wildcard = alphabet.index("N")
        for other in range(len(alphabet)):
            matrix[wildcard, other] = 0
            matrix[other, wildcard] = 0
    # parasail takes the gap penalties as positive numbers
    opening, extension = -LOCAL_OPEN_GAP_SCORE, -LOCAL_EXTEND_GAP_SCORE
    return float(parasail.sw_striped_sat(record, circular, opening, extension, matrix).score)


@lru_cache(maxsize=1)
def _local_aligner() -> Any:
    """The aligner MIN_LOCAL_SCORE is measured with."""
    aligner = pairwise_aligner()
    aligner.mode = "local"
    aligner.match_score = LOCAL_MATCH_SCORE
    aligner.mismatch_score = LOCAL_MISMATCH_SCORE
    aligner.open_gap_score = LOCAL_OPEN_GAP_SCORE
    aligner.extend_gap_score = LOCAL_EXTEND_GAP_SCORE
    aligner.wildcard = "N"
    return aligner


def _rotation(anchors: list[tuple[int, int]], reference_length: int, engine: str = FAST) -> int:
    """Where to start the reference so that the record does not cross its end: the
    record's start, from its first anchor agreeing with most of the others, if those
    anchors run across the origin; else 0."""
    agreeing = _agreeing(anchors, reference_length, engine)
    if not _crosses_origin([ref for _, ref in agreeing], reference_length):
        return 0
    index, ref = agreeing[0]
    return (ref - index) % reference_length


def _agreeing(
    anchors: list[tuple[int, int]], reference_length: int, engine: str = FAST
) -> list[tuple[int, int]]:
    """The anchors, in record order, whose start (where they put the record's first
    base) is within INDEL_SLACK of the most common one (of two as common, the one seen
    first). The fast reader measures each different start once, not each anchor
    (``_agreeing_by_start``)."""
    if engine == FAST:
        return _agreeing_by_start(anchors, reference_length)
    starts = [(ref - i) % reference_length for i, ref in anchors]
    common, _ = Counter(starts).most_common(1)[0]
    return [
        anchor
        for start, anchor in zip(starts, anchors, strict=True)
        if _distance(start, common, reference_length) <= INDEL_SLACK
    ]


def _agreeing_by_start(anchors: list[tuple[int, int]], reference_length: int) -> Anchors:
    """What ``_agreeing`` gives, with the arithmetic done once for each different start
    (a genome's 16,000 anchors have a handful): the anchors are counted by the difference
    of their two indices, and the differences brought onto the circle, in the order they
    were first seen, so that of two starts as common the first seen is still the one."""
    differences = [ref - i for i, ref in anchors]
    counts: dict[int, int] = {}
    for difference, count in Counter(differences).items():
        start = difference % reference_length
        counts[start] = counts.get(start, 0) + count
    common = max(counts, key=counts.__getitem__)  # the first of those counted most
    near = {start for start in counts if _distance(start, common, reference_length) <= INDEL_SLACK}
    if len(near) == len(counts):
        return list(anchors)
    agreeing = {
        difference for difference in set(differences) if difference % reference_length in near
    }
    return [
        anchor
        for difference, anchor in zip(differences, anchors, strict=True)
        if difference in agreeing
    ]


def _crosses_origin(positions: list[int], reference_length: int) -> bool:
    """Whether anchors at these reference indices, in record order, run across the
    origin: one spans it, or one lies far before the one ahead of it in the record. Two
    agreeing anchors fall back by at most twice INDEL_SLACK (a short duplication) unless
    the record crosses the origin between them; then they fall back by most of the
    genome, so half of it tells the two apart."""
    spans = any(ref + ANCHOR_LENGTH > reference_length for ref in positions)
    fall = reference_length // 2
    return spans or any(b < a - fall for a, b in zip(positions, positions[1:], strict=False))


def _distance(a: int, b: int, length: int) -> int:
    """Distance between two indices on a circle of ``length``."""
    gap = abs(a - b) % length
    return min(gap, length - gap)
