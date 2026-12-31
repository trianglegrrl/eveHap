"""What the two FASTA readers share: the alleles a character stands for, the columns of
an alignment, a fragment's end margins and the placing of deletions and insertions.

Moved as they were from ``evehap.adapters.fasta`` (TASKS.md R13), which still gives each by
name, so that ``evehap.adapters.fasta_profile`` can use them too.
"""

from collections.abc import Iterable

from evehap.adapters.deletions import placements_across_codes, right_align_deleted
from evehap.core.indels import right_align_insertion
from evehap.core.letter_case import upper_case
from evehap.core.profile import INSERTED_BASES, AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence

# IUPAC ambiguity codes for nucleotides
# Maps each ambiguity code to the bases it represents
IUPAC_CODES: dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",  # Treat U as T
    "R": "AG",  # purine
    "Y": "CT",  # pyrimidine
    "S": "GC",  # strong
    "W": "AT",  # weak
    "K": "GT",  # keto
    "M": "AC",  # amino
    "B": "CGT",  # not A
    "D": "AGT",  # not C
    "H": "ACT",  # not G
    "V": "ACG",  # not T
    "N": "",  # any/unknown - treat as missing
    "-": "",  # gap - treat as missing
    ".": "",  # gap - treat as missing
}

# Codes for more than one base, or none: missing, not a difference, when deciding
# whether a record of the reference's length needs aligning (TASKS.md F3)
AMBIGUITY_CODES = frozenset(code for code, bases in IUPAC_CODES.items() if len(bases) != 1) - {
    "-",
    ".",
}

# Characters an aligned FASTA uses for a gap
ALIGNMENT_GAPS = ("-", ".")


# Reference positions not observed at each end of a fragment. Its ends are free, so the
# bases between an end and a nearby indel are cheaper to misplace than to open a gap for:
# the 8281-8289 deletion read as reference from a record starting at 8271, or as 8279C
# from one starting at 8270. Measured over fragments starting or ending 0-40 bases from
# the common length variants (309.1C, 315.1C, 16193.1C, 8281-8289d, ...) and 200 random
# indels of 1-10 bases (insertions as tandem duplications, the hardest kind): misreads
# reached the 18th position from an end for the common variants and the 40th for a
# 10-base duplication; with 40 none is left (17,138 fragments)
FRAGMENT_END_MARGIN = 40
# Matching bases a margin's gapless run starts with. A fragment end misplaced to avoid
# a gap (shifted past a 20-30 base duplication) mismatches about
# half its bases, so it rarely holds 8 matches in a row: none of 31,428 fragments with
# an indel or duplication of 1-30 bases 0-80 bases from an end is misread at 8 or 12.
# Human sequence with dense variants (L lineages' control region) holds 8 sooner than
# 12: of 1,500 windows of 100-300 bases, 127 lose more than 5 positions beyond the
# margins at 8, 245 at 12
MARGIN_SEED = 8


def _aligned_span(aligned_ref: str, aligned_sample: str) -> tuple[int, int]:
    """The first and last alignment columns where both sequences have a base; (0, -1)
    if there is none."""
    both = [
        i
        for i, (ref_base, sample_base) in enumerate(zip(aligned_ref, aligned_sample, strict=True))
        if ref_base != "-" and sample_base != "-"
    ]
    return (both[0], both[-1]) if both else (0, -1)


def _naive_observation(
    ref_sequence: str, sample_sequence: str, pos_0based: int, source: str
) -> AlleleObservation | None:
    """The sample's base at ``pos_0based`` of a sequence read position by position (FASTA's
    naive path); None where it says nothing."""
    pos_1based = pos_0based + 1
    ref_base = ref_sequence[pos_0based].upper()
    sample_base = upper_case(sample_sequence[pos_0based])

    # Skip a reference that is not a standard base, but for a base at rCRS's
    # placeholder N (3107): core/tree_spellings.py
    if ref_base not in "ACGT" and sample_base not in "ACGT":
        return None

    # A deletion marker, or a base or IUPAC code; none for N or an unknown code
    alleles = _alleles(sample_base)
    if alleles is None:
        return None
    return AlleleObservation(
        position=pos_1based,
        ref_allele=ref_base,
        alleles=alleles,
        depth=None,
        quality=None,
        source=source,
    )


def _alleles(sample_base: str) -> dict[str, float] | None:
    """The alleles a sample base (upper case) stands for: a gap is a deletion, an IUPAC
    ambiguity code splits equally between its bases; None for N or an unknown code."""
    if sample_base == "-":
        return {"-": 1.0}
    resolved = IUPAC_CODES.get(sample_base, "")
    if not resolved:
        return None
    return dict.fromkeys(resolved, 1.0 / len(resolved))


def _placed_deletions(
    profile: AlleleProfile, observed: dict[int, AlleleObservation]
) -> Iterable[AlleleObservation]:
    """``observed`` with its deletions at their 3'-most placement. An ambiguity code is
    not a call there: one holding the base the repeat needs is crossed and carried with
    the shift, staying a mixed site; one without stops the deletion (a code read as its
    first base was lost; one never crossed left the deletion inside the repeat, 8272-8280
    for 8281-8289d). Crossing or not is the same sequence, so each placement is kept in
    ``profile.deletion_placements`` for the tree's states to choose between
    (``evehap.core.deletion_placement``: always crossing read M2a2's 8501-8502 written R
    as 8502d, against its 8502G)."""
    mixed = {position for position, obs in observed.items() if len(obs.alleles) > 1}
    reference = rcrs_sequence()
    profile.deletion_placements = placements_across_codes(observed, reference, mixed)
    return right_align_deleted(observed, reference, mixed=mixed).values()


def _add_calls(profile: AlleleProfile, observations: Iterable[AlleleObservation]) -> None:
    """Add each of ``observations`` to ``profile``: one base or a deletion as a call; an
    ambiguity code (two or three bases) as a mixed site, reported (AMBIGUOUS_BASE) but
    unobserved, as a VCF's or BAM's is (R was read as A, the first of its bases, a guess)."""
    for obs in observations:
        if len(obs.alleles) > 1:
            profile.add_heteroplasmic_site(obs, [obs.position])
        else:
            profile.add_observation(obs)


def _add_insertions(
    profile: AlleleProfile,
    inserted: dict[int, str],
    margins: set[int],
    length: int,
    unknown: frozenset[int],
) -> None:
    """Add each insertion to ``profile`` at its 3'-most placement (see
    AlleleProfile.add_insertion). One stored in an end margin is not observed; one
    stored just before an end margin, or at an ``unknown`` anchor, is present but its
    bases are unknown: its anchor is marked unobserved. One holding N or an ambiguity
    code is inserted bases, but not which: the insertion is unknown wherever they may be
    stored (AlleleProfile.add_unknown_insertion), not N matching nothing. Insertions
    stored at the same anchor are joined in record order (two Cs inserted apart in a C
    tract are its CC); add_insertion would keep only the last."""
    joined: set[int] = set()
    for anchor, bases in inserted.items():
        stored = _stored_anchor(anchor, bases)
        if stored in margins:
            continue
        if anchor in unknown or stored % length + 1 in margins:
            profile.mark_unobserved(stored)
        elif set(bases) <= INSERTED_BASES - {"N"}:
            if stored in joined and stored in profile.insertions:
                _, placed = right_align_insertion(anchor, bases, rcrs_sequence())
                profile.add_insertion(stored, profile.insertions[stored] + placed)
            else:
                profile.add_insertion(anchor, bases)
            joined.add(stored)
        else:
            profile.add_unknown_insertion(anchor, bases)


def _end_margins(
    aligned_ref: str, aligned_sample: str, span: tuple[int, int], rotation: int
) -> set[int]:
    """The reference positions at either end of a fragment's aligned span (columns
    ``span``, on ``aligned_ref`` rotated by ``rotation``) up to the end of its first
    FRAGMENT_END_MARGIN consecutive columns without a gap that start with MARGIN_SEED
    matching ones. Counted in the record's own aligned bases, and restarted after a gap
    or a misplaced stretch of mismatches, a false gap or shift at a free end does not
    use the margin up."""
    first, last = span
    columns = _columns(aligned_ref, aligned_sample, rotation)[first : last + 1]
    return _margin(columns) | _margin(columns[::-1])


def _columns(
    aligned_ref: str, aligned_sample: str, rotation: int
) -> list[tuple[int | None, bool | None]]:
    """For each alignment column: the 1-based position on the unrotated reference (None
    at an insertion), and whether the sample base differs from the reference's (None
    for a gap; N and ambiguity codes do not)."""
    length = len(aligned_ref) - aligned_ref.count("-")
    columns: list[tuple[int | None, bool | None]] = []
    ref_pos = 0
    for ref_base, sample_base in zip(aligned_ref.upper(), upper_case(aligned_sample), strict=True):
        ref_pos += ref_base != "-"
        position = None if ref_base == "-" else (ref_pos - 1 + rotation) % length + 1
        gap = position is None or sample_base == "-"
        differs = None if gap else sample_base in "ACGT" and sample_base != ref_base
        columns.append((position, differs))
    return columns


def _margin(columns: list[tuple[int | None, bool | None]]) -> set[int]:
    """The reference positions of ``columns`` up to and including their first
    FRAGMENT_END_MARGIN consecutive ones without a gap (``None``) whose first
    MARGIN_SEED match the reference."""
    run = end = 0
    while end < len(columns) and run < FRAGMENT_END_MARGIN:
        differs = columns[end][1]
        run = run + 1 if differs is not None and (run >= MARGIN_SEED or not differs) else 0
        end += 1
    return {position for position, _ in columns[:end] if position is not None}


def _stored_anchor(anchor: int, bases: str) -> int:
    """Where AlleleProfile.add_insertion stores bases inserted after ``anchor``: their
    3'-most placement, if they are bases it takes."""
    if not set(bases) <= INSERTED_BASES:
        return anchor
    stored, _ = right_align_insertion(anchor, bases, rcrs_sequence())
    return stored
