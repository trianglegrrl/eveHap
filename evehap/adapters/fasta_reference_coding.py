"""Whether a FASTA record's coding region is the reference's, base for base (TASKS.md A41).

A genome differs from the rCRS in its coding region (577-16023) unless it is of H2a2a,
H2a2a1 or one of its branches (d, f, g, h), the haplogroups of the rCRS tree with no
coding-region difference from the reference, and carries no private coding change. Public records
that do not differ there are far more often something else: the reference itself, a
consensus filled in from it, or a control-region sequence padded with it. Of 74 records
eveHap placed on the reference's lineage where Haplogrep 3 placed them outside R0, 62 were
such, 54 of them the rCRS coding region verbatim beside real control-region variants
(TASKS.md A41). The call is not changed, and may be wrong if the record was filled in:
the row says what was seen, ``CODING_REGION_IS_REFERENCE``.

The rule is exact and is about what the record shows. It holds when every position of
577-16023 at which the rCRS has a base was read as that one base (no N, no ambiguity
code, no deletion, no position a fragment does not reach or does not read at its ends),
no base is written where the rCRS has none (its placeholder N at 3107), and no base is
inserted between two positions of the region. One difference and it does not hold: a
sound H2a2a1 genome with one private coding change cannot be told from a copy with one
change written in, and is not flagged. A sound H2a2a1 genome with none is flagged: the
text says it may be one.

Only the coding region is read. The control region may carry anything or be absent. The
record is compared with the rCRS on every tree, since that is the sequence every record is
aligned to; a copy of the RSRS is not looked for. Other input is not judged: an HSD line
or a variant-only VCF with no coding variant lists what differs and does not show that
each coding base was read.
"""

from evehap.core.profile import AlleleProfile
from evehap.core.roots import rcrs_sequence

CODING_REGION_IS_REFERENCE = "CODING_REGION_IS_REFERENCE"
#: The coding region, 1-based and inclusive: what lies between the two parts of the
#: control region (16024-16569 and 1-576)
CODING_START = 577
CODING_END = 16023
#: The bases an rCRS position can hold; its placeholder at 3107 is an N
_BASES = "ACGT"


def coding_region_is_reference(profile: AlleleProfile) -> bool:
    """Whether ``profile``, a FASTA record's, shows the rCRS's own base at every position
    of the coding region that has one, nothing where it has none, and no inserted base
    inside the region. Most genomes differ at 750, so the positions are read in order and
    the answer is nearly always found within the first two hundred."""
    if not profile.observes_insertions:
        # gapped, pre-aligned input: its insertion columns may have been removed
        return False
    observations = profile.observations
    reference = rcrs_sequence()
    for position in range(CODING_START, CODING_END + 1):
        observation = observations.get(position)
        base = reference[position - 1]
        if base not in _BASES:
            if observation is not None:
                return False
        elif (
            observation is None or len(observation.alleles) != 1 or observation.major_allele != base
        ):
            return False
    return not _inserts_inside(profile)


def _inserts_inside(profile: AlleleProfile) -> bool:
    """Whether a base is inserted, or may be, between two positions of the region."""
    anchors = (
        *profile.insertions,
        *profile.unknown_insertions,
        *profile.unknown_insertion_anchors,
    )
    return any(CODING_START <= anchor < CODING_END for anchor in anchors)
